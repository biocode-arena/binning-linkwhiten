#!/usr/bin/env python3
"""Original composition/depth binner with indexed paired-read support."""
import os, sys, tempfile, subprocess, time
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from bam_links import extract_links
from coverage_modes import refine_coverage_modes, refine_composition_modes
START = time.monotonic()

def log(s):
    print('[binner %.1fs] %s' % (time.monotonic() - START, s), file=sys.stderr, flush=True)

def composition(f, lens, prefix):
    """Learn a within-contig noise metric, without labels or references."""

    def weighted_mean(x, w):
        acc = np.zeros(x.shape[1], np.float64)
        for start in range(0, len(x), 32768):
            end = min(len(x), start + 32768)
            acc += np.einsum('ij,i->j', x[start:end], w[start:end], dtype=np.float64)
        return (acc / w.sum()).astype(np.float32)
    prior = weighted_mean(f, lens)
    lf = lens.astype(np.float32)
    comp = f
    comp *= lf[:, None]
    comp += prior * 80
    comp /= lf[:, None] + 80
    comp += 1e-08
    np.sqrt(comp, out=comp)
    dt = np.dtype([('idx', 'u4'), ('len', 'u4'), ('f', 'f4', (136,))])
    chunks = np.memmap(prefix + '.chunks', dtype=dt, mode='r') if os.path.getsize(prefix + '.chunks') else np.empty(0, dtype=dt)
    if len(chunks) > 120000:
        rng = np.random.default_rng(31)
        chosen = rng.choice(len(chunks), 120000, replace=False)
        chosen.sort()
        chunks = chunks[chosen]
    if len(chunks) >= 50:
        l = chunks['len'].astype(np.float32)
        i = chunks['idx']
        part = (chunks['f'] * l[:, None] + prior * 80) / (l[:, None] + 80)
        part += 1e-08
        np.sqrt(part, out=part)
        delta = (part - comp[i]) * np.sqrt(l / 10000 / np.maximum(0.2, 1 - l / lf[i]))[:, None]
        norm = (delta * delta).sum(1)
        cap = np.percentile(norm, 95)
        delta *= np.minimum(1, np.sqrt(cap / np.maximum(norm, 1e-09)))[:, None]
        within = delta.T @ delta / len(delta)
    else:
        within = np.eye(136, dtype=np.float32) * 3e-05
    e, v = np.linalg.eigh(within.astype(np.float64))
    e = np.maximum(e, 2.5e-05)
    whitening = v / np.sqrt(e) @ v.T
    mean = weighted_mean(comp, lens)
    comp -= mean
    weights = np.minimum(lf, 200000)
    between = np.zeros((136, 136), np.float64)
    for start in range(0, len(comp), 32768):
        end = min(len(comp), start + 32768)
        part = comp[start:end]
        between += part.T * weights[start:end] @ part
    between /= weights.astype(np.float64).sum()
    e, v = np.linalg.eigh(whitening @ between @ whitening)
    dims = min(48, max(20, int((e > 1.0).sum()) + 10))
    transform = (whitening @ v[:, -dims:]).astype(np.float32)
    x = comp @ transform
    log('Composition metric: %d dimensions from %d within-contig segments' % (dims, len(chunks)))
    return x

class Metric:

    def __init__(self, comp, cov, variance, lens):
        self.c = comp
        self.ns = cov.shape[1]
        self.d = comp.shape[1]
        self.u = np.log(cov + 0.2).astype(np.float32)
        self.noise = (100 * np.maximum(np.maximum(variance, cov), 0.2) / np.maximum(lens[:, None], 100) / np.maximum(cov + 0.2, 0.2) ** 2).astype(np.float32)
        self.noise = np.clip(self.noise, 1e-06, 6)
        ids = np.where((lens >= 5000) & (cov.mean(1) > 0.5))[0]
        ids = ids[::max(1, len(ids) // 12000)]
        if len(ids) > 3 and self.ns > 1:
            profiles = self.u[ids] - self.u[ids].mean(1)[:, None]
            spread = np.mean(np.var(profiles, axis=0))
        else:
            spread = 0
        self.differential = self.ns > 1 and spread > 0.04
        self.comp_weight = 0.22 if self.differential else 0.75
        log('Coverage mode: ' + ('differential' if self.differential else 'composition with absolute depth'))

    def embed(self, c, u):
        return np.concatenate((c * 0.16, (u - u.mean(-1, keepdims=True)) * 8, u.mean(-1, keepdims=True) * 2), axis=-1)

    def scores(self, c, u, noise, length, C, U, V, B, merge=False):
        cv = 10000 / np.maximum(length, 500) + 10000 / np.maximum(B, 500) + (0.3 if not merge else 0.22)
        dc = ((c - C) ** 2).sum(-1) / self.d / cv
        scale = np.minimum(1, 10000 / np.maximum(length, 500) + 10000 / np.maximum(B, 500))
        var = noise + V + ((2.5e-05 + 0.000425 * scale)[..., None] if not merge else 0.000128)
        diff = u - U
        prec = 1 / var
        den = prec.sum(-1)
        shift = (diff * prec).sum(-1) / den
        if self.ns > 1:
            shape = ((diff - shift[..., None]) ** 2 * prec).sum(-1) / (self.ns - 1)
        else:
            shape = np.zeros_like(shift)
        amount = shift ** 2 / (0.0004 + 0.014 * scale + 1 / den)
        score = dc + 0.4 * shape + 0.14 * amount
        return (score, dc, shape, shift)

def linked_groups(metric, lens, links):
    if not links:
        log('No read bridges; clustering contigs directly')
        return (np.arange(len(lens)), metric.c, metric.u, metric.noise, lens.astype(np.float64))
    n = len(lens)
    parent = np.arange(n)
    B = lens.astype(np.float64).copy()
    C = metric.c.astype(np.float64).copy()
    U = metric.u.astype(np.float64).copy()
    V = metric.noise.astype(np.float64).copy()

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    merged = 0
    degree = np.zeros(n, int)
    for a, b, _ in links:
        degree[a] += 1
        degree[b] += 1
    for raw_a, raw_b, support in sorted(links, key=lambda x: -x[2]):
        a = find(raw_a)
        b = find(raw_b)
        if a == b:
            continue
        s, dc, shape, shift = metric.scores(C[a], U[a], V[a], B[a], C[b], U[b], V[b], B[b])
        strong = min(B[a], B[b]) >= 80000
        if strong:
            blocked = False
            for raw, root in ((raw_a, a), (raw_b, b)):
                if B[root] < 3 * lens[raw]:
                    continue
                diff = metric.u[raw] - U[root]
                shift_raw = diff.mean()
                se = np.sqrt(metric.noise[raw].sum()) / metric.ns
                if abs(shift_raw) > 0.4 + 2 * se or (degree[raw] >= 9 and lens[raw] < 20000):
                    blocked = True
                    break
            if blocked:
                continue
        if shape > (9 if strong else 20) or dc > (7 if strong else 14) or (abs(shift) > 0.8 and strong):
            continue
        if B[a] < B[b]:
            a, b = (b, a)
        total = B[a] + B[b]
        wa = B[a] / total
        wb = B[b] / total
        C[a] = C[a] * wa + C[b] * wb
        U[a] = U[a] * wa + U[b] * wb
        V[a] = V[a] * wa * wa + V[b] * wb * wb
        B[a] = total
        parent[b] = a
        merged += 1
    roots = np.array([find(i) for i in range(n)])
    unique, groups = np.unique(roots, return_inverse=True)
    log('Paired-read grouping: %d accepted unions, %d groups' % (merged, len(unique)))
    return (groups, C[unique].astype(np.float32), U[unique].astype(np.float32), V[unique].astype(np.float32), B[unique])

def centers_from_labels(c, u, v, b, labels, k):
    mass = np.bincount(labels, weights=b, minlength=k)
    C = np.zeros((k, c.shape[1]), np.float32)
    U = np.zeros((k, u.shape[1]), np.float32)
    V = np.zeros_like(U)
    for j in range(c.shape[1]):
        C[:, j] = np.bincount(labels, weights=c[:, j] * b, minlength=k) / np.maximum(mass, 1)
    for j in range(u.shape[1]):
        U[:, j] = np.bincount(labels, weights=u[:, j] * b, minlength=k) / np.maximum(mass, 1)
        V[:, j] = np.bincount(labels, weights=v[:, j] * b * b, minlength=k) / np.maximum(mass, 1) ** 2
    return (C, U, V, mass)

def initialize(metric, c, u, v, b, threads):
    ids = np.where(b >= 10000)[0]
    if len(ids) < 5:
        ids = np.where(b >= 2500)[0]
    if not len(ids):
        ids = np.arange(len(b))
    order = ids[np.argsort(-b[ids])]
    maxk = max(50, min(24000, int(b.sum() / 100000) + 10))
    C = np.empty((maxk, c.shape[1]), np.float32)
    U = np.empty((maxk, u.shape[1]), np.float32)
    V = np.empty_like(U)
    B = np.zeros(maxk)
    k = 0
    tree = None
    built = 0
    at = 0
    seedlabels = np.full(len(b), -1, int)
    for t, i in enumerate(order):
        if k == 0:
            candidates = np.array([], int)
        else:
            if tree is None or k - built >= 96 or t - at >= 2000:
                tree = cKDTree(metric.embed(C[:k], U[:k]))
                built = k
                at = t
            _, cand = tree.query(metric.embed(c[i], u[i]), k=min(built, 12), eps=0.1)
            candidates = np.unique(np.r_[np.atleast_1d(cand), np.arange(built, k)])
        if len(candidates):
            s, dc, sh, shift = metric.scores(c[i], u[i], v[i], b[i], C[candidates], U[candidates], V[candidates], B[candidates])
            ix = int(np.argmin(s))
            j = candidates[ix]
            good = s[ix] < (2.5 if metric.differential else 1.3) and sh[ix] < 8 and (dc[ix] < 4.5)
        else:
            good = False
        if not good and k < maxk:
            j = k
            C[j] = c[i]
            U[j] = u[i]
            V[j] = v[i]
            B[j] = b[i]
            k += 1
        elif k:
            wa = B[j] / (B[j] + b[i])
            wb = 1 - wa
            C[j] = C[j] * wa + c[i] * wb
            U[j] = U[j] * wa + u[i] * wb
            V[j] = V[j] * wa * wa + v[i] * wb * wb
            B[j] += b[i]
        seedlabels[i] = j
    log('Initialized %d centers from %d long groups' % (k, len(ids)))
    return (C[:k], U[:k], V[:k], B[:k])

def assign(metric, c, u, v, b, C, U, V, B, threads, prior=0.07):
    n = len(b)
    k = len(B)
    tree = cKDTree(metric.embed(C, U))
    labels = np.zeros(n, np.int32)
    cost = np.empty(n, np.float32)
    runner = np.empty(n, np.float32)
    kk = min(24, k)
    for start in range(0, n, 4096):
        end = min(n, start + 4096)
        _, idx = tree.query(metric.embed(c[start:end], u[start:end]), k=kk, workers=threads, eps=0.08)
        if kk == 1:
            idx = idx[:, None]
        s, dc, sh, shift = metric.scores(c[start:end, None, :], u[start:end, None, :], v[start:end, None, :], b[start:end, None], C[idx], U[idx], V[idx], B[idx])
        s = s - prior * np.log(np.clip(B[idx] / 300000, 0.05, 10))
        order = np.argsort(s, axis=1)
        row = np.arange(end - start)
        best = order[:, 0]
        labels[start:end] = idx[row, best]
        cost[start:end] = s[row, best]
        runner[start:end] = s[row, order[:, min(1, kk - 1)]] - s[row, best]
    return (labels, cost, runner)

def likelihood_merge(metric, c, u, v, b, labels, C, U, V, B, threads):
    """Merge artificial subdivisions unless two density modes justify the extra model."""
    k = len(B)
    if k < 2:
        return np.arange(k)
    ns = u.shape[1]
    if ns > 1:
        H = np.linalg.qr(np.eye(ns) - np.ones((ns, ns)) / ns)[0][:, :ns - 1]
        z = np.concatenate((c, u @ H, u.mean(1)[:, None]), axis=1)
        noise = np.concatenate((np.repeat((10000 / np.maximum(b, 500) + 0.25)[:, None], c.shape[1], axis=1), v @ (H * H) + 0.00045, v.mean(1)[:, None] / ns + 0.0025), axis=1)
    else:
        z = np.concatenate((c, u), axis=1)
        noise = np.concatenate((np.repeat((10000 / np.maximum(b, 500) + 0.25)[:, None], c.shape[1], axis=1), v + 0.0025), axis=1)
    w = np.clip(b / 5000, 0.2, 10)
    weights = np.r_[np.full(c.shape[1], metric.comp_weight), np.ones(ns)]
    dims = weights.sum()
    N = np.bincount(labels, weights=w, minlength=k)
    atoms = np.bincount(labels, minlength=k).astype(float)
    mass = B.copy()
    depth = U.copy()
    uncertainty = V.copy()
    Z = np.zeros((k, z.shape[1]))
    Z2 = np.zeros_like(Z)
    F = np.zeros_like(Z)
    for j in range(z.shape[1]):
        Z[:, j] = np.bincount(labels, weights=w * z[:, j], minlength=k)
        Z2[:, j] = np.bincount(labels, weights=w * z[:, j] * z[:, j], minlength=k)
        F[:, j] = np.bincount(labels, weights=w * noise[:, j], minlength=k)
    parent = np.arange(k)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def evidence(i, j):
        n1 = N[i]
        n2 = N[j]
        n = n1 + n2
        if n1 <= 0 or n2 <= 0:
            return -1000000000.0
        q1 = Z[i] / n1
        q2 = Z[j] / n2
        q = (Z[i] + Z[j]) / n
        v1 = np.maximum(Z2[i] / n1 - q1 * q1, F[i] / n1)
        v2 = np.maximum(Z2[j] / n2 - q2 * q2, F[j] / n2)
        vp = np.maximum((Z2[i] + Z2[j]) / n - q * q, (F[i] + F[j]) / n)
        gain = 0.5 * np.sum(weights * (n * np.log(vp) - n1 * np.log(v1) - n2 * np.log(v2))) + n1 * np.log(n1 / n) + n2 * np.log(n2 / n)
        return gain - 0.5 * (2 * dims + 1) * np.log(max(n, 3))

    def compatible(i, j):
        if metric.ns == 1:
            return not (min(mass[i], mass[j]) > 200000 and abs(depth[i, 0] - depth[j, 0]) > 0.12)
        if min(mass[i], mass[j]) < 250000 or atoms[i] + atoms[j] >= 20:
            return True
        diff = depth[i] - depth[j]
        precision = 1 / (uncertainty[i] + uncertainty[j] + 7.5e-05)
        shift = np.sum(diff * precision) / precision.sum()
        shape = np.sum((diff - shift) ** 2 * precision) / (metric.ns - 1)
        return shape < 6 and abs(shift) < 0.12
    tree = cKDTree(metric.embed(C, U))
    _, idx = tree.query(metric.embed(C, U), k=min(28, k), workers=threads)
    edges = []
    for i in range(k):
        js = np.atleast_1d(idx[i])
        js = js[js > i]
        if not len(js):
            continue
        s, dc, shape, shift = metric.scores(C[i], U[i], V[i], B[i], C[js], U[js], V[js], B[js])
        ok = (dc < 18) & (s < 40) & (np.abs(shift) < 0.8)
        if metric.ns == 1:
            ok &= ~((B[i] > 200000) & (B[js] > 200000) & (np.abs(shift) > 0.12))
        for j in js[ok]:
            if not compatible(i, j):
                continue
            gain = evidence(i, j)
            if gain < 0:
                edges.append((gain, i, int(j)))
    merged = 0
    for _, i, j in sorted(edges):
        i = find(i)
        j = find(j)
        if i == j:
            continue
        if not compatible(i, j) or evidence(i, j) >= 0:
            continue
        if N[i] < N[j]:
            i, j = (j, i)
        wa = mass[i] / (mass[i] + mass[j])
        wb = 1 - wa
        depth[i] = depth[i] * wa + depth[j] * wb
        uncertainty[i] = uncertainty[i] * wa * wa + uncertainty[j] * wb * wb
        mass[i] += mass[j]
        atoms[i] += atoms[j]
        N[i] += N[j]
        Z[i] += Z[j]
        Z2[i] += Z2[j]
        F[i] += F[j]
        parent[j] = i
        merged += 1
    roots = np.array([find(i) for i in range(k)])
    return np.unique(roots, return_inverse=True)[1]

def cluster(metric, c, u, v, b, threads):
    C, U, V, B = initialize(metric, c, u, v, b, threads)
    prev = None
    for it in range(16):
        labels, cost, margin = assign(metric, c, u, v, b, C, U, V, B, threads)
        weight = b * np.minimum(1, 3 / np.maximum(cost, 0.01)) ** 2
        C, U, V, Bfit = centers_from_labels(c, u, v, weight, labels, len(B))
        mass = np.bincount(labels, weights=b, minlength=len(B))
        alive = mass > 0
        remap = np.cumsum(alive) - 1
        labels = remap[labels]
        C = C[alive]
        U = U[alive]
        V = V[alive]
        B = mass[alive]
        merged = likelihood_merge(metric, c, u, v, b, labels, C, U, V, B, threads)
        if len(set(merged)) < len(B):
            labels = merged[labels]
            C, U, V, B = centers_from_labels(c, u, v, b, labels, int(merged.max()) + 1)
        changes = len(b) if prev is None else int(np.count_nonzero(labels != prev))
        log('Refinement %d: %d bins, %d changed groups' % (it + 1, len(B), changes))
        if prev is not None and changes == 0:
            break
        prev = labels.copy()
    minbin = 70000
    keep = B >= minbin
    if not keep.any():
        keep[np.argmax(B)] = True
    if keep.sum() < len(B):
        C = C[keep]
        U = U[keep]
        V = V[keep]
        B = B[keep]
    for _ in range(4):
        labels, cost, margin = assign(metric, c, u, v, b, C, U, V, B, threads)
        C, U, V, B = centers_from_labels(c, u, v, b, labels, len(B))
        alive = B > 0
        remap = np.cumsum(alive) - 1
        labels = remap[labels]
        C = C[alive]
        U = U[alive]
        V = V[alive]
        B = B[alive]
        merged = likelihood_merge(metric, c, u, v, b, labels, C, U, V, B, threads)
        if len(set(merged)) == len(B):
            break
        labels = merged[labels]
        C, U, V, B = centers_from_labels(c, u, v, b, labels, int(merged.max()) + 1)
    labels, cost, margin = assign(metric, c, u, v, b, C, U, V, B, threads)
    labels[(cost > 14) & (b < 20000)] = -1
    labels = refine_coverage_modes(metric, c, u, v, b, labels, log)
    labels = refine_composition_modes(metric, c, u, v, b, labels, log)
    return (labels, cost, margin)

def refine_read_assignments(metric, lens, links, labels):
    """Rescue local composition outliers using agreement of independent read bridges."""
    if not links:
        return labels
    moved = 0
    for _ in range(2):
        valid = labels >= 0
        uniq, new = np.unique(labels[valid], return_inverse=True)
        labels[valid] = new
        if not len(uniq):
            return labels
        C, U, V, B = centers_from_labels(metric.c[valid], metric.u[valid], metric.noise[valid], lens[valid], labels[valid], len(uniq))
        votes = {}
        for a, b, n in links:
            for point, other in ((a, b), (b, a)):
                if lens[point] > 20000 or labels[other] < 0:
                    continue
                target = int(labels[other])
                if B[target] < 70000:
                    continue
                d = votes.setdefault(point, {})
                if target not in d:
                    d[target] = [0, 0]
                d[target][0] += min(n, 100)
                d[target][1] += 1
        points = []
        targets = []
        counts = []
        for i, vs in votes.items():
            target, (support, count) = max(vs.items(), key=lambda x: x[1][0])
            total = sum((a[0] for a in vs.values()))
            if target == labels[i] or support < 8 or support < 0.85 * total or (count < 2 and lens[i] > 10000):
                continue
            points.append(i)
            targets.append(target)
            counts.append(count)
        if not points:
            break
        i = np.array(points)
        j = np.array(targets)
        s, dc, shape, shift = metric.scores(metric.c[i], metric.u[i], metric.noise[i], lens[i], C[j], U[j], V[j], B[j])
        ok = (shape < 12) & (np.abs(shift) < 1.4) & (dc < 80) & ((np.array(counts) >= 2) | (dc < 5))
        if not ok.any():
            break
        labels[i[ok]] = j[ok]
        moved += int(ok.sum())
    if moved:
        log('Read-supported reassignment: %d contigs' % moved)
    return labels

def main():
    fa, dep, bams, out, threads = sys.argv[1:]
    threads = max(1, int(threads))
    with tempfile.TemporaryDirectory(prefix='binner-') as td:
        prefix = td + '/features'
        subprocess.run([str(Path(__file__).with_name('features')), fa, prefix, str(threads)], check=True)
        names = []
        lens = []
        for line in open(prefix + '.names'):
            a, b = line.rstrip().split('\t')
            names.append(a)
            lens.append(int(b))
        lens = np.array(lens, dtype=np.int64)
        if not len(names):
            Path(out).write_text('')
            return
        f = np.fromfile(prefix + '.bin', dtype=np.float32).reshape(-1, 136)
        ni = {n: i for i, n in enumerate(names)}
        with open(dep) as fh:
            header = next(fh).rstrip().split('\t')
            ns = max(1, (len(header) - 3) // 2)
            cov = np.zeros((len(names), ns), np.float32)
            var = np.zeros_like(cov)
            for line in fh:
                p = line.split()
                if not p or p[0] not in ni:
                    continue
                i = ni[p[0]]
                try:
                    cov[i] = [max(0, float(p[3 + 2 * j])) for j in range(ns)]
                    var[i] = [max(0, float(p[4 + 2 * j])) for j in range(ns)]
                except (ValueError, IndexError):
                    cov[i] = max(0, float(p[2]))
                    var[i] = cov[i]
        np.nan_to_num(cov, copy=False, nan=0, posinf=0)
        np.nan_to_num(var, copy=False, nan=0, posinf=0)
        log('Loaded %d contigs, %.1f Mb, %d samples' % (len(names), lens.sum() / 1000000.0, ns))
        comp = composition(f, lens, prefix)
        del f
        metric = Metric(comp, cov, var, lens)
        links = extract_links(bams, names, cov, threads, log)
        groups, c, u, v, b = linked_groups(metric, lens, links)
        labels, cost, margin = cluster(metric, c, u, v, b, threads)
        final = refine_read_assignments(metric, lens, links, labels[groups])
        if not np.any(final >= 0):
            final[np.argmax(lens)] = 0
        with open(out, 'w') as fh:
            for name, label in zip(names, final):
                if label >= 0:
                    fh.write('%s\tbin_%05d\n' % (name, label + 1))
        log('Wrote %d bins, %d/%d contigs assigned' % (len(set(final) - {-1}), np.count_nonzero(final >= 0), len(names)))
if __name__ == '__main__':
    main()
