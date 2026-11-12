"""Length-aware, heteroscedastic coverage mode refinement, implemented here."""
import numpy as np

def _psd(a):
    e, q = np.linalg.eigh((a + a.T) * 0.5)
    return q * np.maximum(e, 0) @ q.T

def _logp(x, noise, mean, cov):
    n, d = x.shape
    mats = np.broadcast_to(cov, (n, d, d)).copy()
    ix = np.arange(d)
    mats[:, ix, ix] += noise
    sign, ld = np.linalg.slogdet(mats)
    r = x - mean
    z = np.linalg.solve(mats, r[:, :, None])[:, :, 0]
    return -0.5 * (ld + (r * z).sum(1) + d * np.log(2 * np.pi))

def _fit_moments(x, noise, w):
    total = w.sum()
    mu = np.sum(x * w[:, None], axis=0) / total
    r = x - mu
    S = r.T * w @ r / total - np.diag(np.sum(noise * w[:, None], axis=0) / total)
    return (mu, _psd(S))

def _two(x, noise, w, direction):
    n, d = x.shape
    p = x @ direction
    cut = np.median(p)
    resp = (p > cut).astype(float)
    if resp.sum() < 2 or resp.sum() > n - 2:
        return None
    for t in range(30):
        mus = []
        mix = []
        S = np.zeros((d, d))
        for q in (1 - resp, resp):
            wr = w * q
            total = wr.sum()
            if total < 0.08 * w.sum():
                return None
            mu = np.sum(x * wr[:, None], axis=0) / total
            mus.append(mu)
            mix.append(total / w.sum())
            r = x - mu
            S += r.T * wr @ r
        S = S / w.sum() - np.diag(np.sum(noise * w[:, None], axis=0) / w.sum())
        S = _psd(S)
        lps = np.column_stack([_logp(x, noise, mu, S) + np.log(m) for mu, m in zip(mus, mix)])
        norm = np.logaddexp(lps[:, 0], lps[:, 1])
        new = np.exp(lps[:, 1] - norm)
        if np.max(abs(new - resp)) < 0.0001:
            resp = new
            break
        resp = new
    return (float(np.dot(w, norm)), mus, [S, S], mix, resp)

def refine_coverage_modes(metric, c, u, v, b, labels, log):
    """Split an otherwise supported bin only for a substantial second depth mode."""
    nextlabel = int(labels.max()) + 1
    total_splits = 0
    for roundno in range(3):
        splits = 0
        for lab in np.unique(labels):
            if lab < 0:
                continue
            ids = np.where(labels == lab)[0]
            if len(ids) < 12 or b[ids].sum() < 300000:
                continue
            amt = u[ids].mean(1)
            w0 = np.minimum(b[ids], 100000)
            med = amt[np.argsort(amt)[np.searchsorted(np.cumsum(w0[np.argsort(amt)]), w0.sum() * 0.5)]]
            ok = (b[ids] >= 2500) & (np.abs(amt - med) < 0.4 + np.sqrt(v[ids].mean(1)) * 2)
            train = ids[ok]
            if len(train) < 12 or b[train].sum() < 0.65 * b[ids].sum():
                continue
            x = u[train].astype(np.float64)
            noise = v[train].astype(np.float64) * 0.35 + 2.5e-05
            w = np.minimum(b[train], 100000).astype(float)
            w *= len(w) / w.sum()
            mu, S = _fit_moments(x, noise, w)
            lp1 = _logp(x, noise, mu, S)
            ll1 = np.dot(w, lp1)
            d = x.shape[1]
            scale = np.sqrt(np.average(noise, axis=0, weights=w))
            e, Q = np.linalg.eigh(S / scale[:, None] / scale[None, :])
            if e[-1] < 1:
                continue
            directions = [Q[:, -1] / scale]
            if d > 1:
                directions.extend([Q[:, -2] / scale, np.ones(d)])
            best = None
            for direction in directions:
                fit = _two(x, noise, w, direction)
                if fit is not None:
                    cc = fit[4] > 0.5
                    if min(cc.sum(), len(cc) - cc.sum()) < 4:
                        continue
                    if min(b[train[cc]].sum(), b[train[~cc]].sum()) < max(100000, 0.18 * b[train].sum()):
                        continue
                    if best is None or fit[0] > best[0]:
                        best = fit
            if best is None:
                continue
            ll2, mus, covs, mix, resp = best
            params = d + 1
            gain = ll2 - ll1 - 0.5 * params * np.log(len(train))
            if gain < 6:
                continue
            child = resp > 0.5
            if min(child.sum(), len(child) - child.sum()) < 4:
                continue
            masses = [b[train[child]].sum(), b[train[~child]].sum()]
            if min(masses) < max(100000, 0.18 * b[train].sum()):
                continue
            delta = mus[0] - mus[1]
            avnoise = np.average(noise, axis=0, weights=w)
            separation = delta @ np.linalg.solve(np.diag(avnoise) + (covs[0] + covs[1]) * 0.5, delta)
            if separation < 7:
                continue
            allnoise = v[ids].astype(np.float64) * 0.35 + 2.5e-05
            lpa = _logp(u[ids], allnoise, mus[0], covs[0]) + np.log(mix[0])
            lpb = _logp(u[ids], allnoise, mus[1], covs[1]) + np.log(mix[1])
            which = lpb > lpa
            if min(b[ids[which]].sum(), b[ids[~which]].sum()) < 100000:
                continue
            labels[ids[which]] = nextlabel
            nextlabel += 1
            splits += 1
            total_splits += 1
        if not splits:
            break
    if total_splits:
        log('Resolved %d additional coverage modes' % total_splits)
    return labels

def refine_composition_modes(metric, c, u, v, b, labels, log):
    """When depth is uninformative, inspect substantial composition modes as well."""
    if metric.differential:
        return labels
    nextlabel = int(labels.max()) + 1
    splits = 0
    for roundno in range(2):
        changed = 0
        for lab in np.unique(labels):
            if lab < 0:
                continue
            ids = np.where((labels == lab) & (b >= 1500))[0]
            if len(ids) < 30 or b[ids].sum() < 500000:
                continue
            x = c[ids].astype(float)
            w = np.minimum(b[ids], 30000).astype(float)
            w *= len(w) / w.sum()
            mu = np.average(x, axis=0, weights=w)
            r = x - mu
            S = r.T * w @ r / w.sum()
            e, Q = np.linalg.eigh(S)
            expected = np.average(10000 / b[ids] + 0.25, weights=w)
            if e[-1] < 2.2 * expected:
                continue
            dims = min(8, max(2, int((e > expected * 1.25).sum())))
            projection = Q[:, -dims:]
            z = r @ projection
            noise = np.repeat((10000 / b[ids] + 0.25)[:, None], dims, axis=1)
            mean, cov = _fit_moments(z, noise, w)
            ll1 = np.dot(w, _logp(z, noise, mean, cov))
            best = None
            for axis in range(1, min(3, dims) + 1):
                fit = _two(z, noise, w, np.eye(dims)[-axis])
                if fit is None:
                    continue
                child = fit[4] > 0.5
                if min(child.sum(), len(child) - child.sum()) < 6:
                    continue
                if min(b[ids[child]].sum(), b[ids[~child]].sum()) < max(200000, 0.2 * b[ids].sum()):
                    continue
                if best is None or fit[0] > best[0]:
                    best = fit
            if best is None:
                continue
            ll2, mus, covs, mix, resp = best
            gain = ll2 - ll1 - 0.5 * (dims + 1) * np.log(len(ids))
            delta = mus[0] - mus[1]
            avnoise = np.average(noise, axis=0, weights=w)
            separation = delta @ np.linalg.solve(np.diag(avnoise) + (covs[0] + covs[1]) * 0.5, delta)
            if gain < 12 or separation < 9:
                continue
            allids = np.where(labels == lab)[0]
            allx = (c[allids] - mu) @ projection
            allnoise = np.repeat((10000 / np.maximum(b[allids], 100) + 0.25)[:, None], dims, axis=1)
            lp0 = _logp(allx, allnoise, mus[0], covs[0]) + np.log(mix[0])
            lp1 = _logp(allx, allnoise, mus[1], covs[1]) + np.log(mix[1])
            labels[allids[lp1 > lp0]] = nextlabel
            nextlabel += 1
            changed += 1
            splits += 1
        if not changed:
            break
    if splits:
        log('Resolved %d additional composition modes' % splits)
    return labels
