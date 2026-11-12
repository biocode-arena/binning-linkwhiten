"""Minimal indexed BGZF/BAM/BAI reader. No external alignment library."""
import os, struct, zlib, collections
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
I32 = struct.Struct('<i')
CORE = struct.Struct('<iiIIiiii')

class BGZF:

    def __init__(self, path):
        self.f = open(path, 'rb')
        self.block = b''
        self.offset = 0
        self.addr = 0
        self.nextaddr = 0
        self.cache = collections.OrderedDict()

    def seek(self, vo):
        addr = vo >> 16
        off = vo & 65535
        self.load(addr)
        self.offset = off

    def tell(self):
        if self.block and self.offset == len(self.block):
            return self.nextaddr << 16
        return self.addr << 16 | self.offset

    def load(self, addr):
        if addr == self.addr and self.block:
            return
        if addr in self.cache:
            self.block, self.nextaddr = self.cache[addr]
            self.addr = addr
            self.offset = 0
            return
        self.f.seek(addr)
        h = self.f.read(18)
        if len(h) < 18:
            self.block = b''
            self.nextaddr = addr
            self.addr = addr
            self.offset = 0
            return
        size = struct.unpack_from('<H', h, 16)[0] + 1
        data = zlib.decompress(h + self.f.read(size - 18), 31)
        self.block = data
        self.addr = addr
        self.nextaddr = addr + size
        self.offset = 0
        self.cache[addr] = (data, self.nextaddr)
        if len(self.cache) > 192:
            self.cache.popitem(last=False)

    def read(self, n):
        if self.offset + n <= len(self.block):
            b = self.block[self.offset:self.offset + n]
            self.offset += n
            return b
        parts = []
        while n:
            avail = len(self.block) - self.offset
            if avail:
                k = min(n, avail)
                parts.append(self.block[self.offset:self.offset + k])
                self.offset += k
                n -= k
            if n:
                self.load(self.nextaddr)
                if not self.block:
                    break
        return b''.join(parts)

    def close(self):
        self.f.close()

def regbins(beg, end):
    end = max(beg, end - 1)
    return [0] + list(range(1 + (beg >> 26), 2 + (end >> 26))) + list(range(9 + (beg >> 23), 10 + (end >> 23))) + list(range(73 + (beg >> 20), 74 + (end >> 20))) + list(range(585 + (beg >> 17), 586 + (end >> 17))) + list(range(4681 + (beg >> 14), 4682 + (end >> 14)))

def load_index(path, wanted=None):
    with open(path, 'rb') as f:
        if f.read(4) != b'BAI\x01':
            raise ValueError('not a BAI index')
        n = I32.unpack(f.read(4))[0]
        out = []
        for ref in range(n):
            retain = wanted is None or ref in wanted
            bins = {}
            nb = I32.unpack(f.read(4))[0]
            for j in range(nb):
                b, nc = struct.unpack('<Ii', f.read(8))
                raw = f.read(nc * 16)
                if retain and b < 37450:
                    bins[b] = [struct.unpack_from('<QQ', raw, k * 16) for k in range(nc)]
            ni = I32.unpack(f.read(4))[0]
            if retain:
                raw = f.read(ni * 8)
                linear = struct.unpack('<' + 'Q' * ni, raw)
                out.append((bins, linear))
            else:
                f.seek(ni * 8, 1)
                out.append(None)
    return out

def read_one(args):
    path, nameidx, keep, window = args
    bai = str(path) + '.bai'
    if not os.path.isfile(bai):
        bai = str(Path(path).with_suffix('.bai'))
    f = BGZF(path)
    f.seek(0)
    if f.read(4) != b'BAM\x01':
        raise ValueError('not BAM')
    lt = I32.unpack(f.read(4))[0]
    f.read(lt)
    nr = I32.unpack(f.read(4))[0]
    refs = []
    lens = []
    for i in range(nr):
        n = I32.unpack(f.read(4))[0]
        name = f.read(n)[:-1].decode()
        ln = I32.unpack(f.read(4))[0]
        refs.append(nameidx.get(name, -1))
        lens.append(ln)
    wanted = {i for i, node in enumerate(refs) if node >= 0 and (keep is None or node in keep) and (lens[i] >= 1000)}
    index = load_index(bai, wanted)
    links = collections.Counter()
    reads = 0
    for rid, (node, ln) in enumerate(zip(refs, lens)):
        if node < 0 or (keep is not None and node not in keep) or ln < 1000 or (rid >= len(index)) or (index[rid] is None):
            continue
        bins, linear = index[rid]
        ranges = [(0, ln)] if ln <= 2 * window else [(0, window), (ln - window, ln)]
        for beg, end in ranges:
            chunks = []
            minoff = linear[min(beg >> 14, len(linear) - 1)] if linear else 0
            for b in regbins(beg, end):
                for start, stop in bins.get(b, []):
                    if stop > minoff:
                        chunks.append((max(start, minoff), stop))
            if not chunks:
                continue
            chunks.sort()
            merged = []
            for a, b in chunks:
                if merged and a <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
                else:
                    merged.append((a, b))
            done = False
            for start, stop in merged:
                f.seek(start)
                while f.tell() < stop:
                    raw = f.read(4)
                    if len(raw) < 4:
                        break
                    sz = I32.unpack(raw)[0]
                    if sz < 32 or sz > 10000000:
                        break
                    r = f.read(sz)
                    if len(r) != sz:
                        break
                    ref, pos, bmq, fn, lseq, mref, mpos, tlen = CORE.unpack_from(r)
                    if ref > rid or (ref == rid and pos >= end):
                        done = True
                        break
                    if ref != rid or pos < beg:
                        continue
                    reads += 1
                    flag = fn >> 16
                    mq = bmq >> 8 & 255
                    if flag & 3852 or mq < 30 or ref == mref or (mref < 0) or (mref >= nr):
                        continue
                    mate = refs[mref]
                    if mate < 0:
                        continue
                    if (pos < window if flag & 16 else pos > ln - window) and (mpos < window if flag & 32 else mpos > lens[mref] - window):
                        a, b = sorted((node, mate))
                        links[a, b] += 1
                if done:
                    break
    f.close()
    return (links, reads, str(path))

def extract_links(manifest, names, cov, threads, log):
    if manifest == '-' or not os.path.isfile(manifest):
        return []
    entries = [p.strip() for p in open(manifest) if p.strip() and p.strip() != '-']
    paths = [os.path.abspath(Path(manifest).absolute().parent / p) for p in entries]
    paths = [p for p in paths if os.path.isfile(p)]
    if not paths:
        return []
    ni = {n: i for i, n in enumerate(names)}
    if len(paths) == cov.shape[1] and len(paths) > 2:
        order = cov.argsort(1)[:, -2:]
        keeps = [set((order == j).any(1).nonzero()[0].tolist()) for j in range(len(paths))]
    else:
        keeps = [None] * len(paths)
    args = [(p, ni, k, 1500) for p, k in zip(paths, keeps) if k is None or len(k)]
    count = collections.Counter()
    with ThreadPoolExecutor(max_workers=min(threads, len(args))) as pool:
        futures = [pool.submit(read_one, a) for a in args]
        for fut in futures:
            try:
                links, n, p = fut.result()
                count.update(links)
                log('Indexed read links: %s, %d end alignments, %d pairs' % (Path(p).name, n, len(links)))
            except Exception as e:
                log('Skipping unavailable read links: %s' % e)
    return [(a, b, n) for (a, b), n in count.items() if n >= 3]
