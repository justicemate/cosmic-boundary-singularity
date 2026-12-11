"""Does one exponent Delta fit every dataset? Profile chi2(Delta) for data subsets.
Usage: python -I cbs_split.py <des|pp> <out.json>
Subsets: sn (SNe alone; omega_b, h fixed: SNe only see the shape), bao (+BBN omega_b prior),
bao+sn (+BBN, no CMB), cmb+sn (no BAO), bao+cmb (no SNe), all."""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_tools as T
M, S = T.M, T.S

sample, outf = sys.argv[1], sys.argv[2]
sn = T.load(sample)
ICOV_FULL = M.ICOV.copy()
BBN = (0.02218, 0.00055)
GRID = [0.5, 1.0, 1.5, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0]


def make_obj(subset):
    use_bao, use_cmb, use_sn = 'bao' in subset or subset == 'all', 'cmb' in subset or subset == 'all', 'sn' in subset or subset == 'all'
    ic = ICOV_FULL.copy()
    if not use_bao:
        ic[:13, :] = 0; ic[:, :13] = 0
    if not use_cmb:
        ic[13:, :] = 0; ic[:, 13:] = 0

    def obj(q, kind, names, fixed):
        p = dict(fixed)
        for n_, v in zip(names, q):
            lo, hi = M.BOUNDS[n_]
            if not lo <= v <= hi:
                return 1e10
            p[n_] = v
        try:
            bg = M.background(p, kind)
            c = 0.0
            if use_bao or use_cmb:
                t, _ = M.theory(p, kind, bg); r = t - M.DATA; c += float(r @ ic @ r)
            if use_sn:
                c += sn.chi2(bg, p['h'])
            if not use_cmb:
                c += ((p['wb'] - BBN[0]) / BBN[1]) ** 2
        except (ValueError, OverflowError, ZeroDivisionError, FloatingPointError):
            return 1e10
        return c if math.isfinite(c) else 1e10
    return obj, use_bao or use_cmb


def fitc(obj, kind, start, fixed):
    names = [n_ for n_ in M.PARAMS[kind] if n_ not in fixed]
    x = np.array([start[n_] for n_ in names], float); best = None
    for _ in range(3):
        x, v = M.nelder_mead(lambda q: obj(q, kind, names, fixed), x, [M.STEP[n_] for n_ in names], tol=1e-5)
        if best is not None and best[1] - v < 1e-3:
            best = (x, v); break
        best = (x, v)
    p = dict(fixed); p.update(dict(zip(names, best[0])))
    return p, best[1]


lc = T.params(T.MAIN[sample], 'lcdm')
res = {}
for subset in ('sn', 'bao', 'bao+sn', 'cmb+sn', 'bao+cmb', 'all'):
    obj, has_dist = make_obj(subset)
    fixed0 = {} if has_dist else {'wb': lc['wb'], 'h': lc['h']}
    st = dict(M.START, **{k: lc[k] for k in ('wb', 'wc', 'h')})
    pl, cl = fitc(obj, 'lcdm', st, fixed0)
    prof = [(2.0, 0.0)]
    stc = dict(st, beta=0.6)
    for D in GRID:
        best = None
        for b in (stc['beta'], 0.6, 0.9):
            p, c = fitc(obj, 'bhde', dict(stc, beta=b), dict(fixed0, Delta=D))
            if best is None or c < best[1]:
                best = (p, c)
        p, c = best; stc = dict(M.START, **{k: p[k] for k in ('wb', 'wc', 'h', 'beta')})
        prof.append((D, c - cl))
    prof.sort()
    Ds = np.array([d for d, _ in prof]); cs = np.array([c for _, c in prof]); m = cs.min(); Db = Ds[cs.argmin()]
    def edge(lvl, side):
        idx = range(int(cs.argmin()), -1, -1) if side < 0 else range(int(cs.argmin()), len(Ds))
        prev = None
        for i in idx:
            if cs[i] - m > lvl:
                j = prev
                return float(Ds[j] + (Ds[i] - Ds[j]) * (lvl - (cs[j] - m)) / (cs[i] - cs[j]))
            prev = i
        return None
    res[subset] = dict(profile=prof, best_Delta=float(Db), dchi2_best=float(m),
                       r68=[edge(1, -1), edge(1, 1)], r95=[edge(4, -1), edge(4, 1)])
    print(f"{sample} {subset:8s}: best Delta ~ {Db} (dchi2 {m:+.2f} vs LCDM), 68%: {res[subset]['r68']}, 95%: {res[subset]['r95']}", flush=True)
    print('    ', ' '.join(f'{d:g}:{c:+.1f}' for d, c in prof), flush=True)
json.dump(res, open(outf, 'w'), indent=1)
print('done')
