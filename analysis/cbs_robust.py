"""Robustness: (a) drop each DESI DR2 tracer in turn; (b) add the SH0ES H0 measurement.
Data: DESI DR2 BAO + Planck distance priors + DES-Dovekie SNe.  Usage: python -I cbs_robust.py <out.json>"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_tools as T
M, S = T.M, T.S

sn = T.load('des')
ICOV_FULL = M.ICOV.copy()
TRACERS = {'BGS z=0.30': [0], 'LRG z=0.51': [1, 2], 'LRG z=0.71': [3, 4], 'LRG+ELG z=0.93': [5, 6],
           'ELG z=1.32': [7, 8], 'QSO z=1.48': [9, 10], 'Lya z=2.33': [11, 12]}
covb = np.linalg.inv(ICOV_FULL[:13, :13])
main = json.load(open(T.MAIN['des']))
lc, cp, c1 = T.params(T.MAIN['des'], 'lcdm'), T.params(T.MAIN['des'], 'cpl'), T.params(T.C1['des'])
gen = T.params(T.PROF['des'], 'gen')


def fits(extra_h0=None):
    """LCDM, w0wa, CBS(2sqrt2), CBS free (Delta>2), with the current M.ICOV; optional H0 prior."""
    orig = S.chi2_tot
    if extra_h0:
        def ch(q, kind, names, fixed, sn_):
            c = orig(q, kind, names, fixed, sn_)
            p = dict(fixed); p.update(dict(zip(names, q)))
            return c + ((100 * p['h'] - extra_h0[0]) / extra_h0[1]) ** 2 if c < 1e9 else c
        S.chi2_tot = ch
    try:
        pl, cl = S.fit2('lcdm', dict(M.START, **{k: lc[k] for k in ('wb', 'wc', 'h')}), sn)
        b = {k: pl[k] for k in ('wb', 'wc', 'h')}
        pc, cc = min((S.fit2('cpl', dict(M.START, **b, w0=w0, wa=wa), sn) for w0, wa in ((cp['w0'], cp['wa']), (-1.0, 0.0))), key=lambda r: r[1])
        pf, cf = min((S.fit2('bhde', dict(M.START, **b, beta=be), sn, fixed={'Delta': T.R2}) for be in (c1['beta'], 0.85)), key=lambda r: r[1])
        M.BOUNDS['Delta'] = (2.05, 10.0)
        pg, cg = min((S.fit2('bhde', dict(M.START, **b, beta=gen['beta'], Delta=D), sn) for D in (gen['Delta'], 3.0)), key=lambda r: r[1])
    finally:
        S.chi2_tot = orig
    r = lambda p: round(100 * p['h'], 2)
    return dict(lcdm=round(cl, 2), w0wa=round(cc - cl, 2), cbs_2sqrt2=round(cf - cl, 2), cbs_free=round(cg - cl, 2),
                Delta_free=round(pg['Delta'], 2), H0=dict(lcdm=r(pl), w0wa=r(pc), cbs_2sqrt2=r(pf), cbs_free=r(pg)))


out = {'all data': fits()}
print('all data', out['all data'], flush=True)
for name, idx in TRACERS.items():
    keep = [i for i in range(13) if i not in idx]
    ic = ICOV_FULL.copy(); ic[:13, :13] = 0
    ic[np.ix_(keep, keep)] = np.linalg.inv(covb[np.ix_(keep, keep)])
    M.ICOV = ic
    out[f'without {name}'] = fits()
    print(f'without {name}', out[f'without {name}'], flush=True)
M.ICOV = ICOV_FULL
out['with SH0ES H0 = 73.04 +- 1.04'] = fits((73.04, 1.04))
print('with SH0ES', out['with SH0ES H0 = 73.04 +- 1.04'], flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
print('done')
