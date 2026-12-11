"""Key fits for one supernova sample and one set of CMB priors.
Usage: python -I cbs_runset.py <des|pp|u3> <p18|pact> <out.json>"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_tools as T
M, S = T.M, T.S

sample, cmb, outf = sys.argv[1:4]
T.set_cmb(cmb)
sn = T.load(sample)
S.sn = sn                     # summarise() reads the module-level sn
res = dict(sample=sample, cmb=cmb, n_sn=sn.n)
lc, cl = S.fit2('lcdm', M.START, sn, restarts=3)
res['lcdm'] = S.summarise('lcdm', lc, cl, 'LCDM', None); base = cl
b = {k: lc[k] for k in ('wb', 'wc', 'h')}
pc, cc = min((S.fit2('cpl', dict(M.START, **b, w0=w0, wa=wa), sn) for w0, wa in ((-0.8, -0.7), (-0.6, -1.2), (-1.0, 0.0))), key=lambda r: r[1])
res['cpl'] = S.summarise('cpl', pc, cc, 'w0wa', base)
p, c = S.fit2('hde', dict(M.START, **b, beta=0.7), sn)
res['area_law'] = dict(dchi2=round(c - base, 2), beta=round(p['beta'], 3))
print('area law', res['area_law'], flush=True)
p, c = min((S.fit2('bhde', dict(M.START, **b, beta=be), sn, fixed={'Delta': 1.0}) for be in (0.55, 0.8)), key=lambda r: r[1])
res['barrow_limit'] = dict(dchi2=round(c - base, 2), beta=round(p['beta'], 3))
print('Barrow limit', res['barrow_limit'], flush=True)
p, c = min((S.fit2('bhde', dict(M.START, **b, beta=be), sn, fixed={'Delta': T.R2}) for be in (0.58, 0.85)), key=lambda r: r[1])
res['d2sqrt2'] = S.summarise('bhde', p, c, 'Delta=2sqrt2', base)
prof, st = [(2.0, 0.0)], dict(M.START, **b, beta=0.6)
for D in (2.25, 2.5, 2.75, 3.0, 3.25, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0):
    best = None
    for be in (st['beta'], 0.6, 0.9):
        q, cq = S.fit2('bhde', dict(st, beta=be), sn, fixed={'Delta': D})
        if best is None or cq < best[1]:
            best = (q, cq)
    q, cq = best; st = dict(M.START, **{k: q[k] for k in ('wb', 'wc', 'h', 'beta')})
    prof.append((D, round(cq - base, 3)))
    print(f'  Delta={D}: {cq - base:+.2f}', flush=True)
Ds = np.array([d for d, _ in prof]); cs = np.array([x for _, x in prof]); i0 = int(cs.argmin())
M.BOUNDS['Delta'] = (2.05, 10.0)
q0 = dict(M.START, **b, beta=0.6, Delta=float(Ds[i0]))
pf, cf = S.fit2('bhde', q0, sn)
if cf - base < cs.min():
    prof.append((round(pf['Delta'], 3), round(cf - base, 3)))
res['free'] = S.summarise('bhde', pf, cf, 'Delta free', base)
prof.sort(); Ds = np.array([d for d, _ in prof]); cs = np.array([x for _, x in prof]); m = cs.min(); i0 = int(cs.argmin())


def edge(lvl, side):
    rng = range(i0, -1, -1) if side < 0 else range(i0, len(Ds)); prev = None
    for i in rng:
        if cs[i] - m > lvl:
            return float(Ds[prev] + (Ds[i] - Ds[prev]) * (lvl - (cs[prev] - m)) / (cs[i] - cs[prev]))
        prev = i
    return None


res['profile'] = prof
res['Delta_best'] = float(Ds[i0]); res['r68'] = [edge(1, -1), edge(1, 1)]; res['r95'] = [edge(4, -1), edge(4, 1)]
res['lambda_above_best'] = float(0.0 - m); res['d2sqrt2_above_best'] = float(res['d2sqrt2']['dchi2'] - m)
print(f"SUMMARY {sample}/{cmb}: w0wa {res['cpl']['dchi2']:+.2f} | area {res['area_law']['dchi2']:+.2f} | Barrow {res['barrow_limit']['dchi2']:+.2f} | 2sqrt2 {res['d2sqrt2']['dchi2']:+.2f} | free {m:+.2f} at Delta {Ds[i0]:.2f}, 68% {res['r68']}, 95% {res['r95']}", flush=True)
json.dump(res, open(outf, 'w'), indent=1, default=float)
