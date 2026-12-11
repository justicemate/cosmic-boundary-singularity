"""Where CBS lands in DESI's (w0, wa) plane as beta varies at fixed Delta, versus the w0wa
confidence region from the same data (Gaussian approximation from the Hessian).
Usage: python -I cbs_track.py <des|pp> <out.json>"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_tools as T
M, S = T.M, T.S

sample, outf = sys.argv[1], sys.argv[2]
sn = T.load(sample)
main = json.load(open(T.MAIN[sample])); base = main['lcdm']['chi2']
pc = {k: float(v) for k, v in main['cpl']['params'].items()}
out = dict(sample=sample, w0wa=dict(w0=pc['w0'], wa=pc['wa'], dchi2=main['cpl']['chi2'] - base), tracks={})
for D in (2.5, T.R2, 3.2, 3.7, 4.5):
    tr, st = [], dict(M.START, **{k: pc[k] for k in ('wb', 'wc', 'h')})
    for beta in np.arange(0.40, 0.851, 0.05):
        p, c = S.fit2('bhde', dict(st, beta=beta), sn, fixed={'Delta': D, 'beta': float(beta)})
        st = {k: p[k] for k in ('wb', 'wc', 'h')}; st = dict(M.START, **st)
        t, _ = M.theory(p, 'bhde')
        ex = M.theory(p, 'bhde')[1]
        s2 = dict(M.START, wb=p['wb'], wc=ex['wc_early'], h=p['h'])
        pp_, _ = M.fit('cpl', s2, data=t)
        row = dict(beta=round(float(beta), 3), dchi2=round(c - base, 2), w0=round(pp_['w0'], 3), wa=round(pp_['wa'], 3))
        tr.append(row)
        print(f"  Delta={D:.3f} beta={beta:.2f}: dchi2={row['dchi2']:+7.2f}  (w0,wa)=({row['w0']:+.3f},{row['wa']:+.3f})", flush=True)
    out['tracks'][f'{D:.4f}'] = tr
json.dump(out, open(outf, 'w'), indent=1)
print('done')
