"""Profile chi2 on a (w0, wa) grid (omega_b, omega_c, h refitted at each point) for the w0wa contours.
Usage: python -I cbs_w0wa_grid.py <des|pp> <out.json>"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_tools as T
M, S = T.M, T.S
sample, outf = sys.argv[1], sys.argv[2]
sn = T.load(sample)
main = json.load(open(T.MAIN[sample])); base = main['lcdm']['chi2']; cp = T.params(T.MAIN[sample], 'cpl')
W0 = np.round(np.arange(-1.05, -0.449, 0.05), 3); WA = np.round(np.arange(-2.0, 0.51, 0.2), 3)
grid = []
for w0 in W0:
    st = dict(M.START, **{k: cp[k] for k in ('wb', 'wc', 'h')})
    for wa in WA:
        p, c = S.fit2('cpl', dict(st, w0=float(w0), wa=float(wa)), sn, fixed={'w0': float(w0), 'wa': float(wa)})
        st = dict(M.START, **{k: p[k] for k in ('wb', 'wc', 'h')})
        grid.append([float(w0), float(wa), round(c - base, 3)])
    print(w0, 'row done', flush=True)
json.dump(dict(best=dict(w0=cp['w0'], wa=cp['wa'], dchi2=main['cpl']['chi2'] - base), grid=grid), open(outf, 'w'))
print('done')
