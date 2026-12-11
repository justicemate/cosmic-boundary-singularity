"""Fits at Delta just below 3 (last exponents whose ending has infinite curvature)."""
import sys, os, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings('ignore')
import cbs_sn as S, cbs_extensions as M
ds, ddir, out = sys.argv[1:4]
M.BOUNDS['Delta'] = (0.0, 10.0)
res = []
if ds == 'none':
    _, c_l = M.fit('lcdm', M.START)
    for D in (2.75, 2.9, 2.95):
        p, c = M.fit('bhde', dict(M.START, beta=0.56), fixed={'Delta': D})
        res.append(dict(Delta=D, dchi2=round(c - c_l, 2), beta=round(p['beta'], 3), future=M.future(p, 'bhde')))
        print(res[-1], flush=True)
else:
    S.sn = S.SN(*(S.load_des if ds == 'des' else S.load_pp)(ddir))
    _, c_l = S.fit2('lcdm', M.START, S.sn)
    for D in (2.75, 2.9, 2.95):
        p, c = S.fit2('bhde', dict(M.START, beta=0.6), S.sn, fixed={'Delta': D})
        res.append(dict(Delta=D, dchi2=round(c - c_l, 2), beta=round(p['beta'], 3), H0=round(100*p['h'], 1), future=M.future(p, 'bhde')))
        print(res[-1], flush=True)
json.dump(res, open(out, 'w'), indent=1, default=float)
