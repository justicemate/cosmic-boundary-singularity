"""Fixed-Delta fits at chosen exponents. Usage: python -I cbs_points.py <none|des|pp> <data_dir> <out.json> D1 D2 ..."""
import sys, os, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings('ignore')
import cbs_sn as S, cbs_extensions as M
ds, ddir, out = sys.argv[1:4]
Ds = [float(v) for v in sys.argv[4:]]
M.BOUNDS['Delta'] = (0.0, 10.0)
res = []
if ds == 'none':
    _, c_l = M.fit('lcdm', M.START)
else:
    S.sn = S.SN(*(S.load_des if ds == 'des' else S.load_pp)(ddir))
    _, c_l = S.fit2('lcdm', M.START, S.sn)
for D in Ds:
    st = dict(M.START, beta=0.6)
    if ds == 'none':
        p, c = M.fit('bhde', st, fixed={'Delta': D})
    else:
        p, c = S.fit2('bhde', st, S.sn, fixed={'Delta': D})
    res.append(dict(Delta=D, dchi2=round(c - c_l, 2), beta=round(float(p['beta']), 3), H0=round(100*float(p['h']), 1),
                    Om0=round((p['wb'] + p['wc'] + M.OMNU) / p['h'] ** 2, 3), future=M.future(p, 'bhde')))
    print(res[-1], flush=True)
json.dump(res, open(out, 'w'), indent=1, default=float)
