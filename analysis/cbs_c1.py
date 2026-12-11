"""Delta = 2*sqrt(2) (c = 1 quantum-surface conjecture): best fit, projected (w0, wa), future."""
import sys, os, json, math, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings('ignore')
import cbs_sn as S, cbs_extensions as M
ds, ddir, out = sys.argv[1:4]
M.BOUNDS['Delta'] = (0.0, 10.0)
S.sn = S.SN(*(S.load_des if ds == 'des' else S.load_pp)(ddir))
_, c_l = S.fit2('lcdm', M.START, S.sn)
p, c = S.fit2('bhde', dict(M.START, beta=0.58), S.sn, fixed={'Delta': 2 * math.sqrt(2)})
row = S.summarise('bhde', p, c, 'Delta=2sqrt2', c_l)
json.dump(row, open(out, 'w'), indent=1, default=float)
