"""Add Type Ia supernovae to the CBS fits: DESI DR2 BAO + Planck distance priors + SNe.
Usage: python -I cbs_sn.py <des|pp> <main|profile> <data_dir> <out.json>
  des = DES-Dovekie (recalibrated DES-SN5YR), inverse STAT+SYS covariance as published
  pp  = Pantheon+ (zHD > 0.01), STAT+SYS covariance
The SN absolute magnitude is marginalised analytically (flat prior), so SNe constrain shape only.
"""
import sys, os, math, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings('ignore')
import numpy as np
import cbs_extensions as M

# finer low-redshift grid so SN distances interpolate to < 1e-4 mag
M.SEGMENTS = [(0.0, -1.3, 0.002), (-1.3, -3.0, 0.005), (-3.0, -8.5, 0.01), (-8.5, -18.5, 0.05)]
ZGRID = [0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5]


def load_des(d):
    z, zh, mu = [], [], []
    with open(os.path.join(d, 'DES-Dovekie_HD.csv'), encoding='utf-8') as fh:
        for line in fh:
            if line.startswith('SN:'):
                f = line.split()
                z.append(float(f[3])); zh.append(float(f[4])); mu.append(float(f[5]))
    npz = np.load(os.path.join(d, 'STAT+SYS.npz'), allow_pickle=False)
    n = int(npz['nsn'][0])
    icov = np.zeros((n, n)); icov[np.triu_indices(n)] = npz['cov']
    il = np.tril_indices(n, -1); icov[il] = icov.T[il]
    assert n == len(z), (n, len(z))
    return np.array(z), np.array(zh), np.array(mu), icov


def load_pp(d):
    rows = np.genfromtxt(os.path.join(d, 'PantheonPlusSH0ES.dat'), names=True, dtype=None, encoding='utf-8')
    raw = np.loadtxt(os.path.join(d, 'PantheonPlusSH0ES_STAT_SYS.cov'))
    n = int(raw[0]); C = raw[1:].reshape(n, n)
    m = rows['zHD'] > 0.01
    C = C[m][:, m]
    return rows['zHD'][m], rows['zHEL'][m], rows['m_b_corr'][m], np.linalg.inv(C)


class SN:
    def __init__(self, z, zh, y, icov):
        self.n = len(z); self.x = -np.log1p(z); self.fac = 1 + zh; self.y = y; self.icov = icov
        self.s1 = icov.sum(axis=1); self.S = self.s1.sum()

    def chi2(self, bg, h):
        dm = np.interp(self.x, bg['x'], bg['chi'])
        mu = 5 * np.log10(self.fac * dm * M.C / (100 * h)) + 25
        r = self.y - mu
        return float(r @ (self.icov @ r) - (self.s1 @ r) ** 2 / self.S)


def parts(p, kind, sn):
    bg = M.background(p, kind)
    t, extra = M.theory(p, kind, bg)
    r = t - M.DATA
    return float(r @ M.ICOV @ r), sn.chi2(bg, p['h']), bg, t, extra


def chi2_tot(q, kind, names, fixed, sn):
    p = dict(fixed)
    for n_, val in zip(names, q):
        lo, hi = M.BOUNDS[n_]
        if not lo <= val <= hi:
            return 1e10
        p[n_] = val
    try:
        a, b, *_ = parts(p, kind, sn)
    except (ValueError, OverflowError, ZeroDivisionError, FloatingPointError):
        return 1e10
    c = a + b
    return c if math.isfinite(c) else 1e10


def fit2(kind, start, sn, fixed=None, restarts=2):
    fixed = fixed or {}
    names = [n_ for n_ in M.PARAMS[kind] if n_ not in fixed]
    x = np.array([start[n_] for n_ in names], float)
    f = lambda q: chi2_tot(q, kind, names, fixed, sn)
    best = None
    for _ in range(restarts + 1):
        x, v = M.nelder_mead(f, x, [M.STEP[n_] for n_ in names], tol=1e-5)
        if best is not None and best[1] - v < 1e-3:
            best = (x, v); break
        best = (x, v)
    p = dict(fixed); p.update(dict(zip(names, best[0])))
    return p, best[1]


def summarise(kind, p, c2, label, base):
    a, b, bg, t, extra = parts(p, kind, sn)
    row = dict(label=label, kind=kind, chi2=round(c2, 2), chi2_baocmb=round(a, 2), chi2_sn=round(b, 2),
               params={k: round(float(v), 4) for k, v in p.items()},
               Om0=round((p['wb'] + p['wc'] + M.OMNU) / p['h'] ** 2, 3), H0=round(100 * p['h'], 1))
    if base is not None:
        k = len([n_ for n_ in M.PARAMS[kind] if n_ not in ('wb', 'wc', 'h')])
        row['dchi2'] = round(c2 - base, 2); row['dAIC'] = round(c2 - base + 2 * k, 2)
    if kind in M.HOL:
        w_app, w_own = M.boundary_w(p, kind, bg, ZGRID)
        row['w_app'] = [round(float(w), 3) for w in w_app]; row['w_own'] = [round(float(w), 3) for w in w_own]
        st = dict(M.START); st.update(wb=p['wb'], wc=extra['wc_early'], h=p['h'])
        pc, _ = M.fit('cpl', st, data=t)          # shape seen by a DESI-style BAO+CMB w0wa fit
        row['w0_proj'] = round(pc['w0'], 3); row['wa_proj'] = round(pc['wa'], 3)
        row['future'] = M.future(p, kind)
    print(f"{label:26s} chi2={c2:8.2f} (BAO+CMB {a:6.2f}, SN {b:8.2f}) d={row.get('dchi2', 0):+7.2f} "
          f"Om0={row['Om0']:.3f} H0={row['H0']:.1f} " + ', '.join(f'{k}={v:.3f}' for k, v in p.items() if k not in ('wb', 'wc', 'h'))
          + (f" proj=({row['w0_proj']:+.2f},{row['wa_proj']:+.2f}) {row['future']}" if 'future' in row else ''), flush=True)
    return row


if __name__ == '__main__':
    sample, part, ddir, out = sys.argv[1:5]
    z, zh, y, icov = (load_des if sample == 'des' else load_pp)(ddir)
    sn = SN(z, zh, y, icov)
    print(f'{sample}: {sn.n} SNe, z = {z.min():.4f} .. {z.max():.3f}', flush=True)
    res = {}
    lc, c_l = fit2('lcdm', M.START, sn)
    res['lcdm'] = summarise('lcdm', lc, c_l, 'LCDM', None)
    base = c_l
    if part == 'main':
        p, c = fit2('cpl', dict(M.START, w0=-0.8, wa=-0.7), sn)
        res['cpl'] = summarise('cpl', p, c, 'w0wa (reference)', base)
        p, c = fit2('hde', dict(M.START, beta=0.7), sn)
        res['hde'] = summarise('hde', p, c, 'CBS minimal', base)
        b0 = p['beta']
        p, c = fit2('ihde', dict(M.START, beta=b0, xi=-0.05), sn)
        res['ihde'] = summarise('ihde', p, c, 'energy exchange, free', base)
        res['xi_scan'] = []
        for xi in [-0.1, -0.05, 0.05, 0.1]:
            p, c = fit2('ihde', dict(M.START, beta=b0), sn, fixed={'xi': xi})
            res['xi_scan'].append(summarise('ihde', p, c, f'xi={xi:+.2f}', base))
        M.BOUNDS['Delta'] = (0.0, 1.0)
        p, c = fit2('bhde', dict(M.START, beta=0.6, Delta=0.9), sn)
        res['bhde'] = summarise('bhde', p, c, 'fractal, Barrow range', base)
        p, c = fit2('ibhde', dict(M.START, beta=0.6, Delta=0.9, xi=0.0), sn)
        res['ibhde'] = summarise('ibhde', p, c, 'fractal + exchange', base)
    else:
        M.BOUNDS['Delta'] = (0.0, 10.0)
        res['delta_scan'] = []
        st = dict(M.START, beta=0.6)
        for D in [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 1.9, 2.1, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0]:
            p, c = fit2('bhde', st, sn, fixed={'Delta': D})
            res['delta_scan'].append(summarise('bhde', p, c, f'Delta={D:.2f}', base))
            st = dict(M.START); st.update({k: p[k] for k in ('wb', 'wc', 'h', 'beta')})
        bestD = min(res['delta_scan'], key=lambda r: r['chi2'])
        M.BOUNDS['Delta'] = (2.05, 10.0) if bestD['params']['Delta'] > 2 else (0.0, 2.0 - 1e-3)
        st = dict(M.START); st.update(bestD['params'])
        p, c = fit2('bhde', st, sn)
        res['gen'] = summarise('bhde', p, c, 'boundary exponent free', base)
    json.dump(res, open(out, 'w'), indent=1, default=float)
    print('done', flush=True)
