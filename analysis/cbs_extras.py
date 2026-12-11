"""Extra checks for the paper revision (DESI DR2 BAO + Planck 2018 priors + DES-Dovekie unless stated).
  1. Fraction of the energy density in the boundary at recombination (validity of compressed CMB priors).
  2. Uncertainties on the Delta = 2*sqrt2 predictions (beta profile) and on the free-Delta ending.
  3. Asimov forecast: how much smaller distance errors must be to separate Delta values.
  4. Data for the spacetime-diagram and w(z) figures.
Usage: python -I cbs_extras.py out.json
"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_tools as T
M, S = T.M, T.S
R2 = T.R2
out = {}
sn = T.load('des')
REAL_DATA, REAL_Y = M.DATA.copy(), sn.y.copy()
c1 = {k: float(v) for k, v in json.load(open('c1_des.json'))['params'].items()}
c1['Delta'] = R2
gen = {k: float(v) for k, v in json.load(open('sn_des_prof.json'))['gen']['params'].items()}
lcdm_chi2 = json.load(open('sn_des_main.json'))['lcdm']['chi2']


def turnaround_z(p, bg=None):
    bg = bg or M.background(p, 'bhde')
    x, dv = bg['x'], np.gradient(bg['v'], bg['x'])
    m = x > -4
    x, dv = x[m], dv[m]
    s = np.where(np.sign(dv[:-1]) != np.sign(dv[1:]))[0]
    if len(s) == 0:
        return None
    i = s[0]
    xc = x[i] - dv[i] * (x[i + 1] - x[i]) / (dv[i + 1] - dv[i])
    return float(math.exp(-xc) - 1)


# ---------- 1. boundary energy at recombination ----------
rec = {}
for lab, p in (('Delta=2sqrt2', c1), ('Delta free', gen)):
    bg = M.background(p, 'bhde')
    xs = -math.log(1 + 1090.0)
    v = np.interp(xs, bg['x'], bg['v']); E = np.interp(xs, bg['x'], bg['E'])
    rec[lab] = dict(frac_rec=float(math.exp(v) / E ** 2),
                    frac_z10=float(np.interp(-math.log(11), bg['x'], np.exp(bg['v'])) / np.interp(-math.log(11), bg['x'], bg['E']) ** 2))
    print('recombination', lab, rec[lab], flush=True)
out['recombination'] = rec

# ---------- 2. prediction uncertainties ----------
tr = json.load(open('track_des.json'))['tracks']['2.8284']
b = np.array([r['beta'] for r in tr]); d = np.array([r['dchi2'] for r in tr])
w0 = np.array([r['w0'] for r in tr]); wa = np.array([r['wa'] for r in tr])
bb = np.linspace(b[0], b[-1], 2001)
cs = np.polyfit(b, d, 4); dd = np.polyval(cs, bb)
ib = int(np.argmin(dd)); dmin = dd[ib]
inside = bb[dd <= dmin + 1]
blo, bhi, bbest = float(inside[0]), float(inside[-1]), float(bb[ib])
pred = dict(beta_best=bbest, beta_lo=blo, beta_hi=bhi, dchi2_min=float(dmin))
for lab, bv in (('best', bbest), ('lo', blo), ('hi', bhi)):
    st = dict(M.START, **{k: c1[k] for k in ('wb', 'wc', 'h')})
    p, c = S.fit2('bhde', dict(st, beta=bv), sn, fixed={'Delta': R2, 'beta': bv})
    f = M.future(p, 'bhde')
    pred[lab] = dict(params=p, dchi2=c - lcdm_chi2, t_Gyr=f.get('t_Gyr'), a_end=f.get('a_end'),
                     z_turn=turnaround_z(p), w0=float(np.interp(bv, b, w0)), wa=float(np.interp(bv, b, wa)))
    print('2sqrt2', lab, {k: v for k, v in pred[lab].items() if k != 'params'}, flush=True)
out['pred_2sqrt2'] = pred
free = {}
for D in (3.0, gen['Delta'], 4.5):
    st = dict(M.START, **{k: gen[k] for k in ('wb', 'wc', 'h')}, beta=gen['beta'])
    p, c = S.fit2('bhde', st, sn, fixed={'Delta': D})
    f = M.future(p, 'bhde')
    free[f'{D:.2f}'] = dict(dchi2=c - lcdm_chi2, t_Gyr=f.get('t_Gyr'), a_end=f.get('a_end'), z_turn=turnaround_z(p), fate=f.get('fate'))
    print('free', D, free[f'{D:.2f}'], flush=True)
out['free_range'] = free

# ---------- 3. Asimov forecast ----------
fc = {}
for lab, truth, tests in (('truth Delta=2sqrt2', c1, [3.0, gen['Delta']]), ('truth Delta=%.2f' % gen['Delta'], gen, [3.0, R2])):
    t0, mu0 = T.model_data(truth, 'bhde', sn)
    M.DATA = t0; sn.y = mu0
    base = dict(M.START, **{k: truth[k] for k in ('wb', 'wc', 'h')}, beta=truth['beta'])
    _, c_true = S.fit2('bhde', base, sn, fixed={'Delta': truth['Delta']})
    row = dict(chi2_at_truth=c_true)
    for D in tests:
        _, c = S.fit2('bhde', base, sn, fixed={'Delta': D})
        row[f'Delta={D:.3f}'] = c - c_true
    _, cl = S.fit2('lcdm', dict(M.START, **{k: truth[k] for k in ('wb', 'wc', 'h')}), sn)
    row['LCDM'] = cl - c_true
    fc[lab] = row
    print('forecast', lab, row, flush=True)
M.DATA, sn.y = REAL_DATA, REAL_Y
out['asimov'] = fc

# ---------- 4. figure data ----------
def history(p):
    """past from the background grid, future by RK4 to the closing of the horizon; units c/H0 and 1/H0."""
    bg = M.background(p, 'bhde')
    x, E = bg['x'], bg['E']
    a = np.exp(x)
    # cosmic time and conformal time from a -> 0 (x from -18.5)
    tt = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(x))])
    eta = np.concatenate([[0], np.cumsum(0.5 * (1 / (a[1:] * E[1:]) + 1 / (a[:-1] * E[:-1])) * np.diff(x))])
    t0, eta0 = tt[-1], eta[-1]
    rhs, info, (u, v) = M.make_rhs(p, 'bhde')
    xf, tf, ef = [0.0], [t0], [eta0]
    xx, t, e = 0.0, t0, eta0
    while xx < 40:
        k1 = rhs(xx, u, v)
        if not all(map(math.isfinite, k1)):
            break
        h = min(0.01, 0.02 / max(abs(k1[1]), 1e-9))
        if h < 1e-10:
            break
        k2 = rhs(xx + h / 2, u + h / 2 * k1[0], v + h / 2 * k1[1])
        k3 = rhs(xx + h / 2, u + h / 2 * k2[0], v + h / 2 * k2[1])
        k4 = rhs(xx + h, u + h * k3[0], v + h * k3[1])
        t += h / 6 * (1 / k1[4] + 2 / k2[4] + 2 / k3[4] + 1 / k4[4])
        e += h / 6 * (math.exp(-xx) / k1[4] + 2 * math.exp(-(xx + h / 2)) / k2[4] + 2 * math.exp(-(xx + h / 2)) / k3[4] + math.exp(-(xx + h)) / k4[4])
        u += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        xx += h
        xf.append(xx); tf.append(t); ef.append(e)
    eta_s = ef[-1]
    X = np.concatenate([x, np.array(xf[1:])]); Tt = np.concatenate([tt, np.array(tf[1:])]); Et = np.concatenate([eta, np.array(ef[1:])])
    L = np.exp(X) * (eta_s - Et)                 # proper event-horizon radius, c/H0
    hub_Gyr = 977.792 / (100 * p['h'])
    hub_Gpc = M.C / (100 * p['h']) / 1000
    sel = X > -9
    return dict(t_Gyr=(Tt[sel] * hub_Gyr).tolist(), eta=(Et[sel]).tolist(), a=np.exp(X[sel]).tolist(),
                L_Gpc=(L[sel] * hub_Gpc).tolist(), t0_Gyr=t0 * hub_Gyr, eta0=eta0, eta_s=eta_s,
                ts_Gyr=tf[-1] * hub_Gyr, hub_Gpc=hub_Gpc)


figs = {'hist_2sqrt2': history(c1)}
print('history: t0 %.2f Gyr, t_s %.2f Gyr, eta0 %.3f, eta_s %.3f' % (figs['hist_2sqrt2']['t0_Gyr'], figs['hist_2sqrt2']['ts_Gyr'],
      figs['hist_2sqrt2']['eta0'], figs['hist_2sqrt2']['eta_s']), flush=True)
zg = np.linspace(0, 2.5, 126)
for lab, p in (('2sqrt2', c1), ('free', gen)):
    bg = M.background(p, 'bhde')
    figs['w_' + lab] = M.boundary_w(p, 'bhde', bg, zg)[1].tolist()
g = json.load(open('w0wa_grid_des.json'))
best = g['best']; cmin = min(r[2] for r in g['grid'])
# quadratic fit to the profile grid near its minimum, then the 68% (2 parameter) ellipse
pts = np.array([r for r in g['grid'] if r[2] - cmin <= 12.0])
X0, Y0 = pts[:, 0] - best['w0'], pts[:, 1] - best['wa']
A = np.column_stack([X0 ** 2, X0 * Y0, Y0 ** 2, X0, Y0, np.ones_like(X0)])
q = np.linalg.lstsq(A, pts[:, 2], rcond=None)[0]
Hm = np.array([[2 * q[0], q[1]], [q[1], 2 * q[2]]])
cen = -np.linalg.solve(Hm, q[3:5])
Cv = 2 * np.linalg.inv(Hm)
ev, evec = np.linalg.eigh(Cv)
th = np.linspace(0, 2 * np.pi, 721)
ell = (evec @ (np.sqrt(2.30 * ev)[:, None] * np.array([np.cos(th), np.sin(th)]))).T + cen + [best['w0'], best['wa']]
band = ell.tolist()
figs_cov = dict(sig_w0=float(np.sqrt(Cv[0, 0])), sig_wa=float(np.sqrt(Cv[1, 1])), corr=float(Cv[0, 1] / np.sqrt(Cv[0, 0] * Cv[1, 1])))
print('w0wa gaussian', figs_cov, flush=True)
W = np.array([w0_ + wa_ * zg / (1 + zg) for w0_, wa_ in band])
figs['z'] = zg.tolist(); figs['w0wa_lo'] = W.min(0).tolist(); figs['w0wa_hi'] = W.max(0).tolist()
figs['w0wa_best'] = (best['w0'] + best['wa'] * zg / (1 + zg)).tolist(); figs['w0wa_cov'] = figs_cov
out['figs'] = figs
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
print('done', flush=True)
