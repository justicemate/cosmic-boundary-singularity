"""Test two CBS extensions against DESI DR2 BAO + Planck 2018 CMB distance priors.

Models (flat; baryons, CDM, 0.06 eV neutrino treated as matter, radiation N_eff=3.046):
  lcdm   : cosmological constant
  cpl    : w0waCDM (validation against DESI DR2's published DESI+CMB result)
  hde    : CBS minimal = boundary (event-horizon) energy, rho_b = 3 beta^2 M_P^2 / L^2
  ihde   : CBS + energy exchange with dark matter, Q = 3 xi H rho_b  (xi>0: boundary -> DM)
  bhde   : CBS + fractal (Barrow) boundary, rho_b ~ L^(Delta-2), 0 <= Delta <= 1
  ibhde  : both
The boundary density is fixed by geometry:  d ln rho_b / d ln a = (Delta-2)(1 - 1/(H L)),
L = future event horizon, with beta defined by H0 L0 = beta / sqrt(Omega_b0) (beta = HDE 'c' when Delta = 0).
Data: DESI DR2 BAO, arXiv:2503.14738 Table 4.  CMB: Chen, Huang & Wang 2019 (arXiv:1808.05724),
Planck 2018 TT,TE,EE+lowE distance priors (R, l_A, omega_b), inverse covariance from their appendix.
"""
import math, sys, json
import numpy as np

C = 299792.458
TH = 2.7255 / 2.7
OMNU = 0.06 / 93.14
WR = 2.4728e-5 * (1 + 0.2271 * 3.046)      # photons + massless neutrinos (h^2 units)

# ---------------- data ----------------
DV = [(0.295, 7.942, 0.075)]
MH = [(0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
      (0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
      (0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
      (1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
      (1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
      (2.330, 38.988, 0.531, 8.632, 0.101, -0.431)]
d_bao = [DV[0][1]]
cov_bao = np.zeros((13, 13)); cov_bao[0, 0] = DV[0][2] ** 2
for i, (z, dm, sdm, dh, sdh, r) in enumerate(MH):
    j = 1 + 2 * i
    d_bao += [dm, dh]
    cov_bao[j, j] = sdm ** 2; cov_bao[j + 1, j + 1] = sdh ** 2
    cov_bao[j, j + 1] = cov_bao[j + 1, j] = r * sdm * sdh
CMB_MEAN = [1.750235, 301.4707, 0.02235976]
CMB_ICOV = np.array([[94392.3971, -1360.4913, 1664517.2916],
                     [-1360.4913, 161.4349, 3671.6180],
                     [1664517.2916, 3671.6180, 79719182.5162]])
DATA = np.array(d_bao + CMB_MEAN)
ICOV = np.zeros((16, 16))
ICOV[:13, :13] = np.linalg.inv(cov_bao)
ICOV[13:, 13:] = CMB_ICOV

PARAMS = {'lcdm': ['wb', 'wc', 'h'],
          'cpl': ['wb', 'wc', 'h', 'w0', 'wa'],
          'hde': ['wb', 'wc', 'h', 'beta'],
          'ihde': ['wb', 'wc', 'h', 'beta', 'xi'],
          'bhde': ['wb', 'wc', 'h', 'beta', 'Delta'],
          'ibhde': ['wb', 'wc', 'h', 'beta', 'xi', 'Delta']}
BOUNDS = {'wb': (0.015, 0.03), 'wc': (0.0, 0.2), 'h': (0.45, 0.95), 'w0': (-3, 1), 'wa': (-6, 4),
          'beta': (0.2, 3.0), 'xi': (-0.6, 0.6), 'Delta': (0.0, 1.0)}
STEP = {'wb': 3e-4, 'wc': 3e-3, 'h': 0.01, 'w0': 0.1, 'wa': 0.3, 'beta': 0.1, 'xi': 0.04, 'Delta': 0.2}
HOL = ('hde', 'ihde', 'bhde', 'ibhde')


def zstar(wb, wm):
    g1 = 0.0783 * wb ** -0.238 / (1 + 39.5 * wb ** 0.763)
    g2 = 0.560 / (1 + 21.1 * wb ** 1.81)
    return 1048 * (1 + 0.00124 * wb ** -0.738) * (1 + g1 * wm ** g2)


def rdrag(wb, wcb):  # Aubourg et al. 2015, Mpc
    return 55.154 * math.exp(-72.3 * (OMNU + 0.0006) ** 2) / (wcb ** 0.25351 * wb ** 0.12807)


def make_rhs(p, kind):
    wb, wc, h = p['wb'], p['wc'], p['h']
    h2 = h * h
    Or, Obn, Oc = WR / h2, (wb + OMNU) / h2, wc / h2
    Ode = 1 - Or - Obn - Oc
    if Ode <= 0:
        raise ValueError('no dark energy')
    rb = 31500 * wb * TH ** -4
    exp, sqrt = math.exp, math.sqrt
    if kind in HOL:
        D = p.get('Delta', 0.0); xi = p.get('xi', 0.0)
        H0L0 = p['beta'] / sqrt(Ode); lnr0 = math.log(Ode); inv = 1.0 / (D - 2.0)

        def rhs(x, u, v):
            a = exp(x); ia = 1.0 / a
            rde = exp(v)
            E2 = Or * ia ** 4 + (Obn + u) * ia ** 3 + rde
            E = sqrt(E2)
            HL = E * H0L0 * exp((v - lnr0) * inv)
            cs = 1.0 / sqrt(3 * (1 + rb * a))
            return 3 * xi * rde * a ** 3, (D - 2.0) * (1.0 - 1.0 / HL), -ia / E, -cs * ia / E, E
        v0 = lnr0
    else:
        w0 = p.get('w0', -1.0); wa = p.get('wa', 0.0)

        def rhs(x, u, v):
            a = exp(x); ia = 1.0 / a
            rde = Ode * exp(-3 * (1 + w0 + wa) * x - 3 * wa * (1 - a))
            E2 = Or * ia ** 4 + (Obn + Oc) * ia ** 3 + rde
            E = sqrt(E2)
            cs = 1.0 / sqrt(3 * (1 + rb * a))
            return 0.0, 0.0, -ia / E, -cs * ia / E, E
        v0 = 0.0
    return rhs, dict(Or=Or, Obn=Obn, Oc=Oc, Ode=Ode, h2=h2), (Oc, v0)


SEGMENTS = [(0.0, -3.0, 0.005), (-3.0, -8.5, 0.01), (-8.5, -18.5, 0.05)]


def background(p, kind):
    rhs, info, (u, v) = make_rhs(p, kind)
    chi = S = 0.0
    X, U, V, CH, SS, EE = [], [], [], [], [], []
    for xa, xb, hh in SEGMENTS:
        n = int(round((xa - xb) / hh)); h = -hh
        x = xa
        for k in range(n + (1 if xb == SEGMENTS[-1][1] else 0)):
            k1 = rhs(x, u, v)
            X.append(x); U.append(u); V.append(v); CH.append(chi); SS.append(S); EE.append(k1[4])
            if k == n:
                break
            k2 = rhs(x + h / 2, u + h / 2 * k1[0], v + h / 2 * k1[1])
            k3 = rhs(x + h / 2, u + h / 2 * k2[0], v + h / 2 * k2[1])
            k4 = rhs(x + h, u + h * k3[0], v + h * k3[1])
            u += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            v += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            chi += h / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
            S += h / 6 * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
            x += h
    o = np.argsort(X)
    bg = {k: np.array(arr)[o] for k, arr in zip(['x', 'u', 'v', 'chi', 'S', 'E'], [X, U, V, CH, SS, EE])}
    bg.update(info)
    if not np.all(np.isfinite(bg['E'])):
        raise ValueError('non-finite')
    return bg


def theory(p, kind, bg=None):
    bg = bg or background(p, kind)
    wb, h2 = p['wb'], bg['h2']; h = math.sqrt(h2)
    wc_e = bg['u'][0] * h2                     # CDM density before any exchange (early times)
    wm_e = wb + wc_e + OMNU
    zs = zstar(wb, wm_e); xs = -math.log(1 + zs)
    chis = np.interp(xs, bg['x'], bg['chi']); Ss = np.interp(xs, bg['x'], bg['S'])
    S_inf = bg['S'][0] + math.exp(bg['x'][0]) / (math.sqrt(3) * math.sqrt(bg['Or']))
    rs = S_inf - Ss
    R = math.sqrt(wm_e / h2) * chis
    lA = math.pi * chis / rs
    rd = rdrag(wb, wb + wc_e) * 100 * h / C    # in c/H0 units
    out = []
    for z, *_ in DV:
        xz = -math.log(1 + z)
        dm = np.interp(xz, bg['x'], bg['chi']); dh = 1 / np.interp(xz, bg['x'], bg['E'])
        out.append((z * dm * dm * dh) ** (1 / 3) / rd)
    for z, *_ in MH:
        xz = -math.log(1 + z)
        out += [np.interp(xz, bg['x'], bg['chi']) / rd, 1 / np.interp(xz, bg['x'], bg['E']) / rd]
    return np.array(out + [R, lA, wb]), dict(zstar=zs, rd_Mpc=rdrag(wb, wb + wc_e), wc_early=wc_e,
                                              Om_early=wm_e / h2)


def chi2(q, kind, names, fixed, data=DATA):
    p = dict(fixed)
    for n_, val in zip(names, q):
        lo, hi = BOUNDS[n_]
        if not lo <= val <= hi:
            return 1e10
        p[n_] = val
    try:
        t, _ = theory(p, kind)
    except (ValueError, OverflowError, ZeroDivisionError):
        return 1e10
    r = t - data
    val = float(r @ ICOV @ r)
    return val if math.isfinite(val) else 1e10


def nelder_mead(f, x0, step, maxiter=4000, tol=1e-7):
    n = len(x0)
    pts = [np.array(x0, float)] + [np.array(x0, float) + np.eye(n)[i] * step[i] for i in range(n)]
    vals = [f(p) for p in pts]
    for _ in range(maxiter):
        o = np.argsort(vals); pts = [pts[i] for i in o]; vals = [vals[i] for i in o]
        if vals[-1] - vals[0] < tol and vals[0] < 1e9:
            break
        cen = np.mean(pts[:-1], axis=0)
        xr = cen + (cen - pts[-1]); fr = f(xr)
        if fr < vals[0]:
            xe = cen + 2 * (cen - pts[-1]); fe = f(xe)
            pts[-1], vals[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            xc = cen + 0.5 * ((xr if fr < vals[-1] else pts[-1]) - cen); fc = f(xc)
            if fc < min(fr, vals[-1]):
                pts[-1], vals[-1] = xc, fc
            else:
                for i in range(1, n + 1):
                    pts[i] = pts[0] + 0.5 * (pts[i] - pts[0]); vals[i] = f(pts[i])
    i = int(np.argmin(vals))
    return pts[i], vals[i]


def fit(kind, start, fixed=None, data=DATA, restarts=3, names=None):
    fixed = fixed or {}
    names = names or [n_ for n_ in PARAMS[kind] if n_ not in fixed]
    x = np.array([start[n_] for n_ in names], float)
    best = None
    for r in range(restarts):
        x, v = nelder_mead(lambda q: chi2(q, kind, names, fixed, data), x, [STEP[n_] for n_ in names])
        if best is not None and best[1] - v < 1e-4:
            best = (x, v); break
        best = (x, v)
    p = dict(fixed); p.update(dict(zip(names, best[0])))
    return p, best[1]


def boundary_w(p, kind, bg, zgrid):
    """apparent w (what a non-interacting w(z) fit sees) and the boundary's own w, on zgrid."""
    x = bg['x']; a = np.exp(x)
    if kind in HOL:
        rho_app = np.exp(bg['v']) + (bg['u'] - bg['u'][0]) / a ** 3
        w_own = -1 - (np.gradient(bg['v'], x) + 3 * p.get('xi', 0.0)) / 3
    else:
        w0, wa = p.get('w0', -1.0), p.get('wa', 0.0)
        rho_app = np.exp(-3 * (1 + w0 + wa) * x - 3 * wa * (1 - a))
    m = x > -4
    w_app = -1 - np.gradient(np.log(rho_app[m]), x[m]) / 3
    if kind not in HOL:
        w_own = w_app
    else:
        w_own = w_own[m]
    xz = -np.log1p(np.array(zgrid))
    return np.interp(xz, x[m], w_app), np.interp(xz, x[m], w_own)


def future(p, kind, xmax=60.0, hh=0.01):
    """Integrate forward from today and classify the fate.
    L -> 0 at finite a: the boundary closes in a finite time.  If rho_b -> inf there, it is a
    Big-Freeze-type (Type III) singularity; if rho_b -> 0 with diverging pressure (2 < Delta < 3),
    a sudden (Type II) singularity.  Either way H-dot or a-ddot diverges, so the curvature does too
    (except Delta >= 3 with rho_b -> 0, where only higher derivatives diverge)."""
    if kind not in HOL:
        return None
    import warnings
    warnings.filterwarnings('ignore')
    rhs, info, (u, v) = make_rhs(p, kind)
    D = p.get('Delta', 0.0)
    x, t = 0.0, 0.0
    hub_Gyr = 977.792 / (100 * math.sqrt(info['h2']))
    umin, last = u, None
    while x < xmax:
        k1 = rhs(x, u, v)
        if not all(map(math.isfinite, k1)):
            break
        h = min(hh, 0.02 / max(abs(k1[1]), 1e-9))
        if h < 1e-9:
            break
        k2 = rhs(x + h / 2, u + h / 2 * k1[0], v + h / 2 * k1[1])
        k3 = rhs(x + h / 2, u + h / 2 * k2[0], v + h / 2 * k2[1])
        k4 = rhs(x + h, u + h * k3[0], v + h * k3[1])
        last = (x, k1[1], k1[4], h)
        t += h / 6 * (1 / k1[4] + 2 / k2[4] + 2 / k3[4] + 1 / k4[4])
        u += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        umin = min(umin, u)
        x += h
    out = dict(dm_goes_negative=bool(umin < 0))
    xl, dv, El, _ = last
    if x < xmax - 1e-6:
        if dv > 0:
            kind_s = 'boundary closes, rho -> inf (Type III, curvature -> inf)'
        elif D < 3:
            kind_s = 'boundary closes, rho -> 0, p -> inf (Type II sudden, curvature -> inf)'
        else:
            kind_s = 'boundary closes, rho -> 0 (weak singularity, curvature finite)'
        out.update(fate=kind_s, a_end=round(math.exp(x), 2), t_Gyr=round(t * hub_Gyr, 1))
    else:
        k_end = rhs(x, u, v); slope = (math.log(k_end[4]) - math.log(El)) / (x - xl)
        if slope > 1e-4:
            out.update(fate='Big Rip (Type I, curvature -> inf)', w_inf=round(-1 - 2 * slope / 3, 3),
                       t_Gyr=round((t + 1 / (k_end[4] * slope)) * hub_Gyr, 1))
        else:
            out.update(fate='no singularity', w_inf=round(-1 - 2 * slope / 3, 3))
    return out


START = {'wb': 0.02236, 'wc': 0.1200, 'h': 0.68, 'w0': -0.8, 'wa': -0.5, 'beta': 0.8, 'xi': 0.0, 'Delta': 0.3}

if __name__ == '__main__':
    stage = sys.argv[1] if len(sys.argv) > 1 else 'validate'
    cmb_cov = np.linalg.inv(CMB_ICOV)
    print('CMB prior sigmas from inverse cov:', np.sqrt(np.diag(cmb_cov)))
    zgrid = [0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5]
    results = {}
    kinds = ['lcdm', 'cpl'] if stage == 'validate' else ['lcdm', 'cpl', 'hde', 'ihde', 'bhde', 'ibhde']
    for kind in kinds:
        st = dict(START)
        if kind == 'ihde':
            st['beta'] = results['hde']['p']['beta']
        p, c2 = fit(kind, st)
        t, extra = theory(p, kind)
        results[kind] = dict(p=p, chi2=c2, extra=extra)
        print(f'\n[{kind}] chi2 = {c2:.2f}  params: ' + ', '.join(f'{k}={v:.4f}' for k, v in p.items()))
        print('    ', ', '.join(f'{k}={v:.4f}' for k, v in extra.items()), f' Om0={(p["wc"]+p["wb"]+OMNU)/p["h"]**2:.4f}')
    base = results['lcdm']['chi2']
    for kind in kinds:
        r = results[kind]; k = len(PARAMS[kind]) - 3
        r['dchi2'] = r['chi2'] - base; r['dAIC'] = r['dchi2'] + 2 * k
        print(f'{kind:6s} dchi2 = {r["dchi2"]:+.2f}  dAIC = {r["dAIC"]:+.2f}')
    if stage == 'validate':
        sys.exit()

    # projection of each model onto the (w0, wa) plane: fit CPL to the model's own predictions
    print('\nCPL projection (where DESI+CMB would place each best-fit model):')
    for kind in ['hde', 'ihde', 'bhde', 'ibhde']:
        r = results[kind]
        mock, _ = theory(r['p'], kind)
        st = dict(START); st.update({k: r['p'][k] for k in ('wb', 'wc', 'h')})
        st['wc'] = r['extra']['wc_early']
        pc, c2c = fit('cpl', st, data=mock)
        r['proj'] = (pc['w0'], pc['wa'], c2c)
        bg = background(r['p'], kind)
        wa_, wo_ = boundary_w(r['p'], kind, bg, zgrid)
        r['w_app'] = [round(float(w), 3) for w in wa_]; r['w_own'] = [round(float(w), 3) for w in wo_]
        r['future'] = future(r['p'], kind)
        print(f'  {kind:6s} -> w0={pc["w0"]:+.3f}, wa={pc["wa"]:+.3f} (residual chi2 {c2c:.3f}); future: {r["future"]}')
        print('     w_app(z):', r['w_app']); print('     w_own(z):', r['w_own'])
    json.dump({k: {kk: vv for kk, vv in v.items()} for k, v in results.items()},
              open(sys.argv[2] if len(sys.argv) > 2 else 'cbs_ext_results.json', 'w'), indent=1, default=float)
