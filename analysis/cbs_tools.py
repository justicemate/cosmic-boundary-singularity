"""Shared helpers for the extra CBS tests: data loading, a binned-w(z) model, Hessians, noise-free model data."""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_extensions as M
import cbs_sn as S

R2 = 2 * math.sqrt(2)
SNDIR = {'des': 'sn_data/desy5', 'pp': 'sn_data/pantheonplus'}
C1 = {'des': 'c1_des.json', 'pp': 'c1_pp.json'}
MAIN = {'des': 'sn_des_main.json', 'pp': 'sn_pp_main.json'}
PROF = {'des': 'sn_des_prof.json', 'pp': 'sn_pp_prof.json'}

# ---- binned w(z): w = w_i in z-bins, w = -1 above the last edge ----
ZE = [0.0, 0.3, 0.6, 1.0, 2.5]
XE = [-math.log1p(z) for z in ZE]
NB = len(ZE) - 1
M.PARAMS['wbin'] = ['wb', 'wc', 'h'] + [f'w{i+1}' for i in range(NB)]
for i in range(NB):
    M.BOUNDS[f'w{i+1}'] = (-3.0, 1.0); M.STEP[f'w{i+1}'] = 0.15; M.START[f'w{i+1}'] = -1.0
_orig = M.make_rhs


def make_rhs(p, kind):
    if kind != 'wbin':
        return _orig(p, kind)
    wb, wc, h = p['wb'], p['wc'], p['h']; h2 = h * h
    Or, Obn, Oc = M.WR / h2, (wb + M.OMNU) / h2, wc / h2
    Ode = 1 - Or - Obn - Oc
    if Ode <= 0:
        raise ValueError('no dark energy')
    rb = 31500 * wb * M.TH ** -4
    ws = [p[f'w{i+1}'] for i in range(NB)]
    cum = [0.0]
    for k in range(NB):
        cum.append(cum[-1] + 3 * (1 + ws[k]) * (XE[k] - XE[k + 1]))
    lnO = math.log(Ode)

    def lnrho(x):
        for j in range(NB):
            if x >= XE[j + 1]:
                return lnO + cum[j] + 3 * (1 + ws[j]) * (XE[j] - x)
        return lnO + cum[NB]

    def rhs(x, u, v):
        a = math.exp(x); ia = 1.0 / a
        E = math.sqrt(Or * ia ** 4 + (Obn + Oc) * ia ** 3 + math.exp(lnrho(x)))
        cs = 1.0 / math.sqrt(3 * (1 + rb * a))
        return 0.0, 0.0, -ia / E, -cs * ia / E, E
    return rhs, dict(Or=Or, Obn=Obn, Oc=Oc, Ode=Ode, h2=h2), (Oc, 0.0)


M.make_rhs = make_rhs


def load(sample):
    z, zh, y, icov = (S.load_des if sample == 'des' else S.load_pp)(SNDIR[sample])
    return S.SN(z, zh, y, icov)


def model_data(p, kind, sn):
    """noise-free BAO+CMB vector and SN magnitudes predicted by a model"""
    bg = M.background(p, kind)
    t, _ = M.theory(p, kind, bg)
    dm = np.interp(sn.x, bg['x'], bg['chi'])
    return t, 5 * np.log10(sn.fac * dm * M.C / (100 * p['h'])) + 25


def hessian(f, x0, steps):
    n = len(x0); H = np.zeros((n, n)); f0 = f(x0)
    for i in range(n):
        ei = np.eye(n)[i] * steps[i]
        H[i, i] = (f(x0 + ei) - 2 * f0 + f(x0 - ei)) / steps[i] ** 2
        for j in range(i + 1, n):
            ej = np.eye(n)[j] * steps[j]
            H[i, j] = H[j, i] = (f(x0 + ei + ej) - f(x0 + ei - ej) - f(x0 - ei + ej) + f(x0 - ei - ej)) / (4 * steps[i] * steps[j])
    return H


def params(fn, key=None):
    d = json.load(open(fn))
    d = d[key] if key else d
    return {k: float(v) for k, v in d['params'].items()}


# ---- Union3 (binned, UNITY1.5) and alternative CMB priors ----
SNDIR['u3'] = 'sn_data/union3'


def read_fits_image(path):
    """minimal FITS primary-image reader (no astropy): returns a 2-D float array"""
    raw = open(path, 'rb').read()
    hdr, i = {}, 0
    while True:
        card = raw[i:i + 80].decode('ascii'); i += 80
        key = card[:8].strip()
        if key == 'END':
            break
        if card[8:10] == '= ':
            hdr[key] = card[10:].split('/')[0].strip()
    start = ((i + 2879) // 2880) * 2880
    bitpix, n1, n2 = int(hdr['BITPIX']), int(hdr['NAXIS1']), int(hdr['NAXIS2'])
    dt = {-64: '>f8', -32: '>f4'}[bitpix]
    return np.frombuffer(raw[start:start + n1 * n2 * abs(bitpix) // 8], dtype=dt).reshape(n2, n1).astype(float)


def load_union3(d):
    m = read_fits_image(os.path.join(d, 'mu_mat_union3_cosmo=2_mu.fits'))
    z, mu, icov = m[0, 1:], m[1:, 0], m[1:, 1:]
    return z, z.copy(), mu, icov


def load(sample):  # override: adds Union3
    if sample == 'u3':
        return S.SN(*load_union3(SNDIR['u3']))
    z, zh, y, icov = (S.load_des if sample == 'des' else S.load_pp)(SNDIR[sample])
    return S.SN(z, zh, y, icov)


# Planck 2018 TT,TE,EE+lowE (Chen, Huang & Wang 2019) is the default in cbs_extensions.
# Planck TT,TE,EE + ACT DR6 lensing (Wolf et al. 2024, PRD 110, 083528, Table 2); n_s marginalised.
PACT_MEAN = [1.7508, 301.544, 0.02235]
PACT_SIG = [0.0041, 0.084, 0.00015]
PACT_CORR = [[1.00, 0.35, -0.64], [0.35, 1.00, -0.24], [-0.64, -0.24, 1.00]]


def set_cmb(which):
    if which == 'pact':
        s = np.array(PACT_SIG); cov = np.array(PACT_CORR) * np.outer(s, s)
        M.DATA[13:] = PACT_MEAN; M.ICOV[13:, 13:] = np.linalg.inv(cov)
