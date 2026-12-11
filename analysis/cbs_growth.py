"""Linear growth prediction (smooth, non-clustering dark energy) for best-fit models.
sigma8 from Eisenstein-Hu (1998) no-wiggle transfer function with a common A_s, n_s,
so only ratios to LCDM are meaningful at the ~1% level.
Usage: python -I cbs_growth.py
"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_extensions as M

AS, NS, KP = 2.1e-9, 0.965, 0.05

def growth(p, kind):
    bg = M.background(p, kind)
    x = bg['x']; E = bg['E']; a = np.exp(x)
    Om_a = (bg['Obn'] + bg['u']) / a ** 3 / E ** 2
    dlnE = np.gradient(np.log(E), x)
    xi = math.log(1 / 51.0)
    def rhs(xx, D, Dp):
        om = np.interp(xx, x, Om_a); dl = np.interp(xx, x, dlnE)
        return Dp, -(2 + dl) * Dp + 1.5 * om * D
    h = 1e-3; n = int(round(-xi / h)); xx = xi; D = Dp = math.exp(xi)
    XS, DS, FS = [xx], [D], [1.0]
    for _ in range(n):
        k1 = rhs(xx, D, Dp); k2 = rhs(xx + h/2, D + h/2*k1[0], Dp + h/2*k1[1])
        k3 = rhs(xx + h/2, D + h/2*k2[0], Dp + h/2*k2[1]); k4 = rhs(xx + h, D + h*k3[0], Dp + h*k3[1])
        D += h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); Dp += h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); xx += h
        XS.append(xx); DS.append(D); FS.append(Dp / D)
    return bg, np.array(XS), np.array(DS), np.array(FS)

def sigma8_today(p, bg, D0):
    hh = p['h']; wm = p['wb'] + p['wc'] + M.OMNU; Om = wm / hh**2; fb = p['wb'] / wm; th = M.TH
    s = 44.5 * math.log(9.83 / wm) / math.sqrt(1 + 10 * p['wb'] ** 0.75)
    aG = 1 - 0.328 * math.log(431 * wm) * fb + 0.38 * math.log(22.3 * wm) * fb ** 2
    lk = np.linspace(math.log(1e-4), math.log(50), 4000); k = np.exp(lk)          # h/Mpc
    G = Om * hh * (aG + (1 - aG) / (1 + (0.43 * k * hh * s) ** 4))
    q = k * th ** 2 / G
    L0 = np.log(2 * math.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q); T = L0 / (L0 + C0 * q * q)
    kH0 = k / (100 / M.C)                                                          # k / H0
    D2 = 4/25 * AS * (k * hh / KP) ** (NS - 1) * kH0 ** 4 * T ** 2 * D0 ** 2 / Om ** 2
    y = k * 8.0; W = 3 * (np.sin(y) - y * np.cos(y)) / y ** 3
    return math.sqrt(np.trapezoid(D2 * W * W, lk)), Om

main = json.load(open('sn_des_main.json')); prof = json.load(open('sn_des_prof.json'))
models = [('LCDM', 'lcdm', main['lcdm']['params']), ('w0wa', 'cpl', main['cpl']['params']),
          ('CBS D=2.83', 'bhde', json.load(open('c1_des.json'))['params']),
          ('CBS D free', 'bhde', prof['gen']['params'])]
ZS = [0.0, 0.3, 0.5, 0.7, 1.0, 1.5]
out = {}
for name, kind, p in models:
    p = {k: float(v) for k, v in p.items()}
    bg, XS, DS, FS = growth(p, kind)
    s8, Om = sigma8_today(p, bg, DS[-1])
    fs8 = [float(np.interp(-math.log1p(z), XS, FS) * s8 * np.interp(-math.log1p(z), XS, DS) / DS[-1]) for z in ZS]
    row = dict(sigma8=s8, Om=Om, S8=s8 * math.sqrt(Om / 0.3), fs8=fs8)
    if kind == 'bhde':
        dv = np.gradient(bg['v'], bg['x']); w = -1 - dv / 3; z = np.exp(-bg['x']) - 1
        m = (z < 3); zz, ww = z[m][::-1], w[m][::-1]
        i = np.where(np.diff(np.sign(ww + 1)) != 0)[0]
        row['z_cross'] = [float(zz[j] + (zz[j+1]-zz[j]) * (-1 - ww[j]) / (ww[j+1]-ww[j])) for j in i]
        row['w_today'] = float(w[np.argmin(abs(bg['x']))])
    out[name] = row
base = out['LCDM']
for name, r in out.items():
    print(f"{name:11s} sigma8={r['sigma8']:.4f} Om={r['Om']:.4f} S8={r['S8']:.4f} ({100*(r['S8']/base['S8']-1):+.2f}% vs LCDM)  "
          + ' '.join(f"fs8({z})={v:.4f}[{100*(v/b-1):+.1f}%]" for z, v, b in zip(ZS, r['fs8'], base['fs8']))
          + (f"  w_cross_z={r['z_cross']} w0_own={r['w_today']:.3f}" if 'z_cross' in r else ''))
json.dump(out, open('growth_des.json', 'w'), indent=1)
