"""Draw the spacetime-diagram figure and the w(z) figure as SVG pages (rendered to PNG with headless Chrome).
Usage: python -I make_figs.py extras.json   (writes fig_spacetime.html and fig_wz.html)"""
import sys, json, math
import numpy as np

E = json.load(open(sys.argv[1]))
F = E['figs']
h = F['hist_2sqrt2']
GLY = h['hub_Gpc'] * 3.26156                      # c/H0 in billions of light-years
eta = np.array(h['eta']) * GLY; a = np.array(h['a'])
t = np.array(h['t_Gyr']); L = np.array(h['L_Gpc']) * 3.26156
eta0, etas = h['eta0'] * GLY, h['eta_s'] * GLY
t0, ts = h['t0_Gyr'], h['ts_Gyr']
zturn = E['pred_2sqrt2']['best']['z_turn']
eta_turn = float(np.interp(1 / (1 + zturn), a, eta))

BLUE, ORANGE = '#257de0', '#f47230'
INK, INK2, GRID, SHADE = '#191919', '#666666', '#e6e6e6', '#f1f1f1'
FONT = "'Segoe UI', system-ui, sans-serif"


def page(svg, w, hgt):
    return (f'<!DOCTYPE html><html><head><meta charset="utf-8"><style>html,body{{margin:0;background:#fff}}'
            f'svg{{display:block;font-family:{FONT}}}</style></head><body>'
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{hgt}" viewBox="0 0 {w} {hgt}">{svg}</svg></body></html>')


def txt(x, y, s, size=11, fill=INK2, anchor='start', weight='normal', extra=''):
    return f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{weight}" {extra}>{s}</text>'


def poly(xs, ys, color, width=2, dash='', fill='none'):
    pts = ' '.join(f'{x:.1f},{y:.1f}' for x, y in zip(xs, ys))
    d = f' stroke-dasharray="{dash}"' if dash else ''
    return f'<polyline points="{pts}" fill="{fill}" stroke="{color}" stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round"{d}/>'


def axes(x0, y0, w, hh, xr, yr, xt, yt, xl, yl):
    """returns svg, fx, fy for a panel with ticks"""
    fx = lambda v: x0 + (v - xr[0]) / (xr[1] - xr[0]) * w
    fy = lambda v: y0 + hh - (v - yr[0]) / (yr[1] - yr[0]) * hh
    s = ''
    for v in yt:
        s += f'<line x1="{x0}" x2="{x0 + w}" y1="{fy(v):.1f}" y2="{fy(v):.1f}" stroke="{GRID}" stroke-width="1"/>'
        s += txt(x0 - 6, fy(v) + 4, f'{v:g}'.replace('-', '−'), 10.5, INK2, 'end')
    for v in xt:
        s += txt(fx(v), y0 + hh + 15, f'{v:g}'.replace('-', '−'), 10.5, INK2, 'middle')
    s += f'<line x1="{x0}" x2="{x0 + w}" y1="{y0 + hh}" y2="{y0 + hh}" stroke="#bdbdbd" stroke-width="1"/>'
    s += txt(x0 + w / 2, y0 + hh + 32, xl, 11, INK2, 'middle')
    s += txt(x0 - 34, y0 + hh / 2, yl, 11, INK2, 'middle', extra=f'transform="rotate(-90 {x0 - 34} {y0 + hh / 2})"')
    return s, fx, fy


# ---------------- Figure: spacetime diagram + proper size of the boundary ----------------
W, H = 680, 400
s = txt(16, 24, 'The event horizon is the past light cone of the final singularity', 15, INK, weight='600')
s += txt(16, 43, 'Boundary model with Δ = 2√2 fitted to DESI DR2 BAO, Planck distance priors and DES-Dovekie', 11.5, INK2)
# panel a
xa0, ya0, wa_, ha_ = 66, 78, 260, 250
XM = 60
sa, fx, fy = axes(xa0, ya0, wa_, ha_, (-XM, XM), (0, 60), [-50, -25, 0, 25, 50], [0, 20, 40, 60],
                  'Comoving distance (billion light-years)', 'Conformal time (billion years)')
s += txt(xa0 - 50, 66, '(a) Spacetime: light moves at 45°', 11.5, INK, weight='600')
# shaded region outside the singularity's light cone (never reaches the observer)
for sg in (-1, 1):
    pts = [(fx(sg * etas), fy(0)), (fx(0), fy(etas)), (fx(sg * XM), fy(etas)), (fx(sg * XM), fy(0))]
    s += '<polygon points="' + ' '.join(f'{x:.1f},{y:.1f}' for x, y in pts) + f'" fill="{SHADE}"/>'
s += sa
# past light cone today
s += poly([fx(-eta0), fx(0), fx(eta0)], [fy(0), fy(eta0), fy(0)], '#9c9c9c', 1.5, '4 3')
# the singularity's light cone = event horizon at every time
s += poly([fx(-etas), fx(0), fx(etas)], [fy(0), fy(etas), fy(0)], BLUE, 2.2)
# final singularity and observer
s += f'<line x1="{fx(-XM)}" x2="{fx(XM)}" y1="{fy(etas):.1f}" y2="{fy(etas):.1f}" stroke="{INK}" stroke-width="2.5"/>'
s += f'<line x1="{fx(0)}" x2="{fx(0)}" y1="{fy(0):.1f}" y2="{fy(etas):.1f}" stroke="{INK}" stroke-width="1.5"/>'
s += f'<line x1="{fx(-XM)}" x2="{fx(XM)}" y1="{fy(eta0):.1f}" y2="{fy(eta0):.1f}" stroke="{INK2}" stroke-width="1" stroke-dasharray="2 3"/>'
eh0 = etas - eta0
for sg in (-1, 1):
    s += f'<circle cx="{fx(sg * eh0):.1f}" cy="{fy(eta0):.1f}" r="4" fill="{BLUE}" stroke="#fff" stroke-width="2"/>'
ehT = etas - eta_turn
s += f'<circle cx="{fx(ehT):.1f}" cy="{fy(eta_turn):.1f}" r="4" fill="#fff" stroke="{BLUE}" stroke-width="2"/>'
s += txt(fx(-XM) + 4, fy(etas) - 6, 'Final singularity', 10.5, INK, weight='600')
s += txt(fx(XM) - 4, fy(eta0) - 5, 'Today', 10.5, INK2, 'end')
s += txt(fx(-XM) + 4, fy(eta0) + 13, 'Past light cone', 10, INK2)
s += txt(fx(-XM) + 4, fy(eta0) + 25, 'of today (dashed)', 10, INK2)
s += txt(fx(ehT) + 8, fy(eta_turn) - 14, 'Turnaround', 10, INK2)
s += txt(fx(ehT) + 8, fy(eta_turn) - 2, f'z ≈ {zturn:.2f}', 10, INK2)
s += txt(fx(XM) - 4, fy(26), 'Never seen', 10, INK2, 'end')
s += txt(fx(0) + 5, fy(4), 'Observer', 10, INK)
# panel b
xb0, yb0, wb_, hb_ = 400, 78, 260, 250
sb, gx, gy = axes(xb0, yb0, wb_, hb_, (0, 30), (0, 12), [0, 10, 20, 30], [0, 4, 8, 12],
                  'Cosmic time (billion years)', 'Proper radius (billion light-years)')
s += txt(xb0 - 50, 66, '(b) Size of the event horizon', 11.5, INK, weight='600')
s += sb
m = t <= ts
s += poly([gx(v) for v in t[m]] + [gx(ts)], [gy(v) for v in L[m]] + [gy(0)], BLUE, 2.2)
L0 = float(np.interp(t0, t, L)); it = int(np.argmax(L)); tT, LT = float(t[it]), float(L[it])
s += f'<line x1="{gx(t0):.1f}" x2="{gx(t0):.1f}" y1="{gy(0):.1f}" y2="{gy(12):.1f}" stroke="{INK2}" stroke-width="1" stroke-dasharray="2 3"/>'
s += f'<circle cx="{gx(tT):.1f}" cy="{gy(LT):.1f}" r="4" fill="#fff" stroke="{BLUE}" stroke-width="2"/>'
s += f'<circle cx="{gx(t0):.1f}" cy="{gy(L0):.1f}" r="4" fill="{BLUE}" stroke="#fff" stroke-width="2"/>'
s += f'<circle cx="{gx(ts):.1f}" cy="{gy(0):.1f}" r="4.5" fill="{INK}" stroke="#fff" stroke-width="2"/>'
s += txt(gx(tT) - 6, gy(LT) - 9, 'Turnaround', 10, INK2, 'end')
s += txt(gx(t0) + 5, gy(11.2), 'Today', 10, INK2)
s += txt(gx(ts) - 2, gy(0) - 10, f'Singularity, {ts:.1f} Gyr', 10, INK, 'end', '600')
s += txt(gx(t0) - 8, gy(L0) + 18, f'{L0:.1f} billion ly', 10, INK2, 'end')
open('fig_spacetime.html', 'w', encoding='utf-8').write(page(s, W, H))
print('spacetime: L0 %.2f Gly, max %.2f Gly at %.2f Gyr, t0 %.2f, ts %.2f, eta_turn %.1f' % (L0, LT, tT, t0, ts, eta_turn))

# ---------------- Figure: w(z) against the w0wa fit ----------------
W, H = 680, 370
z = np.array(F['z']); w2 = np.array(F['w_2sqrt2']); wf = np.array(F['w_free'])
lo, hi, wb = np.array(F['w0wa_lo']), np.array(F['w0wa_hi']), np.array(F['w0wa_best'])
s = txt(16, 24, 'Boundary equation of state against the w₀wₐ fit to the same data', 15, INK, weight='600')
s += txt(16, 43, 'DESI DR2 BAO, Planck distance priors and DES-Dovekie; shaded: 68% range of the w₀wₐ fit', 11.5, INK2)
# legend row
lx = 16; ly = 66
for lab, col, dash in ((f'Boundary, Δ = 2√2', BLUE, ''), ('Boundary, Δ free (3.7)', ORANGE, ''), ('w₀wₐ best fit', '#7a7a7a', '5 4')):
    s += f'<line x1="{lx}" x2="{lx + 22}" y1="{ly - 4}" y2="{ly - 4}" stroke="{col}" stroke-width="2.5"' + (f' stroke-dasharray="{dash}"' if dash else '') + '/>'
    s += txt(lx + 28, ly, lab, 11.5, INK2); lx += 28 + 9 + 7 * len(lab)
sw, fx, fy = axes(70, 90, 590, 230, (0, 2.5), (-1.6, -0.6), [0, 0.5, 1, 1.5, 2, 2.5], [-1.6, -1.4, -1.2, -1.0, -0.8, -0.6],
                  'Redshift z', 'Equation of state w')
s += sw
band = ' '.join(f'{fx(x):.1f},{fy(y):.1f}' for x, y in zip(z, hi)) + ' ' + ' '.join(f'{fx(x):.1f},{fy(y):.1f}' for x, y in zip(z[::-1], lo[::-1]))
s += f'<polygon points="{band}" fill="#e9e9e9"/>'
s += f'<line x1="{fx(0)}" x2="{fx(2.5)}" y1="{fy(-1):.1f}" y2="{fy(-1):.1f}" stroke="#9c9c9c" stroke-width="1" stroke-dasharray="4 3"/>'
s += txt(fx(2.5) - 4, fy(-1) - 6, 'w = −1 (Λ)', 10.5, INK2, 'end')
s += poly([fx(v) for v in z], [fy(v) for v in wb], '#7a7a7a', 1.8, '5 4')
s += poly([fx(v) for v in z], [fy(v) for v in wf], ORANGE, 2.2)
s += poly([fx(v) for v in z], [fy(v) for v in w2], BLUE, 2.2)
open('fig_wz.html', 'w', encoding='utf-8').write(page(s, W, H))
print('w(z): 2sqrt2 w(0)=%.3f w(2.5)=%.3f; free w(0)=%.3f; band at 0: %.3f..%.3f' % (w2[0], w2[-1], wf[0], lo[0], hi[0]))
