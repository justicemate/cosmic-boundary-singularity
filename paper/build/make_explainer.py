"""One-page explainer of the CBS hypothesis (16:9), drawn from the fitted Delta = 2*sqrt(2) model.
Usage: python -I make_explainer.py extras.json   (writes explainer.html; render with headless Chrome at 1600x900)"""
import sys, json
import numpy as np

E = json.load(open(sys.argv[1]))
F = E['figs']; h = F['hist_2sqrt2']
GLY = h['hub_Gpc'] * 3.26156
t = np.array(h['t_Gyr']); L = np.array(h['L_Gpc']) * 3.26156; a = np.array(h['a']); eta = np.array(h['eta']) * GLY
t0, ts, etas = h['t0_Gyr'], h['ts_Gyr'], h['eta_s'] * GLY
it = int(np.argmax(L)); tT, LT = float(t[it]), float(L[it]); L0 = float(np.interp(t0, t, L))
zturn = E['pred_2sqrt2']['best']['z_turn']

BG, INK, BODY, DIM = '#0a1428', '#f2f5fb', '#b9c4d8', '#7d8aa5'
BLUE, ORANGE, GOLD, VIOLET, GAL = '#49b6ff', '#ff9a4d', '#f5c451', '#dccbff', '#8592ad'
FONT = "'Segoe UI', system-ui, sans-serif"

# ---------- main diagram: proper distance (x) against cosmic time (y), equal scales so light moves at 45 degrees ----------
S = 22.67                    # px per billion years and per billion light-years
CX, Y0 = 470, 832            # our world line; Big Bang
X = lambda d: CX + d * S
Y = lambda tt: Y0 - tt * S
ys = Y(ts)


def path(xs, ys_):
    return 'M' + ' L'.join(f'{x:.1f},{y:.1f}' for x, y in zip(xs, ys_))


def text(x, y, s, size=14, fill=BODY, anchor='start', weight=400, extra=''):
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" '
            f'font-weight="{weight}" paint-order="stroke" stroke="{BG}" stroke-width="4" stroke-linejoin="round" {extra}>{s}</text>')


def lines(x, y, rows, size=14, fill=BODY, anchor='start', weight=400, lh=1.32):
    return ''.join(text(x, y + i * size * lh, r, size, fill, anchor, weight) for i, r in enumerate(rows))


m = t <= ts
tt, LL = t[m], L[m]
g = ''
g += ('<defs>'
      '<filter id="glow" x="-20%" y="-20%" width="140%" height="140%"><feGaussianBlur stdDeviation="3.5" result="b"/>'
      '<feMerge><feMergeNode in="b"/><feMergeNode in="SourceGraphic"/></feMerge></filter>'
      '<filter id="bigglow" x="-50%" y="-50%" width="200%" height="200%"><feGaussianBlur stdDeviation="9"/></filter>'
      f'<linearGradient id="lens" x1="0" y1="{Y0}" x2="0" y2="{ys:.1f}" gradientUnits="userSpaceOnUse">'
      f'<stop offset="0" stop-color="{BLUE}" stop-opacity="0.15"/>'
      f'<stop offset="{tT / ts:.3f}" stop-color="{BLUE}" stop-opacity="0.12"/>'
      f'<stop offset="{tT / ts + 0.06:.3f}" stop-color="{ORANGE}" stop-opacity="0.07"/>'
      f'<stop offset="1" stop-color="{ORANGE}" stop-opacity="0.13"/></linearGradient>'
      f'<linearGradient id="sing" x1="0" y1="{ys - 34:.1f}" x2="0" y2="{ys:.1f}" gradientUnits="userSpaceOnUse">'
      f'<stop offset="0" stop-color="{VIOLET}" stop-opacity="0"/><stop offset="1" stop-color="{VIOLET}" stop-opacity="0.35"/></linearGradient>'
      f'<marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
      f'<path d="M0,0 L10,5 L0,10 z" fill="{DIM}"/></marker>'
      '</defs>')

# lens: inside the boundary
xs = [X(-v) for v in LL] + [X(v) for v in LL[::-1]]
yy = [Y(v) for v in tt] + [Y(v) for v in tt[::-1]]
g += f'<path d="{path(xs, yy)} Z" fill="url(#lens)"/>'

# galaxies carried by the expansion: proper distance a(t) * chi; solid while inside the boundary, dotted after
for sgn, chi in ((1, 3.6), (1, 6.8), (1, 11.5), (-1, 5.2), (-1, 8.6)):
    d = a[m] * chi
    inside = (etas - eta[m]) > chi
    ok = d <= 15.2
    k = int(np.argmin(inside)) if not inside.all() else len(d)
    xin = [X(sgn * v) for v in d[:k + 1][ok[:k + 1]]]; yin = [Y(v) for v in tt[:k + 1][ok[:k + 1]]]
    xout = [X(sgn * v) for v in d[k:][ok[k:]]]; yout = [Y(v) for v in tt[k:][ok[k:]]]
    g += f'<path d="{path(xin, yin)}" fill="none" stroke="{GAL}" stroke-width="1.4" opacity="0.85"/>'
    if len(xout) > 1:
        g += f'<path d="{path(xout, yout)}" fill="none" stroke="{GAL}" stroke-width="1.4" stroke-dasharray="2 4" opacity="0.6"/>'
        g += f'<circle cx="{xout[0]:.1f}" cy="{yout[0]:.1f}" r="3.6" fill="{BG}" stroke="{GAL}" stroke-width="1.5"/>'

# 45-degree light-cone guides at the tip


# the boundary: blue while it grows, orange once it closes
for sgn in (-1, 1):
    for sel, col in ((tt <= tT, BLUE), (tt >= tT, ORANGE)):
        g += (f'<path d="{path([X(sgn * v) for v in LL[sel]], [Y(v) for v in tt[sel]])}" fill="none" stroke="{col}" '
              f'stroke-width="3.2" stroke-linecap="round" filter="url(#glow)"/>')
    # chevrons showing the light travelling up the boundary towards the end
    for tc in (4.0, 17.5, 24.5):
        i = int(np.searchsorted(tt, tc)); j = min(i + 12, len(tt) - 1)
        x1, y1, x2, y2 = X(sgn * LL[i]), Y(tt[i]), X(sgn * LL[j]), Y(tt[j])
        ang = np.degrees(np.arctan2(y2 - y1, x2 - x1))
        col = BLUE if tc < tT else ORANGE
        g += (f'<path d="M-6,-5 L2,0 L-6,5" fill="none" stroke="{col}" stroke-width="2.4" stroke-linecap="round" '
              f'stroke-linejoin="round" transform="translate({x1:.1f},{y1:.1f}) rotate({ang:.1f})"/>')

# today
yt = Y(t0)
g += f'<line x1="{X(-15):.1f}" x2="{X(15):.1f}" y1="{yt:.1f}" y2="{yt:.1f}" stroke="{DIM}" stroke-width="1" stroke-dasharray="5 5"/>'
# our world line
g += f'<line x1="{CX}" x2="{CX}" y1="{Y0}" y2="{ys:.1f}" stroke="{GOLD}" stroke-width="2.4"/>'
g += f'<circle cx="{CX}" cy="{yt:.1f}" r="6" fill="{GOLD}" stroke="{BG}" stroke-width="2"/>'
g += text(CX + 11, yt - 9, 'Us, today', 14.5, GOLD, weight=600)
for sgn in (-1, 1):
    g += f'<circle cx="{X(sgn * L0):.1f}" cy="{yt:.1f}" r="5.5" fill="{ORANGE}" stroke="{BG}" stroke-width="2"/>'
    g += f'<circle cx="{X(sgn * LT):.1f}" cy="{Y(tT):.1f}" r="5.5" fill="{BG}" stroke="{INK}" stroke-width="2"/>'
# 10-billion-light-year bracket today
g += (f'<path d="M{CX},{yt + 14:.1f} L{X(L0):.1f},{yt + 14:.1f}" stroke="{ORANGE}" stroke-width="1.3" '
      f'marker-start="url(#arr)" marker-end="url(#arr)" opacity="0.9"/>')
g += text((CX + X(L0)) / 2, yt + 31, '10 billion light-years', 13, ORANGE, 'middle', 600)

# final singularity
g += f'<rect x="{X(-14.6):.1f}" y="{ys - 34:.1f}" width="{29.8 * S:.1f}" height="34" fill="url(#sing)"/>'
g += (f'<line x1="{X(-14.6):.1f}" x2="{X(15.2):.1f}" y1="{ys:.1f}" y2="{ys:.1f}" stroke="{VIOLET}" stroke-width="3" '
      f'filter="url(#glow)"/>')
g += f'<circle cx="{CX}" cy="{ys:.1f}" r="9" fill="#ffffff" filter="url(#bigglow)"/><circle cx="{CX}" cy="{ys:.1f}" r="4" fill="#fff"/>'
g += text(CX, ys - 12, 'FINAL SINGULARITY: SPACETIME ENDS', 15, INK, 'middle', 700, 'letter-spacing="1.5"')
# Big Bang
g += f'<circle cx="{CX}" cy="{Y0}" r="10" fill="#fff4d6" filter="url(#bigglow)"/><circle cx="{CX}" cy="{Y0}" r="4" fill="#fff"/>'
g += text(CX, Y0 + 26, 'BIG BANG', 15, INK, 'middle', 700, 'letter-spacing="1.5"')

# time axis
g += (f'<line x1="34" x2="34" y1="{Y0:.1f}" y2="{ys + 6:.1f}" stroke="{DIM}" stroke-width="1.3" marker-end="url(#arr)"/>')
for tv, lab in ((0, '0'), (tT, f'{tT:.1f} turnaround'), (t0, f'{t0:.1f} today'), (ts, f'{ts:.1f} the end')):
    g += f'<line x1="29" x2="39" y1="{Y(tv):.1f}" y2="{Y(tv):.1f}" stroke="{DIM}" stroke-width="1.3"/>'
    g += text(46, Y(tv) + 5, lab, 13, DIM)
g += text(20, (Y0 + ys) / 2, 'Time since the Big Bang (billion years)', 13, DIM, 'middle',
          extra=f'transform="rotate(-90 20 {(Y0 + ys) / 2:.1f})"')

# callouts
g += lines(X(6.6), Y(26.2), ['<tspan fill="#ffb27a" font-weight="700">The boundary</tspan> is the light cone',
                             'of the singularity: the path of the',
                             'last light that will ever reach us.'], 14.5)
g += f'<path d="M{X(6.4):.1f},{Y(25.3):.1f} L{X(3.9) + 6:.1f},{Y(24.4):.1f}" stroke="{DIM}" stroke-width="1.2" marker-end="url(#arr)"/>'
g += lines(X(10.9), Y(t0) - 36, ['Today the boundary', 'is closing in.'], 14.5, BODY)
g += lines(X(LT) + 14, Y(tT) - 22, ['<tspan fill="#ffffff" font-weight="700">Turnaround,</tspan> about',
                                  '5 billion years ago: the', 'boundary stops growing,', 'and dark energy crosses',
                                  'w = −1.'], 14)
g += lines(X(-16.2), Y(5.6), ['<tspan fill="#c8d0e0" font-weight="700">Galaxies</tspan> (grey)',
                             'are carried outward.', 'Once they cross the', 'boundary (o), nothing',
                             'they send can ever', 'reach us.'], 13.5)
g += lines(X(-15.4), Y(22.6), ['<tspan fill="#c8d0e0" font-weight="700">Beyond the boundary:</tspan>',
                               'cut off from us for good'], 13.5)
g += lines(CX - 60, Y(18.5), ['<tspan font-weight="700" fill="#e6ecf7">Inside:</tspan>', 'can still send', 'us light'], 13.5, BODY, 'end')

diagram = f'<svg xmlns="http://www.w3.org/2000/svg" width="930" height="900" viewBox="0 0 930 900">{g}</svg>'

# ---------- mini chart: w(z) of the boundary against the DESI + CMB + supernova w0wa range ----------
z = np.array(F['z']); w2 = np.array(F['w_2sqrt2']); lo = np.array(F['w0wa_lo']); hi = np.array(F['w0wa_hi'])
CW, CH, cx0, cy0, cw, ch = 600, 196, 44, 22, 540, 130
zx = lambda v: cx0 + v / 2.5 * cw
wy = lambda v: cy0 + (-0.7 - v) / (-0.7 + 1.3) * ch
c = f'<defs><clipPath id="cp"><rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}"/></clipPath></defs>'
band = ' '.join(f'{zx(p):.1f},{wy(q):.1f}' for p, q in zip(z, hi)) + ' ' + ' '.join(f'{zx(p):.1f},{wy(q):.1f}' for p, q in zip(z[::-1], lo[::-1]))
c += f'<polygon points="{band}" fill="#7d8aa5" opacity="0.28" clip-path="url(#cp)"/>'
c += f'<line x1="{cx0}" x2="{cx0 + cw}" y1="{wy(-1):.1f}" y2="{wy(-1):.1f}" stroke="#c8d0e0" stroke-width="1" stroke-dasharray="5 4"/>'
for v in (-1.2, -1.0, -0.8):
    c += text(cx0 - 7, wy(v) + 4, f'{v:g}'.replace('-', '−'), 12, DIM, 'end')
for v in (0, 0.5, 1, 1.5, 2, 2.5):
    c += text(zx(v), cy0 + ch + 17, f'{v:g}', 12, DIM, 'middle')
c += f'<line x1="{cx0}" x2="{cx0 + cw}" y1="{cy0 + ch}" y2="{cy0 + ch}" stroke="#3a4866"/>'
c += text(cx0 + cw / 2, cy0 + ch + 35, 'Redshift: looking further back in time →', 12.5, DIM, 'middle')
c += text(cx0 - 30, 12, 'Equation of state of dark energy, w', 12.5, DIM)
sel = z <= zturn
c += f'<polyline points="{" ".join(f"{zx(p):.1f},{wy(q):.1f}" for p, q in zip(z[sel], w2[sel]))}" fill="none" stroke="{ORANGE}" stroke-width="3"/>'
sel = z >= zturn
c += f'<polyline points="{" ".join(f"{zx(p):.1f},{wy(q):.1f}" for p, q in zip(z[sel], w2[sel]))}" fill="none" stroke="{BLUE}" stroke-width="3"/>'
c += f'<circle cx="{zx(zturn):.1f}" cy="{wy(-1):.1f}" r="5" fill="{BG}" stroke="{INK}" stroke-width="2"/>'
c += text(zx(zturn) + 9, wy(-1) - 9, 'turnaround', 12.5, INK)
c += text(cx0 + cw - 4, wy(-1) - 8, 'w = −1: cosmological constant', 12, '#c8d0e0', 'end')
c += text(zx(1.3), wy(-1.22), 'boundary growing: w &lt; −1', 12.5, BLUE, 'middle')
c += text(zx(0.03), wy(-0.8), 'closing: w &gt; −1', 12.5, ORANGE)
chart = f'<svg xmlns="http://www.w3.org/2000/svg" width="{CW}" height="{CH}" viewBox="0 0 {CW} {CH}">{c}</svg>'

page = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><style>
html,body{{margin:0;width:1600px;height:900px;overflow:hidden;background:radial-gradient(ellipse at 30% 45%,#13234a 0%,{BG} 62%);
  font-family:{FONT};color:{BODY}}}
#dia{{position:absolute;left:0;top:0}}
h1{{position:absolute;left:44px;top:20px;margin:0;font-size:33px;color:{INK};font-weight:700;letter-spacing:.2px}}
.sub{{position:absolute;left:46px;top:66px;font-size:17px;color:#9fb0cf}}
#col{{position:absolute;left:936px;top:26px;width:622px}}
.card{{display:flex;gap:14px;margin-bottom:17px}}
.n{{flex:0 0 30px;height:30px;border-radius:50%;background:#1d3160;color:{INK};font-weight:700;font-size:16px;
  display:flex;align-items:center;justify-content:center;margin-top:1px;border:1.5px solid #3c5795}}
.card h2{{margin:0 0 3px;font-size:18.5px;color:{INK};font-weight:650}}
.card p{{margin:0;font-size:15.5px;line-height:1.4}}
.b{{color:{BLUE};font-weight:600}} .o{{color:#ffb27a;font-weight:600}} .w{{color:{INK};font-weight:600}}
sup{{font-size:.72em}}
.chart{{margin:6px 0 0 -10px}}
.foot{{position:absolute;left:46px;right:40px;bottom:12px;font-size:12.5px;color:#7887a6}}
</style></head><body>
<div id="dia">{diagram}</div>
<h1>The Cosmic Boundary Singularity Hypothesis</h1>
<div class="sub">Dark energy as the energy of the light cone of a future singularity</div>
<div id="col">
 <div class="card" style="margin-top:112px"><div class="n">1</div><div><h2>Spacetime ends</h2>
  <p>The universe ends in a singularity at a finite time in the future.</p></div></div>
 <div class="card"><div class="n">2</div><div><h2>Its light cone is our boundary</h2>
  <p>Trace back the light that reaches us at the final instant. It surrounds us as a closed surface, the future event horizon:
  the edge of everything that can still affect us.</p></div></div>
 <div class="card"><div class="n">3</div><div><h2>The boundary&#8217;s energy is the dark energy</h2>
  <p>Its energy density scales as L<sup>Δ−2</sup>, where L is the boundary&#8217;s size. With Δ above 2 it
  <span class="b">rises while the boundary grows</span> and <span class="o">falls once it starts to close</span>.</p></div></div>
 <div class="card"><div class="n">4</div><div><h2>That matches what DESI sees</h2>
  <p>Dark energy crosses w = −1 exactly when the boundary turns around, the pattern DESI reports. Fitted to DESI, Planck
  and supernova data, it is preferred over a cosmological constant at about 2.8σ: <span class="w">a hint, not yet a discovery.</span></p>
  <div class="chart">{chart}</div></div></div>
 <div class="card"><div class="n">5</div><div><h2>The test</h2>
  <p>For Δ = 2√2 ≈ 2.83 the ending has infinite curvature, about 15 billion years from now. For Δ of 3 or more the curvature
  stays finite. More precise distance measurements from DESI and Euclid will narrow down Δ.</p></div></div>
</div>
<div class="foot">Eli Afram (2026). Curves: boundary model with Δ = 2√2 fitted to DESI DR2 BAO, Planck 2018 distance priors and DES-Dovekie supernovae;
grey band in step 4: 68% range of the w₀wₐ fit to the same data. Code and paper: github.com/justicemate/cosmic-boundary-singularity</div>
</body></html>"""
open('explainer.html', 'w', encoding='utf-8').write(page)
print(f'tT {tT:.2f} Gyr LT {LT:.2f} Gly, L0 {L0:.2f} Gly, t0 {t0:.2f}, ts {ts:.2f}, zturn {zturn:.3f}')
