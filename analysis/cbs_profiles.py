"""Profile-likelihood scans for the two CBS extensions (uses cbs_extensions.py)."""
import json, sys, math
import cbs_extensions as M

zgrid = [0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5]
out = {}

lc, c2_lcdm = M.fit('lcdm', M.START)
print(f'LCDM chi2 = {c2_lcdm:.2f}')


def summarise(kind, p, c2, label):
    bg = M.background(p, kind)
    t, extra = M.theory(p, kind, bg)
    w_app, w_own = M.boundary_w(p, kind, bg, zgrid)
    st = dict(M.START); st.update(wb=p['wb'], wc=extra['wc_early'], h=p['h'])
    pc, _ = M.fit('cpl', st, data=t)
    fut = M.future(p, kind)
    Om0 = (p['wb'] + p['wc'] + M.OMNU) / p['h'] ** 2
    row = dict(label=label, chi2=round(c2, 2), dchi2=round(c2 - c2_lcdm, 2),
               params={k: round(float(v), 4) for k, v in p.items()}, Om0=round(Om0, 3),
               H0=round(100 * p['h'], 1), w0_proj=round(pc['w0'], 3), wa_proj=round(pc['wa'], 3),
               w_app=[round(float(w), 3) for w in w_app], w_own=[round(float(w), 3) for w in w_own], future=fut)
    print(f"{label:28s} dchi2={row['dchi2']:+7.2f}  Om0={row['Om0']:.3f} H0={row['H0']:.1f}  "
          f"proj w0={row['w0_proj']:+.2f} wa={row['wa_proj']:+.2f}  beta={p['beta']:.3f}  fate={fut}")
    return row


# --- minimal CBS
p, c2 = M.fit('hde', M.START)
out['hde'] = summarise('hde', p, c2, 'CBS minimal')
beta0 = p['beta']

# --- interaction: profile in xi
print('\nInteraction scan (Q = 3 xi H rho_b; xi>0 boundary -> dark matter)')
out['xi_scan'] = []
for xi in [-0.3, -0.2, -0.15, -0.1, -0.05, 0.0, 0.05, 0.1, 0.2, 0.3]:
    st = dict(M.START); st['beta'] = beta0
    p, c2 = M.fit('ihde', st, fixed={'xi': xi})
    out['xi_scan'].append(summarise('ihde', p, c2, f'xi={xi:+.2f}'))
p, c2 = M.fit('ihde', dict(M.START, beta=beta0, xi=-0.1))
out['ihde_best'] = summarise('ihde', p, c2, 'interaction best fit')

# --- fractal boundary: profile in Delta, inside (0..1) and beyond the Barrow range
print('\nFractal-boundary scan (rho_b ~ L^(Delta-2); Barrow range 0<=Delta<=1)')
M.BOUNDS['Delta'] = (0.0, 4.0)
out['delta_scan'] = []
for D in [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 1.9, 2.1, 2.25, 2.5, 3.0]:
    st = dict(M.START); st['beta'] = beta0
    p, c2 = M.fit('bhde', st, fixed={'Delta': D})
    out['delta_scan'].append(summarise('bhde', p, c2, f'Delta={D:.2f}'))

# --- both together, Barrow range
M.BOUNDS['Delta'] = (0.0, 1.0)
p, c2 = M.fit('ibhde', dict(M.START, beta=0.55, Delta=0.9, xi=0.0))
out['ibhde_best'] = summarise('ibhde', p, c2, 'interaction + fractal')

json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else 'cbs_profiles.json', 'w'), indent=1, default=float)
