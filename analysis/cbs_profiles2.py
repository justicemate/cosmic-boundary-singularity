"""Re-evaluate fates with the robust classifier; extend the fractal scan beyond Delta=3; free fits."""
import json, sys, math, warnings
warnings.filterwarnings('ignore')
import cbs_extensions as M
zgrid = [0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5]
P = json.load(open('cbs_profiles.json'))
lc, c2_lcdm = M.fit('lcdm', M.START)
cp, c2_cpl = M.fit('cpl', M.START)
bg = M.background(cp, 'cpl'); wcpl, _ = M.boundary_w(cp, 'cpl', bg, zgrid)
P['lcdm'] = dict(chi2=round(c2_lcdm, 2), params={k: round(float(v), 4) for k, v in lc.items()})
P['cpl'] = dict(chi2=round(c2_cpl, 2), dchi2=round(c2_cpl - c2_lcdm, 2), params={k: round(float(v), 4) for k, v in cp.items()},
                w_app=[round(float(w), 3) for w in wcpl])

def summarise(kind, p, c2, label):
    bg = M.background(p, kind)
    t, extra = M.theory(p, kind, bg)
    w_app, w_own = M.boundary_w(p, kind, bg, zgrid)
    st = dict(M.START); st.update(wb=p['wb'], wc=extra['wc_early'], h=p['h'])
    pc, _ = M.fit('cpl', st, data=t)
    fut = M.future(p, kind)
    row = dict(label=label, chi2=round(c2, 2), dchi2=round(c2 - c2_lcdm, 2),
               params={k: round(float(v), 4) for k, v in p.items()},
               Om0=round((p['wb'] + p['wc'] + M.OMNU) / p['h'] ** 2, 3), H0=round(100 * p['h'], 1),
               w0_proj=round(pc['w0'], 3), wa_proj=round(pc['wa'], 3),
               w_app=[round(float(w), 3) for w in w_app], w_own=[round(float(w), 3) for w in w_own], future=fut)
    print(f"{label:24s} dchi2={row['dchi2']:+7.2f} Om0={row['Om0']:.3f} H0={row['H0']:.1f} "
          f"proj w0={row['w0_proj']:+.2f} wa={row['wa_proj']:+.2f} beta={p['beta']:.3f} {fut}")
    return row

for key, kind in (('hde', 'hde'), ('ihde_best', 'ihde'), ('ibhde_best', 'ibhde')):
    P[key]['future'] = M.future(P[key]['params'], kind); print(key, P[key]['dchi2'], P[key]['future'])
for row in P['xi_scan']:
    row['future'] = M.future(row['params'], 'ihde')
print('\nDelta scan, re-classified fates:')
for row in P['delta_scan']:
    row['future'] = M.future(row['params'], 'bhde'); print(f"  {row['label']:12s} dchi2={row['dchi2']:+6.2f} {row['future']}")

M.BOUNDS['Delta'] = (0.0, 10.0)
print('\nExtended Delta scan:')
for D in [3.5, 4.0, 5.0, 6.0, 8.0]:
    st = dict(M.START, beta=0.56)
    p, c2 = M.fit('bhde', st, fixed={'Delta': D})
    P['delta_scan'].append(summarise('bhde', p, c2, f'Delta={D:.2f}'))
M.BOUNDS['Delta'] = (2.05, 10.0)
best = min(P['delta_scan'], key=lambda r: r['chi2'])
p, c2 = M.fit('bhde', dict(M.START, beta=best['params']['beta'], Delta=best['params']['Delta']))
P['gen_best'] = summarise('bhde', p, c2, 'generalised best fit')
M.BOUNDS['Delta'] = (0.0, 1.0)
p, c2 = M.fit('bhde', dict(M.START, beta=0.55, Delta=0.9))
P['bhde_best'] = summarise('bhde', p, c2, 'Barrow-range best fit')
json.dump(P, open('cbs_profiles.json', 'w'), indent=1, default=float)
