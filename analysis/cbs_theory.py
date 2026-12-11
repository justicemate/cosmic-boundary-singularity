"""Theory checks on the best fits:
 (1) self-consistency: the event horizon computed from the solution, L = a * integral_t^t_end dt'/a,
     must equal the L the equations assumed (L from rho_b ~ L^(Delta-2));
 (2) second law: does the apparent horizon (radius c/H) ever shrink?  Does the event horizon?
Usage: python -I cbs_theory.py"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_tools as T
M = T.M


def forward(p):
    rhs, info, (u, v) = M.make_rhs(p, 'bhde')
    D = p['Delta']; Ode = info['Ode']; H0L0 = p['beta'] / math.sqrt(Ode); lnr0 = math.log(Ode)
    xs, Es, vs = [], [], []
    x = 0.0
    while x < 60:
        k1 = rhs(x, u, v)
        if not all(map(math.isfinite, k1)):
            break
        xs.append(x); Es.append(k1[4]); vs.append(v)
        h = min(2e-3, 0.002 / max(abs(k1[1]), 1e-9))
        if h < 1e-12:
            break
        k2 = rhs(x + h / 2, u, v + h / 2 * k1[1]); k3 = rhs(x + h / 2, u, v + h / 2 * k2[1]); k4 = rhs(x + h, u, v + h * k3[1])
        if not all(map(math.isfinite, k2 + k3 + k4)):
            break
        v += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); x += h
    xs, Es, vs = map(np.array, (xs, Es, vs))
    HL_assumed = Es * H0L0 * np.exp((vs - lnr0) / (D - 2))
    L_assumed = HL_assumed / Es
    g = np.exp(-xs) / Es                       # integrand of L/a = int dt/a = int e^-x / E dx
    tail = np.concatenate([np.cumsum(((g[1:] + g[:-1]) / 2 * np.diff(xs))[::-1])[::-1], [0.0]])
    L_true = np.exp(xs) * tail
    return xs, Es, L_assumed, L_true, HL_assumed


out = {}
for label, fn, key in (('CBS 2sqrt2 (DES)', 'c1_des.json', None), ('CBS 2sqrt2 (Pantheon+)', 'c1_pp.json', None),
                       ('CBS free (DES)', 'sn_des_prof.json', 'gen'), ('CBS free (Pantheon+)', 'sn_pp_prof.json', 'gen')):
    p = T.params(fn, key)
    xs, Es, La, Lt, HL = forward(p)
    a_end = math.exp(xs[-1])
    chk = {f'a={math.exp(x):.2f}': (round(float(np.interp(x, xs, La)), 4), round(float(np.interp(x, xs, Lt)), 4))
           for x in (0.0, 0.25, 0.5, xs[-1] - 0.05)}
    # past: apparent horizon from the stored background
    bg = M.background(p, 'bhde')
    dlnE_past = np.gradient(np.log(bg['E']), bg['x'])
    dlnE_fut = np.gradient(np.log(Es), xs)
    i_turn = np.argmax(HL < 1) if np.any(HL < 1) else None
    row = dict(Delta=p['Delta'], a_end=round(a_end, 3), L_today_assumed=float(La[0]), L_today_true=float(Lt[0]),
               rel_err_today=float(abs(La[0] - Lt[0]) / Lt[0]), checks=chk,
               apparent_horizon_ever_shrinks=bool(max(dlnE_past.max(), dlnE_fut[:-5].max()) > 0),
               max_dlnH_dlna=float(max(dlnE_past.max(), dlnE_fut[:-5].max())),
               event_horizon_HL_today=float(HL[0]))
    out[label] = row
    print(label, json.dumps(row), flush=True)
json.dump(out, open('theory_checks.json', 'w'), indent=1)
