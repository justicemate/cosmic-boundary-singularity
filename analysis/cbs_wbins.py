"""Model-free check: w(z) in 4 redshift bins (0-0.3, 0.3-0.6, 0.6-1.0, 1.0-2.5; w=-1 beyond),
fitted to DESI DR2 BAO + Planck distance priors + SNe. Compares the reconstruction with what
CBS (Delta = 2*sqrt2), w0wa and LCDM would produce in the same bins.
Usage: python -I cbs_wbins.py <des|pp> <out.json>"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_tools as T
M, S = T.M, T.S

sample, outf = sys.argv[1], sys.argv[2]
sn = T.load(sample)
y_obs, d_obs = sn.y.copy(), M.DATA.copy()
names = M.PARAMS['wbin']
lc = T.params(T.MAIN[sample], 'lcdm')
st = dict(M.START, **{k: lc[k] for k in ('wb', 'wc', 'h')})
best = None
for w_start in (-1.0, -0.85):
    st.update({f'w{i+1}': w_start for i in range(T.NB)})
    p, c = S.fit2('wbin', st, sn, restarts=3)
    if best is None or c < best[1]:
        best = (p, c)
p, c = best
x0 = np.array([p[n] for n in names])
f = lambda q: S.chi2_tot(q, 'wbin', names, {}, sn)
H = T.hessian(f, x0, [1e-4, 1e-3, 3e-3] + [0.03] * T.NB)
cov = 2 * np.linalg.inv(H)
iw = slice(3, 3 + T.NB)
w = x0[iw]; Cw = cov[iw, iw]; sig = np.sqrt(np.diag(Cw)); Ci = np.linalg.inv(Cw)
print(f'{sample}: chi2={c:.2f} (LCDM {json.load(open(T.MAIN[sample]))["lcdm"]["chi2"]:.2f})', flush=True)
for i in range(T.NB):
    print(f'  z {T.ZE[i]:.1f}-{T.ZE[i+1]:.1f}: w = {w[i]:+.3f} +- {sig[i]:.3f}   ({(w[i]+1)/sig[i]:+.1f} sigma from -1)')
corr = Cw / np.outer(sig, sig)
print('  correlations:', np.round(corr, 2).tolist())

# what each model would look like in the same bins (fit the binned model to its noise-free predictions)
def implied(pm, kind):
    t, mu = T.model_data(pm, kind, sn)
    M.DATA = t; sn.y = mu
    stm = dict(M.START, **{k: pm[k] for k in ('wb', 'h')}, wc=pm['wc'])
    stm.update({f'w{i+1}': -0.95 for i in range(T.NB)})
    q, cq = S.fit2('wbin', stm, sn, restarts=3)
    M.DATA = d_obs; sn.y = y_obs
    return np.array([q[f'w{i+1}'] for i in range(T.NB)]), cq

res = dict(sample=sample, chi2=c, params=p, w=w.tolist(), sigma=sig.tolist(), corr=corr.tolist(), edges=T.ZE)
for label, pm, kind in (('CBS 2sqrt2', T.params(T.C1[sample]), 'bhde'),
                        ('CBS free', T.params(T.PROF[sample], 'gen'), 'bhde'),
                        ('w0wa', T.params(T.MAIN[sample], 'cpl'), 'cpl')):
    wi, cq = implied(pm, kind)
    d = w - wi
    res[label] = dict(w=wi.tolist(), resid_chi2_of_fit=cq, chi2_vs_recon=float(d @ Ci @ d))
    print(f'  {label:11s} implies w = {np.round(wi, 3).tolist()}  -> mismatch chi2 = {d @ Ci @ d:.2f} (4 bins)')
d = w + 1
res['LCDM'] = dict(w=[-1.0] * T.NB, chi2_vs_recon=float(d @ Ci @ d))
print(f'  LCDM        implies w = [-1]*4 -> mismatch chi2 = {d @ Ci @ d:.2f} (4 bins)')
json.dump(res, open(outf, 'w'), indent=1)
