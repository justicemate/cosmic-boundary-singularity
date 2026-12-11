"""Combine all LCDM false-alarm simulations and report how often noise alone matches the observed improvement.
Usage: python -I cbs_mocks_summary.py out.json file1.jsonl [file2.jsonl ...]
Duplicate seeds are dropped. Intervals are exact Clopper-Pearson (95%). Sigma values are two-sided. No SciPy needed.
"""
import sys, json
import numpy as np
import math


def binom_cdf(k, n, p):
    # P(X <= k), summed in log space
    if p <= 0: return 1.0
    if p >= 1: return 0.0 if k < n else 1.0
    lp, lq = math.log(p), math.log1p(-p)
    t = [math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1) + j * lp + (n - j) * lq for j in range(k + 1)]
    m = max(t)
    return min(1.0, math.exp(m) * sum(math.exp(x - m) for x in t))


def solve(f, lo=0.0, hi=1.0):
    # f increasing on [lo, hi], root by bisection
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return 0.5 * (lo + hi)


OBS = {'free': -9.84, 'w0wa': -9.75, 'fixed': -8.39}   # DES-Dovekie + DESI DR2 + Planck 2018 priors


def cp(k, n, cl=0.95):
    a = 1 - cl
    # lower: P(X >= k | lo) = a/2 ; upper: P(X <= k | hi) = a/2
    lo = 0.0 if k == 0 else solve(lambda p: (1 - binom_cdf(k - 1, n, p)) - a / 2)
    hi = 1.0 if k == n else solve(lambda p: a / 2 - binom_cdf(k, n, p))
    return lo, hi


def sig(p):
    return solve(lambda z: p - math.erfc(z / math.sqrt(2)), 0.0, 40.0) if p > 0 else float('inf')


rows = {}
for f in sys.argv[2:]:
    for line in open(f):
        r = json.loads(line)
        rows.setdefault(r['i'], r)
rows = list(rows.values())
out = {'n_total': len(rows)}
for key, obs in OBS.items():
    v = np.array([r[key] for r in rows if key in r])
    n, k = len(v), int((v <= obs).sum())
    p = k / n
    lo, hi = cp(k, n)
    out[key] = dict(n=n, count=k, p=p, p_lo=lo, p_hi=hi,
                    sigma=sig(p), sigma_lo=sig(hi), sigma_hi=sig(lo),
                    median=float(np.median(v)),
                    pct=[round(float(x), 2) for x in np.percentile(v, [2.5, 16, 50, 84, 97.5])])
d = np.array([r['Delta'] for r in rows if 'Delta' in r])
out['frac_Delta_gt2'] = float((d > 2).mean())
json.dump(out, open(sys.argv[1], 'w'), indent=1)
for key in OBS:
    o = out[key]
    print(f"{key:6s} {o['count']}/{o['n']} = {100*o['p']:.2f}%  95% CI {100*o['p_lo']:.2f}-{100*o['p_hi']:.2f}%  "
          f"-> {o['sigma']:.2f} sigma (range {o['sigma_lo']:.2f}-{o['sigma_hi']:.2f})")
print('fraction of free fits with Delta > 2:', round(out['frac_Delta_gt2'], 3))
