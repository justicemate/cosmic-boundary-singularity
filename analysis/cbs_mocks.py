"""False-alarm / power test with simulated data (DESI DR2 BAO + Planck distance priors + DES-Dovekie SNe).
Usage: python -I cbs_mocks.py <lcdm|cbs> <n_mocks> <first_seed> <out.jsonl> <sn_dir> [workers]
  lcdm : mocks drawn from the LCDM best fit -> how often noise alone gives the observed improvement
  cbs  : mocks drawn from the CBS (Delta = 2*sqrt2) best fit -> what improvement to expect if CBS is true
Each mock is refitted exactly as the real data were: LCDM, w0wa, CBS with Delta = 2*sqrt2,
CBS with Delta free (grid of fixed-Delta fits, then a free refinement from the best grid point).
"""
import sys, os, math, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cbs_extensions as M
import cbs_sn as S
from multiprocessing import Pool

R2 = 2 * math.sqrt(2)
GRID = [1.0, 2.5, 3.0, 3.7, 4.5, 6.0]
G = {}


def init(ddir, fid_kind, fid):
    z, zh, y, icov = S.load_des(ddir)
    sn = S.SN(z, zh, y, icov)
    bg = M.background(fid, fid_kind)
    t0, _ = M.theory(fid, fid_kind, bg)
    dm = np.interp(sn.x, bg['x'], bg['chi'])
    mu0 = 5 * np.log10(sn.fac * dm * M.C / (100 * fid['h'])) + 25
    G.update(sn=sn, t0=t0, mu0=mu0, fid=fid,
             Lc=np.linalg.cholesky(np.linalg.inv(M.ICOV)), Ls=np.linalg.cholesky(np.linalg.inv(icov)))


def run(args):
    i, mode = args
    rng = np.random.default_rng(int(i))
    M.DATA = G['t0'] + G['Lc'] @ rng.standard_normal(len(G['t0']))
    sn = G['sn']; sn.y = G['mu0'] + G['Ls'] @ rng.standard_normal(sn.n)
    base = {k: G['fid'][k] for k in ('wb', 'wc', 'h')}
    t = time.time()
    pl, cl = S.fit2('lcdm', dict(M.START, **base), sn)
    base = {k: pl[k] for k in ('wb', 'wc', 'h')}
    cc = min(S.fit2('cpl', dict(M.START, **base, w0=w0, wa=wa), sn)[1] for w0, wa in ((-0.9, -0.3), (-1.0, 0.0)))
    cfix = min(S.fit2('bhde', dict(M.START, **base, beta=b), sn, fixed={'Delta': R2})[1] for b in (0.55, 0.85))
    out = dict(i=int(i), chi2_lcdm=cl, w0wa=cc - cl, fixed=cfix - cl)
    if mode == 'full':
        res, st = [], dict(M.START, **base, beta=0.6)
        for D in GRID:
            p, c = S.fit2('bhde', st, sn, fixed={'Delta': D})
            res.append((c, D, p)); st = dict(p); st.pop('Delta')
        c, D, p = min(res, key=lambda r: r[0])
        M.BOUNDS['Delta'] = (2.05, 10.0) if D > 2 else (0.0, 1.999)
        pf, cf = S.fit2('bhde', dict(p), sn)
        if cf < c:
            c, D = cf, pf['Delta']
        if cfix < c:
            c, D = cfix, R2
        out.update(free=c - cl, Delta=D)
    out['sec'] = round(time.time() - t, 1)
    return out


if __name__ == '__main__':
    fidk, n, first, outf, ddir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
    workers = int(sys.argv[6]) if len(sys.argv) > 6 else 12
    if fidk == 'lcdm':
        fid, kind, mode = json.load(open('sn_des_main.json'))['lcdm']['params'], 'lcdm', 'full'
    else:
        fid, kind, mode = json.load(open('c1_des.json'))['params'], 'bhde', 'fast'
    fid = {k: float(v) for k, v in fid.items()}
    t0 = time.time()
    with Pool(workers, initializer=init, initargs=(ddir, kind, fid)) as pool, open(outf, 'a') as fh:
        for k, r in enumerate(pool.imap_unordered(run, [(first + j, mode) for j in range(n)])):
            fh.write(json.dumps(r) + '\n'); fh.flush()
            if k % 12 == 0:
                print(f'{k+1}/{n} done, {time.time()-t0:.0f}s elapsed, last mock {r["sec"]}s', flush=True)
    print('finished', flush=True)
