"""Cosmic Boundary Singularity model: boundary (holographic) energy on the future event horizon.

Units: c = 1 in the dynamics. Flat universe, matter + boundary energy (radiation neglected, z < ~1000).
rho_b = 3 beta^2 M_P^2 / L^2,  L = future event horizon.
Omega_b' = Omega_b (1 - Omega_b) (1 + 2 sqrt(Omega_b)/beta),   ' = d/dln a
w_b = -1/3 - 2 sqrt(Omega_b) / (3 beta)
dlnE/dlna = -(3/2) (1 + w_b Omega_b)
"""
import numpy as np

# ---------- magnitudes ----------
c = 2.99792458e8; G = 6.67430e-11; hbar = 1.054571817e-34
H0_kmsMpc = 67.4
Mpc = 3.0856775814913673e22
H0 = H0_kmsMpc * 1e3 / Mpc
L_H = c / H0
rho_crit = 3 * H0**2 / (8 * np.pi * G)
Omega_L = 0.685
rho_DE_obs = Omega_L * rho_crit
rho_casimir = hbar / (c * L_H**4)                 # (hbar c / L^4) / c^2  -> kg/m^3
rho_planck = c**5 / (hbar * G**2)                 # Planck mass density
rho_boundary = 3 * c**2 / (8 * np.pi * G * L_H**2)
print(f'Hubble radius c/H0 = {L_H:.3e} m = {L_H/Mpc:.0f} Mpc')
print(f'observed dark energy density   = {rho_DE_obs:.3e} kg/m^3')
print(f'Casimir estimate hbar/(c L^4)  = {rho_casimir:.3e} kg/m^3   ratio to obs = 10^{np.log10(rho_casimir/rho_DE_obs):.1f}')
print(f'Planck density c^5/(hbar G^2)  = {rho_planck:.3e} kg/m^3   ratio to obs = 10^{np.log10(rho_planck/rho_DE_obs):.1f}')
print(f'Boundary 3c^2/(8 pi G L^2)     = {rho_boundary:.3e} kg/m^3   ratio to obs = {rho_boundary/rho_DE_obs:.2f}')
print(f'geometric mean sqrt(Planck*Casimir) = {np.sqrt(rho_planck*rho_casimir):.3e}  vs c^2/(G L^2) = {c**2/(G*L_H**2):.3e}')

# ---------- dynamics ----------
Om0 = 0.31

def rhs(y, beta):
    Ob, lnE = y
    s = np.sqrt(max(Ob, 0.0))
    w = -1/3 - 2*s/(3*beta)
    return np.array([Ob*(1-Ob)*(1 + 2*s/beta), -1.5*(1 + w*Ob)])

def integrate(beta, x_end, n=20000):
    xs = np.linspace(0.0, x_end, n)
    h = xs[1]-xs[0]
    y = np.array([1-Om0, 0.0]); out = [y.copy()]
    for _ in xs[1:]:
        k1 = rhs(y, beta); k2 = rhs(y+h/2*k1, beta); k3 = rhs(y+h/2*k2, beta); k4 = rhs(y+h*k3, beta)
        y = y + h/6*(k1+2*k2+2*k3+k4); out.append(y.copy())
    return xs, np.array(out)

def w_of(Ob, beta):
    return -1/3 - 2*np.sqrt(Ob)/(3*beta)

Hubble_time_Gyr = 1/H0/3.15576e16
print(f'\n1/H0 = {Hubble_time_Gyr:.2f} Gyr, Omega_m0 = {Om0}')

betas = [0.458, 0.649, 0.725, 1.0, 1.086]
zgrid = [0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5]
results = {}
for beta in betas:
    xs, Y = integrate(beta, -np.log(1+1100), 40000)   # backwards to z=1100
    a = np.exp(xs); z = 1/a - 1
    Ob = Y[:, 0]; E = np.exp(Y[:, 1])
    w = w_of(Ob, beta)
    # CPL equivalent at a=1: w0 = w(1), wa = -dw/da
    w0 = w[0]
    dwda = (w[1]-w[0])/(a[1]-a[0])
    wa = -dwda
    q = 0.5*(1 + 3*w*Ob)
    zt = np.interp(0, q, z) if q[0] < 0 else np.nan  # q increases toward past
    # age of universe (matter+DE only; radiation neglected)
    age = np.trapezoid(1/E[::-1], xs[::-1]) * Hubble_time_Gyr
    Ob_rec = Ob[-1]
    results[beta] = dict(w0=w0, wa=wa, zt=zt)
    print(f'\nbeta={beta}: w0={w0:.3f}, wa(CPL slope at a=1)={wa:+.3f}, q0={q[0]:.3f}, z_transition={zt:.2f}, age~{age:.2f} Gyr, Omega_b(z=1100)={Ob_rec:.2e}')
    print('   z   : ' + '  '.join(f'{zz:>6}' for zz in zgrid))
    print('   w(z): ' + '  '.join(f'{np.interp(zz, z, w):6.3f}' for zz in zgrid))
    print('   Ob  : ' + '  '.join(f'{np.interp(zz, z, Ob):6.3f}' for zz in zgrid))

    # future: Big Rip?
    if beta < 1:
        xf, Yf = integrate(beta, 40.0, 40000)
        Ef = np.exp(Yf[:, 1])
        t_future = np.trapezoid(1/Ef, xf) * Hubble_time_Gyr
        w_inf = -1/3 - 2/(3*beta)
        # analytic tail beyond x=40: H ~ E40 * exp(p (x-40)), p = -(3/2)(1+w_inf)
        p = -1.5*(1+w_inf)
        tail = (1/Ef[-1])/p * Hubble_time_Gyr
        print(f'   future: w_inf={w_inf:.3f} (<-1 -> Big Rip); time to singularity ~ {t_future+tail:.0f} Gyr from today')
        # event horizon L = beta/(H sqrt(Ob)) in units of c/H0 today
        L_today = beta/np.sqrt(1-Om0)
        print(f'   event-horizon boundary radius today = {L_today:.3f} c/H0 = {L_today*L_H/Mpc/1000:.2f} Gpc (proper); L -> 0 at the rip, curvature ~1/L^2 -> infinity')
    else:
        print(f'   future: w -> {-1/3-2/(3*beta):.3f} >= -1, no future singularity')

# particle-horizon boundary (past singular boundary) : w = -1/3 + 2 sqrt(Ob)/(3 beta) > -1/3 -> never accelerates
print('\nParticle-horizon (past) boundary: w = -1/3 + 2 sqrt(Omega)/(3 beta) > -1/3 always -> cannot accelerate.')
print('Hubble-radius boundary: rho ~ H^2 tracks matter, w_eff = 0 -> cannot accelerate (Hsu 2004).')

# DESI DR2 CPL reference (DESI+CMB+DESY5): w0=-0.752, wa=-0.86
print('\nDESI DR2 CPL (DESI+CMB+DESY5) w(z) = -0.752 - 0.86 z/(1+z):')
print('   w(z): ' + '  '.join(f'{-0.752-0.86*zz/(1+zz):6.3f}' for zz in zgrid))

# chart rows: w(z) for two beta values + DESI CPL
print('\nCHART ROWS')
zc = np.round(np.arange(0, 2.51, 0.25), 2)
for beta in [0.725, 1.086]:
    xs, Y = integrate(beta, -np.log(1+5), 20000)
    z = np.exp(-xs) - 1; w = w_of(Y[:, 0], beta)
    print(beta, [round(float(np.interp(zz, z, w)), 3) for zz in zc])
print('desi', [round(-0.752-0.86*zz/(1+zz), 3) for zz in zc])
print('z', list(zc))
