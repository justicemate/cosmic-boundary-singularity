"""Check the bounded-universe metric of Section 2.1: is r = R_c a curvature singularity?"""
import sympy as sp

t, r, th, ph, R = sp.symbols('t r theta phi R_c', positive=True)
a = sp.Function('a')(t)
x = [t, r, th, ph]
g = sp.diag(-1, a**2 / (1 - r**2 / R**2), a**2 * r**2, a**2 * r**2 * sp.sin(th)**2)
gi = g.inv()
n = 4

Gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], x[k]) + sp.diff(g[l, k], x[j]) - sp.diff(g[j, k], x[l]))
                         for l in range(n)) / 2) for k in range(n)] for j in range(n)] for i in range(n)]

def Riem(i, j, k, l):  # R^i_{jkl}
    e = sp.diff(Gam[i][j][l], x[k]) - sp.diff(Gam[i][j][k], x[l])
    e += sum(Gam[i][k][m] * Gam[m][j][l] - Gam[i][l][m] * Gam[m][j][k] for m in range(n))
    return sp.simplify(e)

Rud = [[[[Riem(i, j, k, l) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
# lower first index
Rdddd = [[[[sp.simplify(sum(g[i, m] * Rud[m][j][k][l] for m in range(n))) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
# raise all for K
K = 0
for i in range(n):
    for j in range(n):
        for k in range(n):
            for l in range(n):
                if Rdddd[i][j][k][l] != 0:
                    K += Rdddd[i][j][k][l] * gi[i, i] * gi[j, j] * gi[k, k] * gi[l, l] * Rdddd[i][j][k][l]
K = sp.simplify(K)
Ric = sp.Matrix(n, n, lambda j, l: sp.simplify(sum(Rud[i][j][i][l] for i in range(n))))
Rs = sp.simplify(sum(gi[j, l] * Ric[j, l] for j in range(n) for l in range(n)))
print('Ricci scalar R =', Rs)
print('Kretschmann K =', K)
print('dK/dr == 0 (no r-dependence)?', sp.simplify(sp.diff(K, r)) == 0)
adot, addot = sp.diff(a, t), sp.diff(a, t, 2)
K_expected = 12 * ((addot / a)**2 + (adot**2 / a**2 + 1 / (a**2 * R**2))**2)
print('K == 12[(a\'\'/a)^2 + (H^2 + 1/(a^2 R_c^2))^2] ?', sp.simplify(K - K_expected) == 0)

# Coordinate change r = R_c sin(chi): spatial line element
chi = sp.symbols('chi', positive=True)
rr = R * sp.sin(chi)
drr = sp.diff(rr, chi)
print('g_chichi after r = R_c sin(chi):', sp.simplify(drr**2 / (1 - rr**2 / R**2)), '(on 0<chi<pi/2)')
