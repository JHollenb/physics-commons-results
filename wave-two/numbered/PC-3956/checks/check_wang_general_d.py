"""Wang's Eq. 78 -> 79 in general dimension d, from his own inputs (paper Sec. 6.3), and the corrected formula.

Part A (symbolic d). Using Wang's Eq. 74 (boundary), Eq. 77 (volume element) and his identities (11b)-(11f)
as printed in arXiv:1904.01034v2, with sphere averages <n^i n^j> = delta/(d-1) and
<n^i n^j n^k n^l> = delta^(4)/((d-1)(d+1)), integrate Eq. 78 and compare with the printed Eq. 79.
Then replace the trace of the t^2 r^2 bracket (4E^2 from Eq. 77) by the trace from Eq. 76 (3H^2)
and print the corrected general-d formula; at d = 4 it must give 17/630 E^2 + 1/210 B^2.

Part B (d = 4 and d = 5, exact rationals). For random Weyl tensors (traceless algebraic curvature tensors)
check the identities used: (11b) D_ikjk = E_ij, (11c) H_kli H_lki = H^2/2, (11d), (11e), (11f) as printed,
the vanishing trace of Wang's symmetrized H term, and that the t^2 r^2 coefficient of Eq. 76 is
-(1/180) Q_ij n^i n^j with Q as in check_jacobian_wang77.py and tr Q = 3 H^2.
"""
import random
import time
from itertools import product

import sympy as sp

t0 = time.time()
ok = True
# ---------------- Part A ----------------
d, E2, H2, D2, t = sp.symbols('d E2 H2 D2 t', positive=True)
A2 = 1 / (d - 1)
A4 = 1 / ((d - 1) * (d + 1))


def Jd(a, b):
    """int_0^1 dt t^a int_0^{1-t} dr r^{d-2+b}."""
    return sp.gamma(a + 1) * sp.gamma(d + b) / sp.gamma(a + d + b + 1) / (d - 1 + b)


def jac(q2avg):
    q4avg = (2 * E2 - 3 * H2 + (sp.Rational(3, 2) * D2 + E2)) * A4  # (11e), (11d), (11f) as printed
    return -sp.Rational(1, 90) * (E2 * Jd(4, 0) + q2avg * Jd(2, 2) + q4avg * Jd(0, 4))


# Eq. 74 upper cone, l = 1: r = (1-t){1 + a2 + a4}; per unit solid angle the boundary term of Eq. 78 is
# 2 int_0^1 dt (1-t)^(d-1) [a4 + (d-2)/2 a2^2] (sphere averages taken).
a2sq = 2 * E2 * A4 / 36                     # <(E_nn)^2>/36, (11e)
a4_0 = 2 * E2 * A4 / 24                     # <(E_nn)^2>/24
a4_t = -E2 * A2 / 45                        # -<E_ik E_kj n n> t/45
a4_tt = (E2 * A2 + (sp.Rational(3, 2) * H2 - 2 * E2) * A4) / 90   # (1-t)^2 <...>/90, (11d), (11e)
bnd = 2 * ((a4_0 + (d - 2) / 2 * a2sq) * sp.integrate((1 - t) ** (d - 1), (t, 0, 1))
           + a4_t * sp.integrate(t * (1 - t) ** (d - 1), (t, 0, 1))
           + a4_tt * sp.integrate((1 - t) ** (d + 1), (t, 0, 1)))
den = 90 * (d - 1) * (d + 1) * (d + 2) * (d + 3) * (d + 4)
wang79 = ((7 * d ** 3 + 58 * d ** 2 + 146 * d + 108) * E2 + 6 * (d + 2) * (d + 6) * H2
          - sp.Rational(3, 2) * (d + 2) * D2) / den
his = sp.factor(sp.simplify(bnd + jac(4 * E2 * A2)))
num_his = sp.expand(sp.simplify(his * den))
print('Wang Eqs. 74 + 77 + (11) through Eq. 78, numerator over 90(d-1)(d+1)(d+2)(d+3)(d+4):')
print('   ', sp.collect(num_his, [E2, H2, D2], sp.factor))
diff = sp.factor(sp.simplify((wang79 - his) * den))
print('printed Eq. 79 minus that (same denominator):', diff)
ok = ok and sp.expand(diff - (6 * (d + 2) * (d + 6) - 3 * (d ** 2 + 8 * d + 14)) * H2) == 0
print('   = [6(d+2)(d+6) - 3(d^2+8d+14)] H^2 :', sp.expand(diff - (6 * (d + 2) * (d + 6) - 3 * (d ** 2 + 8 * d + 14)) * H2) == 0)
corr = sp.factor(sp.simplify(bnd + jac(3 * H2 * A2)))
num_corr = sp.expand(sp.simplify(corr * den))
print('corrected (t^2 r^2 trace 3H^2), numerator over the same denominator:')
print('   ', sp.collect(num_corr, [E2, H2, D2], sp.factor))
target = (7 * d ** 3 + 58 * d ** 2 + 146 * d + 116) * E2 + 3 * (d + 2) * (d + 6) * H2 - sp.Rational(3, 2) * (d + 2) * D2
ok = ok and sp.expand(num_corr - target) == 0
print('   equals (7d^3+58d^2+146d+116)E^2 + 3(d+2)(d+6)H^2 - (3/2)(d+2)D^2 :', sp.expand(num_corr - target) == 0)
B2 = sp.symbols('B2', positive=True)
Vflat = 2 / (d * (d - 1))
for name, expr in [('Wang Eq. 79', wang79), ('his inputs', his), ('corrected', corr)]:
    rel = sp.expand((expr / Vflat).subs({d: 4, H2: 2 * B2, D2: 4 * E2}))
    print(f'   d=4 relative ({name}): {rel}')
rel4 = sp.expand((corr / Vflat).subs({d: 4, H2: 2 * B2, D2: 4 * E2}))
ok = ok and rel4 == sp.Rational(17, 630) * E2 + B2 / 210

# ---------------- Part B ----------------
rng = random.Random(4)


def weyl_random(dim):
    """Random Lorentzian Weyl tensor: sum of Kulkarni-Nomizu products of random symmetric matrices, traces removed."""
    et = [-1] + [1] * (dim - 1)
    Nd = range(dim)

    def sym():
        m = [[sp.Rational(rng.randint(-3, 3), rng.randint(1, 2)) for _ in Nd] for _ in Nd]
        return [[m[a][b] + m[b][a] for b in Nd] for a in Nd]
    R = {}
    hs = [(sym(), sym()) for _ in range(3)]
    for a, b, c, e in product(Nd, repeat=4):
        R[a, b, c, e] = sum(h[a][c] * k[b][e] + h[b][e] * k[a][c] - h[a][e] * k[b][c] - h[b][c] * k[a][e] for h, k in hs)
    g = [[et[a] if a == b else 0 for b in Nd] for a in Nd]
    Ric = [[sum(et[p] * R[p, a, p, b] for p in Nd) for b in Nd] for a in Nd]
    Rs = sum(et[a] * Ric[a][a] for a in Nd)
    C = {}
    for a, b, c, e in product(Nd, repeat=4):
        C[a, b, c, e] = (R[a, b, c, e]
                         - sp.Rational(1, dim - 2) * (g[a][c] * Ric[b][e] - g[a][e] * Ric[b][c] - g[b][c] * Ric[a][e] + g[b][e] * Ric[a][c])
                         + Rs / ((dim - 1) * (dim - 2)) * (g[a][c] * g[b][e] - g[a][e] * g[b][c]))
    for b, e in product(Nd, repeat=2):
        assert sum(et[p] * C[p, b, p, e] for p in Nd) == 0
    return C


for dim in (4, 5):
    C = weyl_random(dim)
    S = range(dim - 1)
    E = [[C[0, i + 1, 0, j + 1] for j in S] for i in S]
    H = [[[C[0, i + 1, j + 1, k + 1] for k in S] for j in S] for i in S]
    D = [[[[C[i + 1, j + 1, k + 1, l + 1] for l in S] for k in S] for j in S] for i in S]
    e2 = sum(E[i][j] ** 2 for i in S for j in S)
    h2 = sum(H[i][j][k] ** 2 for i in S for j in S for k in S)
    dd2 = sum(D[i][j][k][l] ** 2 for i in S for j in S for k in S for l in S)
    dl = lambda a, b: 1 if a == b else 0
    d4 = lambda k, l, m, q: dl(k, l) * dl(m, q) + dl(k, m) * dl(l, q) + dl(k, q) * dl(l, m)
    r = {}
    r['(11b) D_ikjk = E_ij'] = all(sum(D[i][k][j][k] for k in S) == E[i][j] for i in S for j in S)
    r['(11c) H_kli H_lki = H^2/2'] = sum(H[k][l][i] * H[l][k][i] for k in S for l in S for i in S) == h2 / 2
    r['(11d) = 3H^2/2'] = sum(H[k][i][l] * H[m][i][q] * d4(k, l, m, q) for k, i, l, m, q in product(S, repeat=5)) == sp.Rational(3, 2) * h2
    r['(11e) = 2E^2'] = sum(E[k][l] * E[m][q] * d4(k, l, m, q) for k, l, m, q in product(S, repeat=4)) == 2 * e2
    r['(11f) = 3D^2/2 + E^2 (as printed in v2)'] = sum(D[p][k][i][l] * D[p][m][i][q] * d4(k, l, m, q)
                                                    for p, k, i, l, m, q in product(S, repeat=6)) == sp.Rational(3, 2) * dd2 + e2
    r['trace of Wang sym-H term = 0'] = sum(4 * H[i][l][k] * (H[l][i][k] + H[k][i][l]) / 2 for i in S for l in S for k in S) == 0
    trQ = (sum(2 * E[k][l] * D[k][i][l][i] for i in S for k in S for l in S) - 2 * sum(E[i][k] * E[k][i] for i in S for k in S)
           + sum(2 * H[k][l][i] * H[k][l][i] + 2 * H[k][l][i] * H[l][k][i] for i in S for k in S for l in S))
    r['tr Q = 3H^2'] = trQ == 3 * h2
    # t^2 r^2 coefficient of -(1/180) C C x^4 equals -(1/180) Q_ij n^i n^j (as a symmetric matrix)
    et = [-1] + [1] * (dim - 1)
    Nd = range(dim)
    tt = sp.symbols('tt')
    nv = sp.symbols(f'm1:{dim}')
    xv = [tt] + list(nv)
    Mx = [[sum(C[gg, m, a, v] * xv[m] * xv[v] for m in Nd for v in Nd) for a in Nd] for gg in Nd]
    w = sp.expand(sum(et[gg] * et[a] * Mx[gg][a] ** 2 for gg in Nd for a in Nd))
    t2 = sp.Poly(w, tt).as_dict().get((2,), 0)
    Qn = sp.expand(sum((2 * sum(E[k][l] * D[k][i][l][j] for k in S for l in S) - 2 * sum(E[i][k] * E[k][j] for k in S)
                        + 2 * sum(H[k][l][i] * H[k][l][j] for k in S for l in S)
                        + 2 * sum(H[k][l][i] * H[l][k][j] for k in S for l in S)) * nv[i] * nv[j] for i in S for j in S))
    r['Eq.76 t^2 coefficient = Q_ij n n'] = sp.expand(t2 - Qn) == 0
    print(f'd = {dim}: E^2={e2}, H^2={h2}, D^2={dd2}')
    for k_, v in r.items():
        print(f'   {k_}: {v}')
        ok = ok and v
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
