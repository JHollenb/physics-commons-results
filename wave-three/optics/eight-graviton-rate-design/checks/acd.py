"""Volume of a small Alexandrov interval (causal diamond) in a 4D vacuum spacetime, through
relative order l^4 * curvature^2, in Riemann normal coordinates (RNC) at the diamond's midpoint O.

Units: l = 1 (half the proper duration of the central geodesic), orthonormal frame at O with
e_0 = u (the unit tangent of the central geodesic), eta = diag(-1, 1, 1, 1).
Bookkeeping parameter lam counts powers of curvature length: h2 ~ lam^2, h4 ~ lam^4.

Metric (paper Eq. 2.3):  g_ab = eta_ab + h2_ab + h4_ab with
  h2_ab = -(1/3) R_acbd x^c x^d
  h4_ab = (2/45) R_acgd R^g_ebf x^c x^d x^e x^f - (1/20) (nabla_c nabla_d R_aebf) x^c x^d x^e x^f.
The cubic term -(1/6) nabla R x^3 is omitted: its first-order contribution vanishes by the
x -> -x symmetry of the diamond (checked in check_parity_cubic.py), and its square is O(lam^6).

Cone boundaries come from Synge's world function sigma(p, x) and sigma(x, q), computed from the
stationary value of the energy functional to second order in h2 and first order in h4 (paper Sec. 3.2).
The shift of the edge (where the two cones meet) is kept (paper Sec. 3.5).
The volume element is the exact series of sqrt(-det g). Angular integrals are exact.
"""
import sympy as sp
from itertools import product

t, r, s, lam = sp.symbols('t r s lam')
n = sp.symbols('n1 n2 n3')
eta = [-1, 1, 1, 1]
R6 = range(4)


def eps3(i, j, k):
    return sp.LeviCivita(i, j, k)


def weyl_from_EB(E, B):
    """4D Weyl tensor (orthonormal, eta=diag(-1,1,1,1)) from symmetric traceless E, B."""
    C = [[[[sp.Integer(0)] * 4 for _ in R6] for _ in R6] for _ in R6]

    def setc(a, b, c, d, v):
        for (A, Bb, Cc, D, sg) in [(a, b, c, d, 1), (b, a, c, d, -1), (a, b, d, c, -1), (b, a, d, c, 1),
                                   (c, d, a, b, 1), (d, c, a, b, -1), (c, d, b, a, -1), (d, c, b, a, 1)]:
            C[A][Bb][Cc][D] = sg * v
    for i, j in product(range(3), repeat=2):
        setc(0, i + 1, 0, j + 1, E[i][j])
    for i, j, k in product(range(3), repeat=3):
        if j != k:
            setc(0, i + 1, j + 1, k + 1, sum(eps3(j, k, l) * B[l][i] for l in range(3)))
    for i, j, k, l in product(range(3), repeat=4):
        if i != j and k != l:
            C[i + 1][j + 1][k + 1][l + 1] = -sum(eps3(i, j, m) * eps3(k, l, q) * E[m][q]
                                                 for m in range(3) for q in range(3))
    return C


def check_riemann(C):
    for a, b, c, d in product(R6, repeat=4):
        assert C[a][b][c][d] == -C[b][a][c][d] == C[c][d][a][b]
        assert C[a][b][c][d] + C[a][c][d][b] + C[a][d][b][c] == 0
    for b, d in product(R6, repeat=2):
        assert sum(eta[a] * C[a][b][a][d] for a in R6) == 0, 'not Ricci flat'


def EB_of(C):
    E = sp.Matrix(3, 3, lambda i, j: C[0][i + 1][0][j + 1])
    # B_li = (1/2) eps_jkl C_0ijk  (inverse of the construction above)
    B = sp.Matrix(3, 3, lambda l, i: sp.Rational(1, 2) * sum(eps3(j, k, l) * C[0][i + 1][j + 1][k + 1]
                                                             for j in range(3) for k in range(3)))
    return E, B


def metric_pert(C, T=None):
    """h2 (order lam^2) and h4 (order lam^4) as functions of a 4-vector x."""
    def h2(x):
        return [[sp.expand(-sp.Rational(1, 3) * sum(C[a][c][b][d] * x[c] * x[d] for c in R6 for d in R6))
                 for b in R6] for a in R6]

    def h4(x):
        M = [[sum(C[a][c][b][d] * x[c] * x[d] for c in R6 for d in R6) for b in R6] for a in R6]
        out = [[sp.Rational(2, 45) * sum(M[a][g] * eta[g] * M[g][b] for g in R6) for b in R6] for a in R6]
        if T is not None:
            for a, b in product(R6, repeat=2):
                out[a][b] += -sp.Rational(1, 20) * sum(T[c][d][a][e][b][f] * x[c] * x[d] * x[e] * x[f]
                                                       for c, d, e, f in product(R6, repeat=4)
                                                       if T[c][d][a][e][b][f] != 0)
        return [[sp.expand(out[a][b]) for b in R6] for a in R6]
    return h2, h4


def world_function(A, Bp, h2, h4):
    """sigma(A,B) = sig0 + lam^2 sig2 + lam^4 sig4 (h2 to 2nd order, h4 to 1st order)."""
    D = [sp.expand(Bp[a] - A[a]) for a in R6]
    z = [sp.expand(A[a] + s * D[a]) for a in R6]
    H2 = h2(z)
    H4 = h4(z)
    sig0 = sp.Rational(1, 2) * sum(eta[a] * D[a] ** 2 for a in R6)
    q2 = sp.expand(sum(H2[a][b] * D[a] * D[b] for a in R6 for b in R6))
    q4 = sp.expand(sum(H4[a][b] * D[a] * D[b] for a in R6 for b in R6))
    sig2 = sp.integrate(q2, (s, 0, 1)) / 2
    sig4a = sp.integrate(q4, (s, 0, 1)) / 2
    # J_a = 1/2 d_a h_bc D^b D^c - d/ds(h_ab D^b); d_a acting on the field point.
    X = sp.symbols('X0:4')
    hX = h2(list(X))
    sub = dict(zip(X, z))
    J = []
    for a in R6:
        t1 = sp.Rational(1, 2) * sum(sp.diff(hX[b][c], X[a]) * D[b] * D[c] for b in R6 for c in R6)
        t1 = sp.expand(t1.subs(sub))
        t2 = sp.diff(sp.expand(sum(H2[a][b] * D[b] for b in R6)), s)
        J.append(sp.expand(t1 - t2))
    s1, s2 = sp.symbols('s1 s2')
    zeta = []
    for a in R6:
        f = eta[a] * J[a]
        F1 = sp.integrate(f.subs(s, s2), (s2, 0, s1))
        F2 = sp.integrate(F1, (s1, 0, s))
        zeta.append(sp.expand(F2 - s * F2.subs(s, 1)))
    sig4b = sp.integrate(sp.expand(sum(J[a] * zeta[a] for a in R6)), (s, 0, 1)) / 2
    return sp.expand(sig0), sp.expand(sig2), sp.expand(sig4a + sig4b)


def ang(expr):
    """Integrate a polynomial in n1,n2,n3 over the unit 2-sphere."""
    P = sp.Poly(sp.expand(expr), *n)
    tot = 0
    for (a, b, c), co in P.terms():
        if a % 2 or b % 2 or c % 2:
            continue
        tot += co * 2 * sp.gamma(sp.Rational(a + 1, 2)) * sp.gamma(sp.Rational(b + 1, 2)) * \
            sp.gamma(sp.Rational(c + 1, 2)) / sp.gamma(sp.Rational(a + b + c + 3, 2))
    return sp.simplify(tot)


def sphere(e):
    """Reduce a polynomial modulo n.n = 1 (exact on the unit sphere)."""
    return sp.expand(sp.rem(sp.expand(e), n[2] ** 2 - 1 + n[0] ** 2 + n[1] ** 2, n[2]))


def cone(sigs, r0):
    """Solve sigma=0 for r = r0(1+lam^2 e2 + lam^4 e4). sigs as polys in r (r0 is a symbol)."""
    sig0, sig2, sig4 = sigs
    e2 = sp.cancel(-sig2.subs(r, r0) / r0 ** 2)
    e4 = sp.cancel(-(sp.Rational(1, 2) * r0 ** 2 * e2 ** 2 + sp.diff(sig2, r).subs(r, r0) * r0 * e2
                     + sig4.subs(r, r0)) / r0 ** 2)
    for e in (e2, e4):
        assert sp.denom(sp.together(e)).free_symbols <= set(), ('non-polynomial', sp.denom(sp.together(e)))
    return sp.expand(e2), sp.expand(e4)


def acd_volume(C, T=None, verbose=False):
    h2, h4 = metric_pert(C, T)
    u = sp.symbols('u')  # u = 1+t on lower cone, u = 1-t on upper cone
    x = [t, r * n[0], r * n[1], r * n[2]]
    p = [-1, 0, 0, 0]
    q = [1, 0, 0, 0]
    sp_ = world_function(p, x, h2, h4)
    sq_ = world_function(x, q, h2, h4)
    sp_ = [sphere(e.subs(t, u - 1)) for e in sp_]
    sq_ = [sphere(e.subs(t, 1 - u)) for e in sq_]
    assert sp.expand(sp_[0] - (r ** 2 - u ** 2) / 2) == 0
    e2p, e4p = cone(sp_, u)
    e2q, e4q = cone(sq_, u)
    # boundary contributions: int_0^1 du u^3 (e2 + lam^2 (e4 + e2^2)) for each cone
    V2 = ang(sp.integrate(u ** 3 * (e2p + e2q), (u, 0, 1)))
    V4b = ang(sp.integrate(u ** 3 * (e4p + e2p ** 2 + e4q + e2q ** 2), (u, 0, 1)))
    # corner: a1 = u e2p at u=1, b1 = u e2q at u=1 ; contribution -(a1-b1)^2/4 per solid angle
    a1 = e2p.subs(u, 1)
    b1 = e2q.subs(u, 1)
    V4c = ang(-(a1 - b1) ** 2 / 4)
    # volume element sqrt(-g) = 1 + lam^2 s2 + lam^4 s4
    X = [t, r * n[0], r * n[1], r * n[2]]
    H2 = h2(X)
    H4 = h4(X)
    tr2 = sum(eta[a] * H2[a][a] for a in R6)
    tr4 = sum(eta[a] * H4[a][a] for a in R6)
    trsq = sum(eta[a] * H2[a][b] * eta[b] * H2[b][a] for a in R6 for b in R6)
    s2 = sp.expand(tr2 / 2)
    s4 = sp.expand(tr4 / 2 + tr2 ** 2 / 8 - trsq / 4)
    assert s2 == 0
    flat_int = lambda f: ang(sp.integrate(sp.integrate(sp.expand(f * r ** 2), (r, 0, 1 - t)), (t, 0, 1))
                             + sp.integrate(sp.integrate(sp.expand(f * r ** 2), (r, 0, 1 + t)), (t, -1, 0)))
    V4g = flat_int(s4)
    V0 = 2 * sp.pi / 3
    out = dict(V2=sp.simplify(V2 / V0), boundary=sp.simplify(V4b / V0), corner=sp.simplify(V4c / V0),
               jacobian=sp.simplify(V4g / V0))
    out['total4'] = sp.simplify(out['boundary'] + out['corner'] + out['jacobian'])
    if verbose:
        out['e2p'] = e2p
        out['e4p'] = e4p
        out['e2q'] = e2q
        out['s4'] = s4
    return out


def random_traceless(rng, lo=-5, hi=5):
    """Random symmetric traceless 3x3 matrix with small rational entries."""
    m = sp.Matrix([[sp.Rational(rng.randint(lo, hi), rng.randint(1, 3)) for _ in range(3)] for _ in range(3)])
    m = (m + m.T) / 2
    return (m - sp.eye(3) * m.trace() / 3).tolist()


def EB_invariants(C):
    """E^2 = E_ij E_ij, B^2 = B_ij B_ij, EB = E_ij B_ij in the frame of C."""
    Em, Bm = EB_of(C)
    E2 = sum(x ** 2 for x in Em)
    B2 = sum(x ** 2 for x in Bm)
    EB = sum(Em[i, j] * Bm[i, j] for i in range(3) for j in range(3))
    return E2, B2, EB
