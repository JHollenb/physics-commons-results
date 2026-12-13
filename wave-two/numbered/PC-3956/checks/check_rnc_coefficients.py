"""Check the Riemann-normal-coordinate (RNC) metric expansion through quartic order (paper Eq. 2.3).

We do not assume the coefficients. We take a generic polynomial Lorentzian metric in 3 dimensions,
build its exponential map at the origin as a power series (geodesic equation solved order by order),
pull the metric back to normal coordinates, and fit the expansion

  g_ab(y) = eta_ab + a2 R_acbd y^c y^d + a3 (nabla_e R_acbd) y^e y^c y^d
            + y^c y^d y^e y^f [ a4 R_acgd R^g_ebf + b4 nabla_c nabla_d R_aebf ] + O(y^5)

with unknown a2, a3, a4, b4. The linear system is over-determined (all components and monomials);
we report its unique solution and the residual. Expected: a2=-1/3, a3=-1/6, a4=2/45, b4=-1/20.
Curvature convention (MTW): R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb,
which gives positive sectional curvature on a round sphere. The coefficients do not depend on dimension or
signature (the derivation is the same formal power series), so a 3D Lorentzian test is representative.
"""
import random
import time
from itertools import product

import sympy as sp

t0 = time.time()
N = 3
eta = sp.diag(-1, 1, 1)
x = sp.symbols('x0:3')
y = sp.symbols('y0:3')
rng = random.Random(7)


def trunc(e, deg, vars_):
    """Drop monomials of total degree > deg in vars_."""
    e = sp.expand(e)
    if e == 0:
        return e
    P = sp.Poly(e, *vars_)
    return sum((c * sp.prod([v ** k for v, k in zip(vars_, m)]) for m, c in P.terms() if sum(m) <= deg),
               sp.Integer(0))


# generic metric: eta + random symmetric polynomial perturbation, one random monomial of each degree 1..4 per component
monos = [sp.prod([x[i] ** k for i, k in enumerate(m)]) for m in product(range(5), repeat=3) if 1 <= sum(m) <= 4]
h = sp.zeros(N)
for a in range(N):
    for b in range(a, N):
        e = sum(sp.Rational(rng.choice([-3, -2, -1, 1, 2, 3]), rng.randint(2, 5)) * rng.choice([m for m in monos if sp.Poly(m, *x).total_degree() == dg])
                for dg in (1, 2, 3, 4))
        h[a, b] = h[b, a] = e
g = eta + h
# inverse metric as a truncated Neumann series (degree <= 4 suffices)
etai = eta.inv()
gi = etai
term = etai
for _ in range(4):
    term = sp.Matrix(N, N, lambda i, j: trunc(-(term * h * etai)[i, j], 4, x))
    gi = gi + term
gi = gi.applyfunc(lambda e: trunc(e, 4, x))
Gam = [[[trunc(sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
                   for d in range(N)) / 2, 3, x) for c in range(N)] for b in range(N)] for a in range(N)]
print('metric and Christoffels built', round(time.time() - t0, 1), 's', flush=True)

# exponential map. x(lam; y) = x(1; lam*y), so the Taylor coefficient c_k(y) of lam^k is homogeneous of
# degree k in y and we can work at lam = 1 and truncate by degree in y. From x'' = -Gamma(x) x' x':
# k (k-1) c_k = degree-k part of [-Gamma(X) V V], with X = sum_j c_j, V = sum_j j c_j.


def compose_with(e, X, deg):
    """Polynomial e(x) evaluated at x = X(y), truncated at degree deg in y."""
    P = sp.Poly(e, *x)
    pw = {}

    def xp(i, k):
        if k == 0:
            return sp.Integer(1)
        if (i, k) not in pw:
            pw[i, k] = trunc(xp(i, k - 1) * X[i], deg, y)
        return pw[i, k]
    out = 0
    for m, co in P.terms():
        term = sp.sympify(co)
        for i, k in enumerate(m):
            term = trunc(term * xp(i, k), deg, y)
        out += term
    return sp.expand(out)


c = {1: list(y)}
for k in range(2, 6):
    X = [sum(c[j][a] for j in c) for a in range(N)]
    V = [sum(j * c[j][a] for j in c) for a in range(N)]
    GX = [[[compose_with(Gam[a][b][d], X, k - 2) if Gam[a][b][d] != 0 else 0 for d in range(N)]
           for b in range(N)] for a in range(N)]
    new = []
    for a in range(N):
        rhs = -sum(trunc(GX[a][b][d] * V[b] * V[d], k, y) for b in range(N) for d in range(N))
        P = sp.Poly(sp.expand(rhs), *y) if rhs != 0 else None
        rk = sum((co * sp.prod([v ** e for v, e in zip(y, m)]) for m, co in P.terms() if sum(m) == k),
                 sp.Integer(0)) if P else 0
        new.append(sp.expand(rk / (k * (k - 1))))
    c[k] = new
xy = [sum(c[j][a] for j in c) for a in range(N)]  # x(y) through degree 5 in y
print('exponential map built', round(time.time() - t0, 1), 's', flush=True)

# pull back: g_RNC_ij(y) = dx^a/dy^i dx^b/dy^j g_ab(x(y)), truncated at degree 4
J = [[sp.diff(xy[a], y[i]) for i in range(N)] for a in range(N)]
powcache = {}


def xpow(i, k):
    """(x^i(y))^k truncated at degree 4 in y."""
    if k == 0:
        return sp.Integer(1)
    if (i, k) not in powcache:
        powcache[i, k] = trunc(xpow(i, k - 1) * xy[i], 4, y)
    return powcache[i, k]


def compose(e):
    P = sp.Poly(e, *x)
    out = 0
    for m, co in P.terms():
        term = sp.sympify(co)
        for i, k in enumerate(m):
            term = trunc(term * xpow(i, k), 4, y)
        out += term
    return sp.expand(out)


gx = [[compose(g[a, b]) for b in range(N)] for a in range(N)]
gR = [[trunc(sum(J[a][i] * J[b][j] * gx[a][b] for a in range(N) for b in range(N)), 4, y)
       for j in range(N)] for i in range(N)]
print('RNC metric built', round(time.time() - t0, 1), 's', flush=True)

# curvature tensors at the origin, from the original metric
Gfull = [[[sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
               for d in range(N)) / 2 for c in range(N)] for b in range(N)] for a in range(N)]
Gfull = [[[trunc(Gfull[a][b][c], 3, x) for c in range(N)] for b in range(N)] for a in range(N)]
Rup = {}
for a, b, cc, d in product(range(N), repeat=4):
    Rup[a, b, cc, d] = trunc(sp.diff(Gfull[a][d][b], x[cc]) - sp.diff(Gfull[a][cc][b], x[d])
                             + sum(Gfull[a][cc][e] * Gfull[e][d][b] - Gfull[a][d][e] * Gfull[e][cc][b]
                                   for e in range(N)), 2, x)
gt = g.applyfunc(lambda e: trunc(e, 2, x))
Rl = {(a, b, cc, d): trunc(sum(gt[a, p] * Rup[p, b, cc, d] for p in range(N)), 2, x)
      for a, b, cc, d in product(range(N), repeat=4)}


def cov(T, rank):
    """Covariant derivative (index first) of a lower-index tensor field given as dict."""
    out = {}
    for idx in product(range(N), repeat=rank + 1):
        e, rest = idx[0], idx[1:]
        v = sp.diff(T[rest], x[e])
        for k in range(rank):
            for p in range(N):
                G = Gfull[p][e][rest[k]]
                if G != 0:
                    rr = list(rest)
                    rr[k] = p
                    v -= G * T[tuple(rr)]
        out[idx] = trunc(v, 1, x)
    return out


dR = cov(Rl, 4)
ddR = cov(dR, 5)
o = {x[i]: 0 for i in range(N)}
R0 = {k: v.subs(o) for k, v in Rl.items()}
dR0 = {k: v.subs(o) for k, v in dR.items()}
ddR0 = {k: v.subs(o) for k, v in ddR.items()}
print('curvature at origin', round(time.time() - t0, 1), 's', flush=True)

a2, a3, a4, b4 = sp.symbols('a2 a3 a4 b4')
I = range(N)
resid = []
by_degree = {}
for i, j in product(I, repeat=2):
    T2 = sum(R0[i, cc, j, d] * y[cc] * y[d] for cc in I for d in I)
    T3 = sum(dR0[e, i, cc, j, d] * y[e] * y[cc] * y[d] for e in I for cc in I for d in I)
    M = lambda p, q: sum(R0[p, cc, q, d] * y[cc] * y[d] for cc in I for d in I)
    T4a = sum(M(i, gg) * etai[gg, gg] * M(gg, j) for gg in I)
    T4b = sum(ddR0[cc, d, i, e, j, f] * y[cc] * y[d] * y[e] * y[f] for cc, d, e, f in product(I, repeat=4))
    model = eta[i, j] + a2 * T2 + a3 * T3 + a4 * T4a + b4 * T4b
    diff = sp.expand(gR[i][j] - model)
    for m, co in sp.Poly(diff, *y).terms():
        by_degree.setdefault(sum(m), []).append(co)
        resid.append(co)
for dg in sorted(by_degree):
    print('degree', dg, 'in y:', len(by_degree[dg]), 'equations, solution', sp.solve(by_degree[dg], [a2, a3, a4, b4], dict=True))
sol = sp.solve(resid, [a2, a3, a4, b4], dict=True)
print('solution of the over-determined system:', sol)
assert len(sol) == 1
sol = sol[0]
left = [sp.simplify(e.subs(sol)) for e in resid]
print('equations:', len(resid), ' nonzero residuals after substitution:', sum(1 for e in left if e != 0))
ok = sol == {a2: sp.Rational(-1, 3), a3: sp.Rational(-1, 6), a4: sp.Rational(2, 45), b4: sp.Rational(-1, 20)}
# make sure the test is not vacuous: both quartic structures are nonzero
print('quartic structures nonzero:', any(v != 0 for v in ddR0.values()), any(v != 0 for v in R0.values()))
print('PASS' if ok and all(e == 0 for e in left) else 'FAIL', ' time', round(time.time() - t0, 1), 's')
