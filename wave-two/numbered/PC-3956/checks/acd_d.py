"""Dimension-general version of acd.py (same method), used only for the d = 5 test of the general-d formula.

C is a dict {(a,b,c,d): value} of an exact Lorentzian Weyl tensor in an orthonormal frame, eta = diag(-1,1,...,1).
Returns the relative order-lam^4 volume correction (l = 1) and its pieces. No nabla-nabla-Weyl term.
"""
from itertools import product

import sympy as sp

t, r, s, u = sp.symbols('t r s u')


def acd_volume_d(C, dim):
    Nd = range(dim)
    eta = [-1] + [1] * (dim - 1)
    n = sp.symbols(f'n1:{dim}')

    def h2(x):
        return [[sp.expand(-sp.Rational(1, 3) * sum(C[a, c, b, e] * x[c] * x[e] for c in Nd for e in Nd))
                 for b in Nd] for a in Nd]

    def h4(x):
        M = [[sum(C[a, c, b, e] * x[c] * x[e] for c in Nd for e in Nd) for b in Nd] for a in Nd]
        return [[sp.expand(sp.Rational(2, 45) * sum(M[a][g] * eta[g] * M[g][b] for g in Nd)) for b in Nd] for a in Nd]

    def world_function(A, Bp):
        D = [sp.expand(Bp[a] - A[a]) for a in Nd]
        z = [sp.expand(A[a] + s * D[a]) for a in Nd]
        H2, H4 = h2(z), h4(z)
        sig0 = sp.Rational(1, 2) * sum(eta[a] * D[a] ** 2 for a in Nd)
        sig2 = sp.integrate(sp.expand(sum(H2[a][b] * D[a] * D[b] for a in Nd for b in Nd)), (s, 0, 1)) / 2
        sig4a = sp.integrate(sp.expand(sum(H4[a][b] * D[a] * D[b] for a in Nd for b in Nd)), (s, 0, 1)) / 2
        X = sp.symbols(f'X0:{dim}')
        hX = h2(list(X))
        sub = dict(zip(X, z))
        J = []
        for a in Nd:
            t1 = sp.expand((sp.Rational(1, 2) * sum(sp.diff(hX[b][c], X[a]) * D[b] * D[c] for b in Nd for c in Nd)).subs(sub))
            t2 = sp.diff(sp.expand(sum(H2[a][b] * D[b] for b in Nd)), s)
            J.append(sp.expand(t1 - t2))
        s1, s2 = sp.symbols('s1 s2')
        zeta = []
        for a in Nd:
            F1 = sp.integrate((eta[a] * J[a]).subs(s, s2), (s2, 0, s1))
            F2 = sp.integrate(F1, (s1, 0, s))
            zeta.append(sp.expand(F2 - s * F2.subs(s, 1)))
        sig4b = sp.integrate(sp.expand(sum(J[a] * zeta[a] for a in Nd)), (s, 0, 1)) / 2
        return sp.expand(sig0), sp.expand(sig2), sp.expand(sig4a + sig4b)

    def sphere(e):
        return sp.expand(sp.rem(sp.expand(e), n[-1] ** 2 - 1 + sum(v ** 2 for v in n[:-1]), n[-1]))

    def ang(expr):
        """Integral over the unit S^(dim-2), divided by its area (sphere average)."""
        P = sp.Poly(sp.expand(expr), *n)
        tot = 0
        m = dim - 1
        for mon, co in P.terms():
            if any(k % 2 for k in mon):
                continue
            tot += co * sp.prod([sp.gamma(sp.Rational(k + 1, 2)) for k in mon]) / sp.gamma(sp.Rational(sum(mon) + m, 2))
        area = 2 * sp.pi ** sp.Rational(m, 2) / sp.gamma(sp.Rational(m, 2))
        return sp.simplify(2 * tot / area)

    def cone(sigs):
        sig0, sig2, sig4 = sigs
        e2 = sp.cancel(-sig2.subs(r, u) / u ** 2)
        e4 = sp.cancel(-(sp.Rational(1, 2) * u ** 2 * e2 ** 2 + sp.diff(sig2, r).subs(r, u) * u * e2 + sig4.subs(r, u)) / u ** 2)
        return sp.expand(e2), sp.expand(e4)

    x = [t] + [r * v for v in n]
    p = [-1] + [0] * (dim - 1)
    q = [1] + [0] * (dim - 1)
    sp_ = [sphere(e.subs(t, u - 1)) for e in world_function(p, x)]
    sq_ = [sphere(e.subs(t, 1 - u)) for e in world_function(x, q)]
    assert sp.expand(sp_[0] - (r ** 2 - u ** 2) / 2) == 0
    e2p, e4p = cone(sp_)
    e2q, e4q = cone(sq_)
    m = dim - 1
    # flat volume per unit sphere area: 2/(dim (dim-1)); boundary: int du u^(m) /m * [m e4 + m(m-1)/2 e2^2]
    V0 = sp.Rational(2, dim * (dim - 1))
    Vb = ang(sp.integrate(u ** m * (e4p + (m - 1) * e2p ** 2 / 2 + e4q + (m - 1) * e2q ** 2 / 2), (u, 0, 1)))
    V2 = ang(sp.integrate(u ** m * (e2p + e2q), (u, 0, 1)))
    a1, b1 = e2p.subs(u, 1), e2q.subs(u, 1)
    Vc = ang(-(a1 - b1) ** 2 / 4)
    H2, H4 = h2(x), h4(x)
    tr2 = sum(eta[a] * H2[a][a] for a in Nd)
    tr4 = sum(eta[a] * H4[a][a] for a in Nd)
    trsq = sum(eta[a] * H2[a][b] * eta[b] * H2[b][a] for a in Nd for b in Nd)
    assert sp.expand(tr2) == 0
    s4 = sp.expand(tr4 / 2 + tr2 ** 2 / 8 - trsq / 4)
    f = sp.expand(s4 * r ** (dim - 2))
    Vj = ang(sp.integrate(sp.integrate(f, (r, 0, 1 - t)), (t, 0, 1)) + sp.integrate(sp.integrate(f, (r, 0, 1 + t)), (t, -1, 0)))
    out = dict(V2=sp.simplify(V2 / V0), boundary=sp.simplify(Vb / V0), corner=sp.simplify(Vc / V0), jacobian=sp.simplify(Vj / V0))
    out['total4'] = sp.simplify(out['boundary'] + out['corner'] + out['jacobian'])
    return out
