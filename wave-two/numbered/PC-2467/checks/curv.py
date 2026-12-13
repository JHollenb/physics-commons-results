"""Minimal curvature engine: Riemann, Weyl, I = C.C, J = C.*C from a sympy metric.

Independent of the project's gravity_response_ladder.py. Symbolic metric derivatives,
numeric (float / mpmath) evaluation at a point, so Kerr stays cheap on a laptop.
"""
import itertools as it
import numpy as np
import sympy as sp

R4 = range(4)


def levi(a, b, c, d):
    return sp.LeviCivita(a, b, c, d)


EPS = np.zeros((4, 4, 4, 4))
for p in it.permutations(range(4)):
    EPS[p] = float(levi(*p))


def derivs(g, X):
    dg = [[[sp.diff(g[a, b], X[c]) for c in R4] for b in R4] for a in R4]
    ddg = [[[[sp.diff(dg[a][b][c], X[d]) for d in R4] for c in R4] for b in R4] for a in R4]
    return dg, ddg


def numeric_tensors(g, X, point, cache=None):
    """Return g, Riemann R_abcd (all lower), at a numeric point (dict X->value)."""
    if cache is None:
        cache = derivs(g, X)
    dg, ddg = cache
    sub = dict(zip(X, point))
    G = np.array([[float(g[a, b].subs(sub)) for b in R4] for a in R4])
    D = np.array([[[float(dg[a][b][c].subs(sub)) for c in R4] for b in R4] for a in R4])
    DD = np.array([[[[float(ddg[a][b][c][d].subs(sub)) for d in R4] for c in R4] for b in R4] for a in R4])
    Gi = np.linalg.inv(G)
    # Christoffel of first kind  Gam_{a b c} = 1/2 (g_ab,c + g_ac,b - g_bc,a)
    G1 = 0.5 * (np.einsum('abc->abc', D) + np.einsum('acb->abc', D) - np.einsum('bca->abc', D))
    Gam = np.einsum('ae,ebc->abc', Gi, G1)  # Gam^a_bc
    # R_abcd = 1/2(g_ad,bc + g_bc,ad - g_ac,bd - g_bd,ac) + g_ef(Gam^e_bc Gam^f_ad - Gam^e_bd Gam^f_ac)
    R = 0.5 * (np.einsum('adbc->abcd', DD) + np.einsum('bcad->abcd', DD)
               - np.einsum('acbd->abcd', DD) - np.einsum('bdac->abcd', DD))
    R += np.einsum('ef,ebc,fad->abcd', G, Gam, Gam) - np.einsum('ef,ebd,fac->abcd', G, Gam, Gam)
    return G, R


def weyl(G, R):
    Gi = np.linalg.inv(G)
    Ric = np.einsum('ac,abcd->bd', Gi, R)
    Rs = np.einsum('bd,bd->', Gi, Ric)
    g = G
    C = (R
         - 0.5 * (np.einsum('ac,bd->abcd', g, Ric) - np.einsum('ad,bc->abcd', g, Ric)
                  - np.einsum('bc,ad->abcd', g, Ric) + np.einsum('bd,ac->abcd', g, Ric))
         + Rs / 6.0 * (np.einsum('ac,bd->abcd', g, g) - np.einsum('ad,bc->abcd', g, g)))
    return C, Ric, Rs


def invariants(G, C):
    Gi = np.linalg.inv(G)
    sq = np.sqrt(abs(np.linalg.det(G)))
    Cu = np.einsum('ae,bf,cg,dh,efgh->abcd', Gi, Gi, Gi, Gi, C)
    I = np.einsum('abcd,abcd->', C, Cu)
    # *C_abcd = 1/2 eps_ab^{ef} C_efcd , eps_abef = sq * [abef]
    epsl = sq * EPS
    Cmix = np.einsum('ae,bf,efcd->abcd', Gi, Gi, C)  # C^{ef}_{cd}
    Cd = 0.5 * np.einsum('abef,efcd->abcd', epsl, Cmix)
    J = np.einsum('abcd,abcd->', Cd, Cu)
    return I, J


def IJ_at(g, X, point, cache=None):
    G, R = numeric_tensors(g, X, point, cache)
    C, Ric, Rs = weyl(G, R)
    I, J = invariants(G, C)
    return I, J, Rs, np.abs(C).max(), Ric
