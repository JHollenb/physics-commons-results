"""2-jets of the metric pieces at contour x angle nodes (M = 1).

Radial dependence through the Zerilli function Z(r) is carried symbolically by (Z0, Z1) = (Z, Z'); the total radial
derivative D_r uses Z'' from the Zerilli equation, so every jet is exact given (Z, Z') at the node.
Time and azimuth enter as exp(i kt t + i kph phi); the quasinormal mode h has kt = -omega, kph = m and its
(t, phi)-reflected partner h~ has kt = +omega, kph = -m and H1 -> -H1."""
import numpy as np
import sympy as sp

r, th, Z0, Z1, w, m = sp.symbols('r theta Z0 Z1 w m')
f = 1 - 2/r
LAM = sp.Integer(2)   # (l-1)(l+2)/2 at l = 2
VZ = f*(2*LAM**2*(LAM + 1)*r**3 + 6*LAM**2*r**2 + 18*LAM*r + 18)/(r**3*(LAM*r + 3)**2)
Z2 = (-(2/r**2)*f*Z1 - (w**2 - VZ)*Z0)/f**2


def Dr(e):
    return sp.diff(e, r) + Z1*sp.diff(e, Z0) + Z2*sp.diff(e, Z1)


def angular(mm):
    return {2: sp.sin(th)**2, 1: sp.sin(th)*sp.cos(th), 0: 3*sp.cos(th)**2 - 1}[abs(mm)]


def rw_polar(mm, reflect=False):
    """Regge-Wheeler-gauge polar l = 2 metric from the Zerilli function (e^{-i w t} convention)."""
    L = LAM
    K = (L*(L + 1)*r**2 + 3*L*r + 6)/(r**2*(L*r + 3))*Z0 + f*Z1
    H1 = -sp.I*w*((L*r**2 - 3*L*r - 3)/((r - 2)*(L*r + 3))*Z0 + r*Z1)
    H0 = (L*r*(r - 2) - w**2*r**4 + (r - 3))/((r - 2)*(L*r + 3))*K + ((L + 1) - w**2*r**3)/(sp.I*w*r*(L*r + 3))*H1
    H2 = H0
    P = angular(mm)
    s1 = -1 if reflect else 1
    F = sp.zeros(4, 4)
    F[0, 0] = f*H0*P
    F[0, 1] = F[1, 0] = s1*H1*P
    F[1, 1] = H2*P/f
    F[2, 2] = r**2*K*P
    F[3, 3] = r**2*sp.sin(th)**2*K*P
    return F, dict(K=K, H1=H1, H0=H0)


def schwarzschild():
    return sp.diag(-f, 1/f, r**2, r**2*sp.sin(th)**2)


def tphi(expr):
    F = sp.zeros(4, 4)
    F[0, 3] = F[3, 0] = expr
    return F


def gauge_polar(mm, kt, kph):
    """L_xi g0 for xi_mu = X_mu e^{i kt t + i kph phi}, X = (Z, Z'/r, r Z dP, i kph r Z P) with P = angular(mm)."""
    P = angular(mm)
    X = [Z0*P, (Z1 + Z0/r)*P, r*Z0*sp.diff(P, th), sp.I*kph*r*Z0*P]
    g0 = schwarzschild()
    gi = g0.inv()
    coords = [None, r, th, None]
    k = [sp.I*kt, None, None, sp.I*kph]

    def d(e, a):
        if a == 0 or a == 3:
            return k[a]*e
        if a == 1:
            return Dr(e)
        return sp.diff(e, th)
    # proper Christoffels of g0
    X4 = [sp.Symbol('t'), r, th, sp.Symbol('phi')]
    Gam = [[[sp.simplify(sum(gi[a, dd]*(sp.diff(g0[dd, b], X4[c]) + sp.diff(g0[dd, c], X4[b]) - sp.diff(g0[b, c], X4[dd]))
                             for dd in range(4))/2) for c in range(4)] for b in range(4)] for a in range(4)]
    F = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            F[a, b] = d(X[b], a) + d(X[a], b) - 2*sum(Gam[l][a][b]*X[l] for l in range(4))
    return F


def jets(F, args=(r, th, Z0, Z1, w, m)):
    """Return a callable (r, th, Z0, Z1, w, m, kt, kph) -> (val, d1, d2) arrays of shape (N,4,4), (N,4,4,4), (N,4,4,4,4)."""
    comps = {}
    for a in range(4):
        for b in range(a, 4):
            e = F[a, b]
            if e == 0:
                continue
            er = Dr(e)
            eth = sp.diff(e, th)
            comps[(a, b)] = [sp.lambdify(args, x, 'numpy') for x in (e, er, eth, Dr(er), sp.diff(er, th), sp.diff(eth, th))]

    def ev(rv, thv, z0, z1, wv, mv, kt, kph):
        N = len(rv)
        val = np.zeros((N, 4, 4), complex); d1 = np.zeros((N, 4, 4, 4), complex); d2 = np.zeros((N, 4, 4, 4, 4), complex)
        it, ip = 1j*kt, 1j*kph
        for (a, b), fs in comps.items():
            v, vr, vth, vrr, vrth, vthth = [np.broadcast_to(np.asarray(fn(rv, thv, z0, z1, wv, mv), complex), (N,)) for fn in fs]
            D1 = [it*v, vr, vth, ip*v]
            D2 = np.empty((4, 4, N), complex)
            D2[1, 1], D2[1, 2], D2[2, 2] = vrr, vrth, vthth
            D2[0, 0], D2[3, 3], D2[0, 3] = it*it*v, ip*ip*v, it*ip*v
            D2[0, 1], D2[0, 2], D2[1, 3], D2[2, 3] = it*vr, it*vth, ip*vr, ip*vth
            for x in range(4):
                for y in range(x):
                    D2[x, y] = D2[y, x]
            for (p, q) in {(a, b), (b, a)}:
                val[:, p, q] = v
                for x in range(4):
                    d1[:, x, p, q] = D1[x]
                    for y in range(4):
                        d2[:, x, y, p, q] = D2[x, y]
        return val, d1, d2
    return ev
