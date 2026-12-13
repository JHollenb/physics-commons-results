"""Numeric separation check: sqrt(g) J^(1)[u S_l] = r^2 sin(th) P_l(cos th) (al0 u + al1 u' + al2 u'') on Schwarzschild.
Reads al_k(r) from the jet engine at several (r, th) with unit jets (u, u', u'') and fits a Laurent polynomial in 1/r."""
import numpy as np
from numpy.polynomial import legendre as Lg
from jet import Geometry


def g0_jets(rv, thv):
    N = len(rv)
    f = 1 - 2/rv
    v = np.zeros((N, 4, 4), complex); d1 = np.zeros((N, 4, 4, 4), complex); d2 = np.zeros((N, 4, 4, 4, 4), complex)
    s, c = np.sin(thv), np.cos(thv)
    v[:, 0, 0] = -f; v[:, 1, 1] = 1/f; v[:, 2, 2] = rv**2; v[:, 3, 3] = rv**2*s**2
    fp, fpp = 2/rv**2, -4/rv**3
    d1[:, 1, 0, 0] = -fp; d1[:, 1, 1, 1] = -fp/f**2; d1[:, 1, 2, 2] = 2*rv; d1[:, 1, 3, 3] = 2*rv*s**2
    d1[:, 2, 3, 3] = rv**2*2*s*c
    d2[:, 1, 1, 0, 0] = -fpp; d2[:, 1, 1, 1, 1] = -fpp/f**2 + 2*fp**2/f**3; d2[:, 1, 1, 2, 2] = 2; d2[:, 1, 1, 3, 3] = 2*s**2
    d2[:, 1, 2, 3, 3] = d2[:, 2, 1, 3, 3] = 2*rv*2*s*c
    d2[:, 2, 2, 3, 3] = rv**2*2*(c*c - s*s)
    return v, d1, d2


def S_l(l, thv):
    # S = sin(th) d/dth P_l(cos th) and its th-derivatives (numerically exact via polynomial algebra)
    x = np.cos(thv); s = np.sin(thv)
    cP = np.zeros(l + 1); cP[l] = 1
    dP = Lg.legval(x, Lg.legder(cP)); ddP = Lg.legval(x, Lg.legder(cP, 2)); dddP = Lg.legval(x, Lg.legder(cP, 3))
    S = -s*s*dP
    # d/dth of F(x) = -s F'(x); S = -(1-x^2) P'(x) as a function of x
    Sx = 2*x*dP - (1 - x*x)*ddP
    Sxx = 2*dP + 4*x*ddP - (1 - x*x)*dddP
    Sth = -s*Sx
    Sthth = -x*Sx + s*s*Sxx
    return S, Sth, Sthth


def tphi_jets(l, rv, thv, ujet):
    N = len(rv)
    S, St, Stt = S_l(l, thv)
    u0, u1, u2 = ujet
    v = np.zeros((N, 4, 4), complex); d1 = np.zeros((N, 4, 4, 4), complex); d2 = np.zeros((N, 4, 4, 4, 4), complex)
    for p, q in ((0, 3), (3, 0)):
        v[:, p, q] = u0*S
        d1[:, 1, p, q] = u1*S; d1[:, 2, p, q] = u0*St
        d2[:, 1, 1, p, q] = u2*S; d2[:, 1, 2, p, q] = d2[:, 2, 1, p, q] = u1*St; d2[:, 2, 2, p, q] = u0*Stt
    return v, d1, d2


if __name__ == '__main__':
    import time
    t0 = time.time()
    rs = np.array([2.3, 2.9, 3.7, 4.4, 5.3, 6.1, 7.9, 9.4, 12.2, 15.7])
    ths = np.array([0.37, 0.81, 1.23, 2.05])
    R, T = np.meshgrid(rs, ths, indexing='ij'); R = R.ravel(); T = T.ravel()
    for l in (1, 3):
        cP = np.zeros(l + 1); cP[l] = 1
        al = []
        for k in range(3):
            uj = [np.zeros_like(R), np.zeros_like(R), np.zeros_like(R)]; uj[k] = np.ones_like(R)
            geo = Geometry({'': g0_jets(R, T), 'e': tphi_jets(l, R, T, uj)}, ['e'], need=('J',))
            A = geo.sqrtgJ[frozenset('e')]
            a = (A/(R**2*np.sin(T)*Lg.legval(np.cos(T), cP))).reshape(len(rs), len(ths))
            spread = np.max(np.abs(a - a[:, :1]))/np.max(np.abs(a))
            ar = a[:, 0].real
            # fit al_k(r) = sum_{j=0}^{12} c_j r^-j
            V = np.vstack([rs**(-j) for j in range(0, 12)]).T
            c = np.linalg.lstsq(V, ar, rcond=None)[0]
            al.append(c)
            print(f'l={l} k={k}: th-spread {spread:.1e}; Laurent coeffs (r^-j):',
                  {j: round(cj, 6) for j, cj in enumerate(c) if abs(cj) > 1e-6*max(1, np.max(np.abs(c)))})
    print('time', time.time() - t0)
