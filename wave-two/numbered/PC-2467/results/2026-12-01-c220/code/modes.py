"""Schwarzschild l = 2 quasinormal mode functions on a regularizing complex contour (M = 1, r_H = 2).

Contour: a counterclockwise loop r = 2 + rho_c e^{i phi} starting and ending at r0 = 2 + rho_c, plus the steepest
ray r = r0 + e^{i alpha} s with alpha = pi/2 - arg(omega), on which e^{2 i omega r} decays without oscillating.
A bilinear integrand I(r) = (r - 2)^{2 rho} x (single valued), rho = -2 i omega, has loop monodromy
mu = exp(4 pi i rho); the analytically continued int_2^inf I dr equals [loop integral]/(mu - 1) + [ray integral].
The mode is integrated inward along the ray from s_max (stable for the outgoing solution) and then forward around
the loop (stable for the horizon-ingoing solution); the loop monodromy of Z certifies the quasinormal boundary data."""
import numpy as np
from scipy.integrate import solve_ivp

ELL = 2
LAM = (ELL - 1)*(ELL + 2)/2


def leaver_rw(ell=2, guess=0.74734336883608 - 0.17792463137787j, nmax=600):
    """Leaver continued fraction, Schwarzschild spin-2, units 2M = 1. Returns M*omega."""
    from scipy.optimize import fsolve
    eps_ = 3.0

    def cf(w):
        rho = -1j*w
        al = lambda n: n*n + (2*rho + 2)*n + 2*rho + 1
        be = lambda n: -(2*n*n + (8*rho + 2)*n + 8*rho*rho + 4*rho + ell*(ell + 1) - eps_)
        ga = lambda n: n*n + 4*rho*n + 4*rho*rho - eps_ - 1
        x = 0j
        for n in range(nmax, 0, -1):
            x = ga(n)/(be(n) - al(n)*x)
        return be(0) - al(0)*x

    sol = fsolve(lambda v: [cf(v[0] + 1j*v[1]).real, cf(v[0] + 1j*v[1]).imag], [guess.real, guess.imag], xtol=1e-14)
    return (sol[0] + 1j*sol[1])/2


def potential(r, kind):
    f = 1 - 2/r
    if kind == 'zerilli':
        L = LAM
        return f*(2*L*L*(L + 1)*r**3 + 6*L*L*r**2 + 18*L*r + 18)/(r**3*(L*r + 3)**2)
    if kind == 'rw':
        return f*(ELL*(ELL + 1)/r**2 - 6/r**3)
    raise ValueError(kind)


def rhs_r(r, Z, dZ, w, kind):
    f = 1 - 2/r
    fp = 2/r**2
    return (-fp*f*dZ - (w*w - potential(r, kind))*Z)/(f*f)


def gl_panels(edges, n):
    x, wt = np.polynomial.legendre.leggauss(n)
    pts, wts = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        pts.append((b - a)/2*x + (a + b)/2); wts.append((b - a)/2*wt)
    return np.concatenate(pts), np.concatenate(wts)


class Contour:
    def __init__(self, w, kind='zerilli', rho_c=0.5, smax=60.0, n_loop=24, n_ray=24, loop_panels=6,
                 ray_edges=(0, 1, 3, 6, 10, 16, 24, 34, 46, 60), rtol=1e-13):
        self.w, self.kind = w, kind
        self.rho = -2j*w
        self.mu = np.exp(4j*np.pi*self.rho)
        self.r0 = 2 + rho_c
        self.alpha = np.pi/2 - np.angle(w)
        ea = np.exp(1j*self.alpha)
        # ray nodes
        s, ws = gl_panels(np.array(ray_edges, float), n_ray)
        self.ray_r = self.r0 + ea*s
        self.ray_dr = ea*ws
        # integrate inward along the ray from smax
        rs = lambda s_: self.r0 + ea*s_

        def fray(s_, y):
            r = rs(s_)
            return [ea*y[1], ea*rhs_r(r, y[0], y[1], w, kind)]
        r_end = rs(smax)
        f_end = 1 - 2/r_end
        y0 = [1.0 + 0j, 1j*w/f_end]
        order = np.argsort(-s)
        sol = solve_ivp(fray, (smax, 0.0), y0, method='DOP853', t_eval=np.concatenate([s[order], [0.0]]),
                        rtol=rtol, atol=1e-300)
        assert sol.success
        Zr = np.empty(len(s), complex); dZr = np.empty(len(s), complex)
        Zr[order] = sol.y[0][:-1]; dZr[order] = sol.y[1][:-1]
        Z0, dZ0 = sol.y[0][-1], sol.y[1][-1]
        nrm = Z0
        self.ray_Z, self.ray_dZ = Zr/nrm, dZr/nrm
        self.Z_r0, self.dZ_r0 = Z0/nrm, dZ0/nrm
        # loop
        ph, wph = gl_panels(np.linspace(0, 2*np.pi, loop_panels + 1), n_loop)
        rl = lambda p: 2 + rho_c*np.exp(1j*p)
        drl = lambda p: 1j*rho_c*np.exp(1j*p)

        def floop(p, y):
            r = rl(p); d = drl(p)
            return [d*y[1], d*rhs_r(r, y[0], y[1], w, kind)]
        sol = solve_ivp(floop, (0.0, 2*np.pi), [self.Z_r0, self.dZ_r0], method='DOP853',
                        t_eval=np.concatenate([ph, [2*np.pi]]), rtol=rtol, atol=1e-300)
        assert sol.success
        self.loop_r = rl(ph)
        self.loop_dr = drl(ph)*wph
        self.loop_Z, self.loop_dZ = sol.y[0][:-1], sol.y[1][:-1]
        self.monodromy = (sol.y[0][-1]/self.Z_r0, sol.y[1][-1]/self.dZ_r0)
        self.monodromy_expected = np.exp(2j*np.pi*self.rho)

    def nodes(self):
        """r, Z, Z', complex weight (regularization included)."""
        r = np.concatenate([self.loop_r, self.ray_r])
        Z = np.concatenate([self.loop_Z, self.ray_Z])
        dZ = np.concatenate([self.loop_dZ, self.ray_dZ])
        wt = np.concatenate([self.loop_dr/(self.mu - 1), self.ray_dr])
        return r, Z, dZ, wt


def rw_moment(p, w, **kw):
    """r_H e_p for the axial RW mode: delta omega = alpha e_p for delta V = f alpha (r_H/r)^p / r_H^2, in r_H = 1 units.
    In M = 1 units: r_H delta omega = (alpha/r_H^2 ... ) -> e_p(r_H=1) = int r^-p Psi^2 dr/(2 w_H int Psi^2 dr*) with r -> r/2."""
    c = Contour(w, kind='rw', **kw)
    r, Z, dZ, wt = c.nodes()
    f = 1 - 2/r
    x = 2/r
    # in r_H = 1 units: r_H = 2M = 2 here; dr_H = dr/2; omega_H = 2 w; integrals scale out consistently
    num = np.sum(wt*x**p*Z*Z)/2          # int (r_H/r)^p Psi^2 d(r/r_H)
    den = 2*(2*w)*np.sum(wt*Z*Z/f)/2     # 2 omega_H int Psi^2 d(r*/r_H)
    return num/den, c


if __name__ == '__main__':
    import time, json
    t0 = time.time()
    w = leaver_rw()
    print('Leaver M omega =', w)
    for p, ref in ((24, -0.00256389076 + 0.00189196642j), (10, 0.003685314 + 0.006524445j)):
        e, c = rw_moment(p, w)
        print(f'p={p}: r_H e_p = {e:.12f}  ref {ref}  rel {abs(e - ref)/abs(ref):.2e}')
    print('monodromy', c.monodromy, 'expected', c.monodromy_expected, 'mu', c.mu)
    cz = Contour(w, kind='zerilli')
    print('zerilli monodromy rel err', abs(cz.monodromy[0]/cz.monodromy_expected - 1), abs(cz.monodromy[1]/cz.monodromy_expected - 1))
    print('time', time.time() - t0)
