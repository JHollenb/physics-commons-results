"""Kerr metric modes, reflected adjoints, and quasinormal contours."""

from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.polynomial import polyval, polyder
import qnm
from qnm.radial import D_coeffs, sing_pt_char_exps
from scipy.special import eval_jacobi, gammaln
import sympy as sp

ARCHIVE = Path(__file__).resolve().parents[1]/'results'/'2026-12-01-c220'/'code'
sys.path.insert(0, str(ARCHIVE))
from jet import E, Geometry
from modes import gl_panels

R, TH, A = sp.symbols('r th a', real=True)
W, SEP = sp.symbols('w separation')
M = 2
SIN, COS = sp.sin(TH), sp.cos(TH)
GAMMA, GBAR = R+sp.I*A*COS, R-sp.I*A*COS
SIGMA, DELTA = R**2+(A*COS)**2, R**2-2*R+A**2
I = sp.I
COORDINATE_COMPONENTS = [(i, j) for i in range(4) for j in range(i, 4)]
DIFFERENTIATION_ORDERS = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))


def operator_jets(operator, variable):
    p, q = operator
    return (p, q, p.diff(variable), q.diff(variable), p.diff(variable, 2), q.diff(variable, 2))


@lru_cache(maxsize=2)
def mode_differentials(m=M):
    """First- and second-order coefficients for the s=-2 separated equations."""
    k = (R**2+A*A)*W-A*m
    radial = (sp.diff(DELTA, R)/DELTA,
              -((k*k+4*I*(R-1)*k)/DELTA-8*I*W*R-SEP-A*A*W*W+2*A*m*W)/DELTA)
    angular = (-COS/SIN, (m-2*COS)**2/SIN**2-A*A*W*W*COS**2-4*A*W*COS+2-SEP)
    return (sp.lambdify((R, A, W, SEP), operator_jets(radial, R), 'numpy', cse=True),
            sp.lambdify((TH, A, W, SEP), operator_jets(angular, TH), 'numpy', cse=True))


def extend_jet(value, first, ode):
    p, q, dp, dq, ddp, ddq = ode
    second = p*first+q*value
    third = p*second+(dp+q)*first+dq*value
    fourth = p*third+(2*dp+q)*second+(ddp+2*dq)*first+ddq*value
    return value, first, second, third, fourth


def kerr_matrix():
    matrix = sp.zeros(4)
    matrix[0, 0] = 2*R/SIGMA-1
    matrix[0, 3] = matrix[3, 0] = -2*A*R*SIN**2/SIGMA
    matrix[1, 1] = SIGMA/DELTA
    matrix[2, 2] = SIGMA
    matrix[3, 3] = (R**2+A*A+2*R*A*A*SIN**2/SIGMA)*SIN**2
    return matrix


def tensor_coefficients(matrix, derivative_r, derivative_theta):
    entries = [matrix[i, j] for i, j in COORDINATE_COMPONENTS]
    dr, dth = [derivative_r(h) for h in entries], [derivative_theta(h) for h in entries]
    return entries+dr+dth+[derivative_r(h) for h in dr]+[derivative_theta(h) for h in dr]+[
        derivative_theta(h) for h in dth]


@lru_cache(maxsize=1)
def background_evaluator():
    coefficients = tensor_coefficients(kerr_matrix(), lambda v: v.diff(R), lambda v: v.diff(TH))
    return sp.lambdify((R, TH, A), coefficients, 'numpy', cse=True)


@lru_cache(maxsize=2)
def hertz_evaluator(m=M):
    """Coordinate coefficients of the ingoing radiation-gauge adjoint map."""
    radial = sp.symbols('f0:5')
    angular = sp.symbols('s0:5')
    f, df, ddf = radial[:3]
    s, ds, dds = angular[:3]
    l = sp.Matrix([-1, SIGMA/DELTA, 0, A*SIN**2])
    screen = sp.Matrix([-I*A*SIN, 0, SIGMA, I*(R**2+A*A)*SIN])/(sp.sqrt(2)*GAMMA)
    q = A*W*SIN-m/SIN
    l1, l2 = q+COS/SIN, q+2*COS/SIN
    d0 = -I*((R**2+A*A)*W-A*m)/DELTA
    df0, ls = df+d0*f, ds+l2*s
    ll = -f*(dds+l2*ds+l2.diff(TH)*s+(l1-2*I*A*SIN/GBAR)*ls)/(4*GAMMA**2)
    mm = -s*(ddf+d0*df+d0.diff(R)*f+(d0-2/GBAR)*df0)/2
    lm = (df0*ls+2*A*A*SIN*COS/SIGMA*df0*s-2*R/SIGMA*f*ls)/(2*sp.sqrt(2)*GAMMA)
    matrix = ll*l*l.T+mm*screen*screen.T+lm*(l*screen.T+screen*l.T)

    def total_derivative(v, coordinate, jets):
        return v.diff(coordinate)+sum(v.diff(x)*dx for x, dx in zip(jets[:-1], jets[1:]))

    coefficients = tensor_coefficients(matrix, lambda v: total_derivative(v, R, radial),
                                       lambda v: total_derivative(v, TH, angular))
    return sp.lambdify((R, TH, A, W, *radial, *angular), coefficients, 'numpy', cse=True)


def spatial_jet(evaluator, radii, angles, *parameters):
    arrays = evaluator(radii, angles, *parameters)
    flat = np.stack(np.broadcast_arrays(*arrays, radii)[:-1], axis=-1).reshape(-1, 6, 10)
    jet = np.empty((len(flat), 6, 4, 4), dtype=flat.dtype)
    for k, (i, j) in enumerate(COORDINATE_COMPONENTS):
        jet[:, :, i, j] = jet[:, :, j, i] = flat[:, :, k]
    return jet


def spacetime_jet(spatial, frequency=0j, m=0):
    value, dr, dth, drr, drth, dthth = spatial.transpose(1, 0, 2, 3)
    q_t, q_phi = -1j*frequency, 1j*m
    d1 = np.stack([q_t*value, dr, dth, q_phi*value], axis=1)
    d2 = np.stack([
        np.stack([q_t*q_t*value, q_t*dr, q_t*dth, q_t*q_phi*value], axis=1),
        np.stack([q_t*dr, drr, drth, q_phi*dr], axis=1),
        np.stack([q_t*dth, drth, dthth, q_phi*dth], axis=1),
        np.stack([q_t*q_phi*value, q_phi*dr, q_phi*dth, q_phi*q_phi*value], axis=1),
    ], axis=1)
    return value, d1, d2


def kerr_jet(r, theta, a):
    return spacetime_jet(spatial_jet(background_evaluator(), r, theta, a))


def mode_reflection(spatial):
    """Pull back the metric by (t, phi) -> (-t, -phi)."""
    signs = np.array([-1, 1, 1, -1])
    return spatial*signs[:, None]*signs[None, :]


class KerrSectoralMode:
    """A spin-weight -2 GR pole with l=m and m equal to 2 or 4."""

    def __init__(self, spin, terms=1200, *, overtone=0, m=M):
        if m not in (2, 4):
            raise ValueError("The implemented sectoral modes have m=2 or m=4")
        self.spin = spin
        self.m = m
        self.r_plus = 1+np.sqrt(1-spin*spin)
        self.r_minus = 2-self.r_plus
        sequence = qnm.modes_cache(s=-2, l=m, m=m, n=overtone)
        self.omega, self.separation, self.mixing = sequence(a=spin)
        ell = m+np.arange(len(self.mixing))
        log_factorial_ratio = (gammaln(ell+m+1)-gammaln(ell+3)) + (gammaln(ell-m+1)-gammaln(ell-1))
        self.angular_weights = self.mixing*np.sqrt((2*ell+1)/(4*np.pi))*np.exp(.5*log_factorial_ratio)
        self.zeta, self.xi, _ = sing_pt_char_exps(self.omega, spin, -2, m)
        self.outer_power = 3+2*self.zeta-self.xi
        d0, d1, d2, d3, d4 = D_coeffs(self.omega, spin, -2, m, self.separation)
        n = np.arange(2*terms+1)
        alpha = n*n+(d0+1)*n+d0
        beta = -2*n*n+(d1+2)*n+d3
        gamma = n*n+(d2-3)*n+d4-d2+2
        ratio = np.zeros(n.shape, complex)
        for k in range(len(ratio)-1, 0, -1):
            ratio[k-1] = -gamma[k]/(beta[k]+alpha[k]*ratio[k])
        self.cf_error = abs(beta[0]+alpha[0]*ratio[0])
        self.coeff = np.concatenate(([1+0j], np.cumprod(ratio[:terms-1])))
        self.coeff_deriv = polyder(self.coeff)

    def radial(self, r, angle=None):
        x = r-self.r_plus
        y = r-self.r_minus
        log_x = np.log(x) if angle is None else np.log(np.abs(x))+1j*angle
        z = x/y
        prefactor = np.exp(self.zeta*r+self.xi*log_x+self.outer_power*np.log(y))
        f = prefactor*polyval(z, self.coeff)
        fp = f*(self.zeta+self.xi/x+self.outer_power/y)
        fp += prefactor*polyval(z, self.coeff_deriv)*(self.r_plus-self.r_minus)/y**2
        radial, _ = mode_differentials(self.m)
        return extend_jet(f, fp, radial(r, self.spin, self.omega, self.separation))

    def angular(self, theta):
        u = np.cos(theta)
        f, fp = np.zeros_like(u, complex), np.zeros_like(u, complex)
        alpha, beta = self.m-2, self.m+2
        left, right = (1-u)/2, (1+u)/2
        prefactor = left**(alpha/2)*right**(beta/2)
        dprefactor = beta/4*left**(alpha/2)*right**(beta/2-1)
        if alpha:
            dprefactor -= alpha/4*left**(alpha/2-1)*right**(beta/2)
        for n, weight in enumerate(self.angular_weights):
            p = eval_jacobi(n, alpha, beta, u)
            dp = (n+alpha+beta+1)/2*eval_jacobi(n-1, alpha+1, beta+1, u) if n else 0
            f += weight*prefactor*p
            fp += weight*(dprefactor*p+prefactor*dp)
        _, angular = mode_differentials(self.m)
        return extend_jet(f, -np.sin(theta)*fp, angular(theta, self.spin, self.omega, self.separation))

    def spatial(self, r, theta, angle=None, parity=1):
        radial = self.radial(r, angle)
        evaluate = hertz_evaluator(self.m)
        parameters = (self.spin, self.omega, *radial)
        tensor = spatial_jet(evaluate, r, theta, *parameters, *self.angular(theta))
        mirror = spatial_jet(evaluate, r, np.pi-theta, *parameters, *self.angular(np.pi-theta))
        theta_sign = np.array([1, 1, -1, 1])
        derivative_sign = np.array([(-1)**j for _, j in DIFFERENTIATION_ORDERS])
        mirror *= derivative_sign[:, None, None]*theta_sign[:, None]*theta_sign[None, :]
        return tensor+parity*mirror

    def contour(self, radius=.22, ray_angle=np.pi/3, order=14, end=37):
        if not 0 < radius < self.r_plus-1 or not 0 < ray_angle < np.pi/2 or end <= 24:
            raise ValueError("The contour must stay inside the Leaver convergence domain")
        direction = np.exp(1j*ray_angle)
        if (self.omega*direction).imag <= 0:
            raise ValueError("The outgoing mode must decay along the integration ray")
        phase, w_loop = gl_panels(np.linspace(0, 2*np.pi, 9), order)
        arc = radius*np.exp(1j*phase)
        monodromy = np.exp(4j*np.pi*self.xi)
        distance, w_ray = gl_panels([0, .3, .8, 1.7, 3.4, 6., 11., 17., 24., end], order)
        ray = radius+direction*distance
        r = self.r_plus+np.concatenate((arc, ray))
        weight = np.concatenate((1j*arc*w_loop/(monodromy-1), direction*w_ray))
        return r, weight, np.concatenate((phase, np.angle(ray)))


# Keep the existing entry point for archived quadrupole replays.
KerrMode220 = KerrSectoralMode


def check_mode(mode):
    r = mode.r_plus+np.array([.25, .55, 1.2, 2.5, 6.0])
    theta = np.array([.45, 1.05, 1.43, 1.91, 2.48])
    tests = {}
    for parity in (1, -1):
        h = mode.spatial(r, theta, parity=parity)
        g = kerr_jet(r, theta, mode.spin)
        geo = Geometry({'': g, 'h': spacetime_jet(h, mode.omega, mode.m)}, ['h'], need=('R',))
        ric = geo.Ric[frozenset('h')]
        reference = geo.Ric[E]
        tests[str(parity)] = {
            'max_linear_ricci_over_metric': float(np.max(np.max(np.abs(ric), axis=(1, 2))
                                                       /np.max(np.abs(h[:, 0]), axis=(1, 2)))),
            'max_kerr_ricci': float(np.max(np.abs(reference))),
        }
    return tests


if __name__ == '__main__':
    import json

    mode = KerrMode220(.676)
    print(json.dumps({'omega': [mode.omega.real, mode.omega.imag], 'continued_fraction_error': mode.cf_error,
                      'ricci': check_mode(mode)}, indent=2))
