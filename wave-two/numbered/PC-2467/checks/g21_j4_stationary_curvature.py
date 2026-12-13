"""Solve and check the full first-order stationary metric sourced by J^4 on Kerr."""

import argparse
from functools import lru_cache
from math import factorial
import json
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial import chebyshev as cheb
from numpy.polynomial.legendre import Legendre
from scipy.special import eval_jacobi, gammaln, hyp2f1, roots_legendre
import sympy as sp

from g9_j4_kerr_multipoles import (
    A, ANGULAR_DERIVATIVE, BETA, DELTA, PI_BAR, PONTRYAGIN, PRIME, PSI_TWO,
    PSI_TWO_BAR, R, RHO, RHO_BAR, SIGMA, TAU, U, exterior_weyl,
    multipole_denominator, projected_hessian,
)
from g8_j4_stationary_response import first_law


@lru_cache(maxsize=2)
def source_evaluator(power):
    """Build the strong stationary Teukolsky source from the archived Ricci projections."""
    field = sp.Function('B')(R, U)
    fll, flm, fmm = projected_hessian(field)
    a = sp.diff(flm, R)-2*RHO_BAR*flm-ANGULAR_DERIVATIVE*sp.diff(fll, U)+PI_BAR*fll
    b = ANGULAR_DERIVATIVE*sp.diff(flm, U)+(2*PI_BAR-2*BETA)*flm-sp.diff(fmm, R)+RHO_BAR*fmm
    source = -4*power*SIGMA*(ANGULAR_DERIVATIVE*sp.diff(a, U)+(-2*BETA-4*TAU)*a
                            +sp.diff(b, R)+(-4*RHO-RHO_BAR)*b)
    phi00, phi01, phi02 = (2*power*f for f in (fll, flm, fmm))
    h_ln = (-DELTA/(2*SIGMA)*sp.diff(field, R, 2)
            -(A**2*R*(U**2-1)-A**2*U**2+R**2)/SIGMA**2*sp.diff(field, R)
            -A**2*U*(1-U**2)/SIGMA**2*sp.diff(field, U))
    box = (sp.diff(DELTA*sp.diff(field, R), R)+sp.diff((1-U**2)*sp.diff(field, U), U))/SIGMA
    phi11 = 2*power*sp.I*(PSI_TWO-PSI_TWO_BAR)*(2*h_ln+box/2)
    lam = (power-1)*PONTRYAGIN**power/12
    expr = (source, phi00, phi01, phi02, phi11, lam, sp.diff(phi01, R),
            sp.diff(phi00, U), sp.diff(lam, R), sp.diff(phi00, R))
    jets = sorted(set().union(*(e.atoms(sp.Derivative) for e in expr)), key=str)
    symbols = sp.symbols(f'b0:{len(jets)}')
    coefficients = sp.lambdify((R, U, A, *symbols),
                                [e.xreplace(dict(zip(jets, symbols))) for e in expr], 'numpy', cse=True)
    field_jets = sp.lambdify((R, U, A),
                             [sp.diff(PONTRYAGIN**(power-1), *d.variables) for d in jets],
                             'numpy', cse=True)

    def evaluate(r, u, a):
        return coefficients(r, u, a, *field_jets(r, u, a))

    return evaluate


@lru_cache(maxsize=None)
def interval_rule(order):
    nodes, weights = roots_legendre(order)
    return (1+nodes)/2, weights/2


@lru_cache(maxsize=None)
def q_quadrature(max_ell):
    # Euler's integral for the conformal Q function.  The substitution
    # t = 1 - x^2 removes the square-root endpoint weight from the rule.
    x, weights = interval_rule(96)
    t = 1-x*x
    degree = np.arange(1, max_ell+1)
    return degree, t, 2*weights[:, None]*t[:, None]**degree


def pack_complex(v):
    return np.stack((np.real(v), np.imag(v)), axis=-1).tolist()


@lru_cache(maxsize=None)
def transport_grid(order):
    z = np.cos(np.arange(order+1)*np.pi/order)
    u = np.cos((np.arange(order)+.5)*np.pi/order)
    radial_inverse = np.linalg.inv(cheb.chebvander(z, order))
    angular = cheb.chebvander(u, order-1)
    angular_inverse = np.linalg.inv(angular)
    angular_diff = angular[:, :-1]@cheb.chebder(angular_inverse, axis=0)
    return z, u, radial_inverse, angular_inverse, angular_diff


@lru_cache(maxsize=None)
def tail_matrix(order, decay):
    z, _, inverse, _, _ = transport_grid(order)
    x = (z[:, None]+1)/2
    nodes, weights = interval_rule((order+decay)//2+1)
    basis = cheb.chebvander(2*x*nodes-1, order)
    return np.einsum('ijk,j->ik', basis, weights*nodes**(decay-2))@inverse


class RicciTransport:
    """Integrate the Ricci transport on a compactified radial ray."""

    def __init__(self, solution, order, anchor=None):
        self.anchor = solution.horizon if anchor is None else anchor
        self.decay_shift = 7*(solution.power-4)
        self.order = order
        self.z, self.u, self.radial_inverse, self.angular_inverse, self.angular_diff = transport_grid(order)
        self.sin = np.sqrt(1-self.u**2)
        self.x = (self.z[:, None]+1)/2
        # The infinity row of every integrated source is zero by its falloff.
        self.r = self.anchor/np.where(self.x == 0, 1, self.x)
        self.a = solution.spin
        self.reconstruct(solution)

    def tail(self, field, decay):
        # Factoring the exterior power before integration also preserves it
        # at the small-x nodes used by the next step in the hierarchy.
        decay += self.decay_shift
        scaled = np.zeros_like(field)
        scaled[:-1] = field[:-1]/self.x[:-1]**decay
        return self.anchor*self.x**(decay-1)*(tail_matrix(self.order, decay)@scaled)

    def angular_derivative(self, field, weight=0):
        derivative = (field/self.sin**weight)@self.angular_diff.T
        return derivative*self.sin**weight-weight*self.u*field/self.sin**2

    def reconstruct(self, solution):
        a, r, u, sin = self.a, self.r, self.u, self.sin
        gamma = r+1j*a*u
        gbar = r-1j*a*u
        sigma = gamma*gbar
        d, dp = solution.horizon_polynomial(r), 2*(r-1)
        rho_bar = -1/gamma
        j = 1j*a*sin
        pi = j/(np.sqrt(2)*gbar**2)
        tau = -j/(np.sqrt(2)*sigma)
        beta = u/(2*np.sqrt(2)*gamma*sin)
        # Equatorial parity implements conjugation of the real-exterior
        # field while keeping the continued radius fixed.
        def mirror(field, spin_weight):
            return (-1)**spin_weight*field[:, ::-1]

        alpha = pi-mirror(beta, 1)
        m = -1/(2*gamma*gbar**2)
        psi2 = -1/gbar**3
        delta = -sin/(np.sqrt(2)*gamma)

        _, phi00, phi01, _, phi11, lam, phi01_r, phi00_u, lam_r, phi00_r = solution.source(r, u, a)
        q = phi00/(4*sigma**2)                # Phi22 / Delta^2
        p = -phi01/(2*gbar**2)                # Phi21 / Delta
        q_r = phi00_r/(4*sigma**2)-4*q*r/sigma
        q_u = phi00_u/(4*sigma**2)-4*q*a*a*u/sigma
        p_r = -phi01_r/(2*gbar**2)-2*p/gbar
        moment0, moment1, moment2 = (self.tail(r**k*phi00, decay=24-k) for k in range(3))
        au2 = (a*u)**2
        h_trace = -2*(r*moment2+(au2-r*r)*moment1-r*au2*moment0)/sigma
        h_trace_r = -2*(moment2-2*r*moment1-au2*moment0)/sigma-2*r*h_trace/sigma
        h_trace_u = self.angular_derivative(h_trace)
        mu_over_delta = -(moment2-2j*a*u*moment1-au2*moment0)/(2*gamma*gbar**3)
        mu_over_delta_r = phi00/(2*sigma)-mu_over_delta*(1/gamma+3/gbar)

        # All explicit horizon powers cancel before quadrature.
        rh = (-p_r/(2*sigma)+2*(m+mirror(m, 0))*p
              -(mirror(delta, 0)*q_u+(2*alpha+2*mirror(beta, 1)-mirror(tau, 1))*q))
        psi3 = 2*self.tail(sigma*gbar**6*rh, decay=20)/gbar**6  # Ricci part of Psi3 / Delta
        spi = (-psi3-p-.5*(pi+mirror(tau, 1))*(-h_trace_r/(2*sigma)+mirror(m, 0)*h_trace)
               +.5*(m-mirror(m, 0))*pi*h_trace)
        pi1 = 2*gamma/gbar*self.tail(sigma*gbar/gamma*spi, decay=22)
        c = 2*self.tail(gbar*(2*pi1-mirror(tau, 1)*h_trace), decay=18)/gbar

        rg = (delta*self.angular_derivative(p, weight=1)+(2*beta+2*mirror(pi, 1))*p
              -(2*dp-d*rho_bar)*q-d*q_r+lam_r/sigma-2*m*phi11+2*pi*mirror(p, 1))
        psi2_r = 2*self.tail(sigma*gbar**3*(
            -3*psi2*mu_over_delta+delta*self.angular_derivative(psi3, weight=1)
            +(2*beta-2*tau)*psi3+rg), decay=19)/gbar**3
        # Evaluate only beta^(1) - conjugate(alpha^(1)); the singular
        # individual frame coefficients drop out of this combination.
        beta_alpha = m*sigma*mirror(c, 1)+.5*(delta*h_trace_u+(mirror(pi, 1)-2*beta)*h_trace)
        delta_pi1 = (-mirror(c, 1)/2*(-2*pi/gbar)-.5*h_trace*delta*self.angular_derivative(pi, weight=1)
                     +(beta_alpha+mirror(pi1, 1))*pi)
        s_mu = (-(dp-d*rho_bar)*mu_over_delta-d*mu_over_delta_r+delta_pi1
                +delta*self.angular_derivative(pi1, weight=1)
                +(-mirror(alpha, 1)+beta+mirror(pi, 1))*pi1+psi2_r+2*lam)
        k = sigma*c
        kbar = mirror(k, 1)
        delta_b = (-(mirror(delta, 0)*self.angular_derivative(kbar, weight=1)+(-2*alpha-pi)*kbar)
                   +delta*self.angular_derivative(k, weight=1)+(-2*mirror(alpha, 1)+mirror(pi, 1)+2*tau)*k
                   +d*(h_trace_r+(rho_bar-mirror(rho_bar, 0))*h_trace))
        radial_source = 8*gbar*s_mu+2*delta_b/sigma
        real_metric = -self.tail((radial_source+mirror(radial_source, 0))/2, decay=18)

        self.c_coeff = self.coefficients(c/self.sin)
        self.j_coeff = self.coefficients(real_metric)
        self.trace_coeff = self.coefficients(h_trace)

    def coefficients(self, field):
        return self.radial_inverse@field@self.angular_inverse.T

    def evaluate(self, r, u):
        c, j, _ = self.evaluate_with_trace(r, u)
        return c, j

    def evaluate_with_trace(self, r, u):
        r, u = np.asarray(r), np.asarray(u)
        radial = cheb.chebvander(2*self.anchor/r-1, self.order)
        angular = cheb.chebvander(u, self.order-1).T
        c = (radial@self.c_coeff@angular)*np.sqrt(1-u*u)
        j = radial@self.j_coeff@angular
        trace = radial@self.trace_coeff@angular
        if np.isrealobj(r) and np.isrealobj(self.anchor):
            j, trace = j.real, trace.real
        return c, j, trace


class StationaryCurvature:
    def __init__(self, spin, angular_order=109, radial_order=72, max_ell=30, power=4):
        if power not in (2, 4):
            raise ValueError("This reconstruction implements the parity-even J^2 and J^4 sources")
        self.spin = spin
        self.delta = np.sqrt((1-spin)*(1+spin))
        self.horizon = 1+self.delta
        self.ell = np.arange(2, max_ell+1)
        self.k = (self.ell-1)*(self.ell+2)
        self.casimir = multipole_denominator(self.ell)
        self.wronskian = -self.delta**5*self.casimir
        self.pnorm = (self.ell+1)*(self.ell+2)/4
        log_q = (.5*np.log(np.pi)+gammaln(self.ell+1)-(self.ell+1)*np.log(2)-gammaln(self.ell+1.5))
        self.qnorm = np.exp(log_q)*(self.ell+1)*(self.ell+2)
        self.radial_nodes, self.radial_weights = interval_rule(radial_order)
        self.angular_nodes, angular_weights = roots_legendre(angular_order)
        harmonics = self.angular_harmonics(self.angular_nodes)[0]
        self.angular_projector = (angular_weights[:, None]*harmonics
                                  *((2*self.ell+1)/(2*self.casimir)))
        self.power = power
        self.source = source_evaluator(power)
        self.ricci = None

    def angular_harmonics(self, u):
        u = np.asarray(u)
        sine2 = 1-u*u
        sine = np.sqrt(sine2)
        dd, ddd, dddd = (np.stack([Legendre.basis(int(n)).deriv(k)(u) for n in self.ell], axis=-1)
                         for k in (2, 3, 4))
        factor = 4*u[..., None]*dd-sine2[..., None]*ddd
        dfactor = 4*dd+6*u[..., None]*ddd-sine2[..., None]*dddd
        return (sine2[..., None]*dd, sine[..., None]*factor,
                2*u[..., None]*factor-sine2[..., None]*dfactor)

    def horizon_polynomial(self, r):
        return (r-self.horizon)*(r-(1-self.delta))

    def angular_source(self, r):
        r = np.asarray(r)
        values = self.source(r.reshape(-1, 1), self.angular_nodes[None, :], self.spin)[0]
        result = values@self.angular_projector
        return result.reshape(r.shape+(len(self.ell),))

    def regular_mode(self, y, derivative=False):
        if derivative:
            return np.stack([np.zeros_like(y) if n == 2 else
                             self.pnorm[i]*(n+3)*eval_jacobi(n-3, 3, 3, y)/(2*self.delta)
                             for i, n in enumerate(self.ell)], axis=-1)
        return np.stack([c*eval_jacobi(n-2, 2, 2, y) for n, c in zip(self.ell, self.pnorm)], axis=-1)

    def weighted_decaying_mode(self, y, derivative=False):
        y = np.asarray(y)[..., None]
        if np.iscomplexobj(y):
            # The quadratic map keeps the hypergeometric argument inside
            # the unit disk when the contour passes to the left of r+.
            horizon = y == 1
            y = np.where(horizon, 1.25+0j, y)
            conformal = y+np.sqrt(y-1)*np.sqrt(y+1)
            degree, nodes, weights = q_quadrature(int(self.ell[-1]))
            integral = (1-nodes/conformal**2)**(-.5)@weights
            q = conformal**(-degree-1)*integral
            eigenvalue = self.ell*(self.ell+1)
            d = y*y-1
            first = self.ell*(y*q[..., 1:]-q[..., :-1])
            second = eigenvalue*d*q[..., 1:]-2*y*first
            if derivative:
                third = (eigenvalue-2)*d*first-4*y*second
                return self.delta**5*np.where(horizon, -8., third)
            return self.delta**4*np.where(horizon, 2., second)
        # Euler's hypergeometric transformation absorbs the divergent
        # horizon power into Delta^2 Q'' or Delta^3 d_r Q''.
        if derivative:
            return (-self.delta**5*self.qnorm*(self.ell+3)*y**(2-self.ell)
                    *hyp2f1((self.ell-2)/2, (self.ell-1)/2, self.ell+1.5, y**-2))
        return (self.delta**4*self.qnorm*y**(1-self.ell)
                *hyp2f1((self.ell-1)/2, self.ell/2, self.ell+1.5, y**-2))

    def exterior_rule(self, r):
        r = np.atleast_1d(r)
        t = self.radial_nodes[None, :]
        return r[:, None]/t, r[:, None]*self.radial_weights[None, :]/t**2

    @lru_cache(maxsize=1)
    def horizon_decaying_integral(self):
        r, weights = self.exterior_rule([self.horizon])
        return np.einsum('ij,ijl,ijl->l', weights, self.angular_source(r),
                         self.weighted_decaying_mode((r-1)/self.delta))

    def radial(self, r, *, extended=False, horizon_centered=False):
        r = np.atleast_1d(r)
        if np.isrealobj(r) and np.any(r < self.horizon):
            raise ValueError("This stationary solution is evaluated in the exterior")
        if np.iscomplexobj(r) and np.any(r.real <= 1):
            raise ValueError("The continued Green function requires Re(r) > 1")
        height = r-self.horizon
        compact_width = height[:, None]/r[:, None]
        compact = self.horizon/r[:, None]+compact_width*self.radial_nodes
        interior = self.horizon/compact
        interior_weights = self.horizon*compact_width*self.radial_weights/compact**2
        exterior, exterior_weights = self.exterior_rule(r)
        yin, yout = (interior-1)/self.delta, (exterior-1)/self.delta
        source_in, source_out = self.angular_source(interior), self.angular_source(exterior)
        left = np.einsum('ij,ijl,ijl->il', interior_weights, source_in,
                         self.regular_mode(yin)*self.horizon_polynomial(interior)[..., None]**2)
        if horizon_centered:
            right = self.horizon_decaying_integral()-np.einsum(
                'ij,ijl,ijl->il', interior_weights, source_in, self.weighted_decaying_mode(yin))
        else:
            right = np.einsum('ij,ijl,ijl->il', exterior_weights, source_out, self.weighted_decaying_mode(yout))

        y = (r-1)/self.delta
        d = self.horizon_polynomial(r)[:, None]
        dp = 2*(r-1)[:, None]
        u = self.regular_mode(y)
        du = self.regular_mode(y, derivative=True)
        curvature = u*right/self.wronskian
        curvature_r = du*right/self.wronskian
        at_horizon = height == 0
        away = ~at_horizon
        ya = y[away]
        curvature[away] += self.weighted_decaying_mode(ya)*left[away]/(d[away]**2*self.wronskian)
        curvature_r[away] += (self.weighted_decaying_mode(ya, derivative=True)*left[away]
                              /(d[away]**3*self.wronskian))
        if np.any(at_horizon):
            curvature_r[at_horizon] = ((self.angular_source(r[at_horizon])+(self.k-4)*curvature[at_horizon])
                                        /(3*dp[at_horizon]))

        moments = [np.einsum('ij,ijl->il', exterior_weights*(exterior-r[:, None])**n/factorial(n), source_out)
                   for n in range(4)]
        p = (d*d*curvature-d*moments[1]-dp*moments[2]-(self.k+2)*moments[3])/self.casimir
        p_r = (2*d*dp*curvature+d*d*curvature_r+d*moments[0]+self.k*moments[2])/self.casimir
        p_rr = ((2*dp**2+d*self.k)*curvature+d*dp*curvature_r+dp*moments[0]
                -self.k*moments[1])/self.casimir
        if extended:
            p_rrr = (2*dp*curvature+d*curvature_r+moments[0])/self.k
            return p, p_r, p_rr, p_rrr, curvature
        return curvature, curvature_r, p, p_r, p_rr

    def trace_metric(self, r, u, derivative=False):
        r, u = np.atleast_1d(r), np.atleast_1d(u)
        exterior, weights = self.exterior_rule(r)
        t, y = exterior[:, :, None], weights[:, :, None]
        rr, aa = r[:, None, None], (self.spin*u[None, None, :])**2
        sigma = rr**2+aa
        phi00 = self.source(t, u[None, None, :], self.spin)[1]
        integrand = y*phi00
        numerator = (t-rr)*(rr*t+aa)
        value = np.sum(-2*integrand*numerator/sigma, axis=1)
        if not derivative:
            return value.real
        numerator_r = t*t-2*rr*t-aa
        value_r = -2*np.sum(integrand*(numerator_r-2*rr*numerator/sigma)/sigma, axis=1)
        gamma = rr+1j*self.spin*u[None, None, :]
        outgoing = (gamma/(gamma.conjugate()))[:, 0]
        outgoing_r = ((gamma.conjugate()-gamma)/gamma.conjugate()**2)[:, 0]
        q = np.sum(integrand*(t-1j*self.spin*u[None, None, :])**2, axis=1)
        mu_over_delta = -q/(2*(gamma*gamma.conjugate()**3)[:, 0])
        residual = outgoing*value_r+outgoing_r*value+4*gamma[:, 0]**2*mu_over_delta
        return value, value_r, residual

    def evaluate(self, r, u):
        r, u = np.atleast_1d(r), np.atleast_1d(u)
        psi, _, p, pr, prr = self.radial(r)
        h0, h1, h2 = self.angular_harmonics(u)
        gamma = r[:, None]+1j*self.spin*u[None, :]
        gbar = gamma.conjugate()
        sigma = gamma*gbar
        j = 1j*self.spin*np.sqrt(1-u*u)[None, :]
        shear = -2*gamma/gbar**2*(gamma*(prr@h0.T)-2*(pr@h0.T))
        c_weyl = (2*np.sqrt(2)*gamma/(sigma*gbar**2)
                  *(sigma*(pr@h1.T)-(gamma+gbar)*(p@h1.T)-j*(gamma-gbar)*(pr@h0.T)))
        j_weyl = -8*np.real(((p@h2.T)+2*j/gamma*(p@h1.T))/gbar**2)
        result = {"psi0": psi@h0.T, "potential": p@h0.T,
                  "h_m_mbar": self.trace_metric(r, u), "h_mbar_mbar": shear,
                  "C_weyl": c_weyl, "J_weyl": j_weyl}
        if self.ricci is not None:
            c_ricci, j_ricci = self.ricci.evaluate(r, u)
            result.update(C=c_weyl+c_ricci, J_metric=j_weyl+j_ricci)
        return result

    def metric(self, r, theta, *, ingoing=False):
        r, theta = np.atleast_1d(r), np.atleast_1d(theta)
        if self.ricci is None:
            raise ValueError("Reconstruct the Ricci sector before evaluating the metric")
        if not ingoing and np.any(r <= self.horizon):
            raise ValueError("Boyer–Lindquist coordinates require the open exterior")
        fields = self.evaluate(r, np.cos(theta))
        radius, angle = np.broadcast_arrays(r[:, None], theta[None, :])
        sine = np.sin(angle)
        gamma = radius+1j*self.spin*np.cos(angle)
        sigma = np.abs(gamma)**2
        zero, one = np.zeros_like(radius), np.ones_like(radius)
        n_r = zero if ingoing else -sigma/self.horizon_polynomial(radius)
        n_scaled = np.stack((-one, n_r, zero, self.spin*sine**2), axis=-1)/2
        m = np.stack((-1j*self.spin*sine, zero, sigma, 1j*(radius**2+self.spin**2)*sine), axis=-1)
        m = m/(np.sqrt(2)*gamma[..., None])

        def outer(left, right):
            return left[..., :, None]*right[..., None, :]

        def coefficient(name):
            return fields[name][..., None, None]

        return (coefficient("J_metric")*outer(n_scaled, n_scaled)
                +2*(-coefficient("C")*(outer(n_scaled, m)+outer(m, n_scaled))
                    +coefficient("h_mbar_mbar")*outer(m, m)
                    +coefficient("h_m_mbar")*outer(m, m.conjugate())).real).real

    def two_far_coefficients(self):
        rr, ww = self.exterior_rule([self.horizon])
        rr, ww = rr[0], ww[0]
        source = self.angular_source(rr)[:, :2]
        ii = np.sum(ww[:, None]*self.horizon_polynomial(rr)[:, None]**2
                    *self.regular_mode((rr-1)/self.delta)[:, :2]*source, axis=0)
        return ii*self.qnorm[:2]*self.delta**(self.ell[:2]+3)/self.wronskian[:2]


def exact_reconstruction_lift():
    """Check the curvature-to-potential formula at golden radial points."""
    from g15_algebraic_weyl_inversion import as_residue, golden_roots, MODULUS

    d = DELTA.subs(A, sp.Rational(3, 5))
    dp = sp.diff(d, R)
    def minus(f):
        return d*sp.diff(f, R, 2)-dp*sp.diff(f, R)

    p = (1+R**-2)*R**-5
    rows = []
    for ell in (2, 3, 7, 20, 30):
        k = (ell-1)*(ell+2)
        cap = k*(k+2)
        source_moment = minus(p)-k*p
        terms = (d*d*sp.diff(p, R, 4), minus(source_moment), (k+2)*source_moment)
        lifted = (terms[0]-terms[1]-terms[2])/cap
        assert sp.cancel(lifted-p) == 0
        evaluate = [sp.lambdify(R, sp.cancel(f).as_numer_denom(), 'math') for f in (*terms, p)]
        for golden in golden_roots(PRIME, 4):
            t = (as_residue(sp.Rational(9, 5))+pow(golden, -2, MODULUS)) % MODULUS
            values = [n*pow(q, -1, MODULUS) % MODULUS for n, q in (f(t) for f in evaluate)]
            recovered = (values[0]-values[1]-values[2])*pow(cap, -1, MODULUS) % MODULUS
            assert recovered == values[3]
            rows.append({"ell": ell, "golden": golden, "radial_node": t, "potential_residue": recovered})
    return rows


def difference_weights(offsets, order):
    powers = offsets**np.arange(len(offsets))[:, None]
    values = np.eye(len(offsets))[:, order]*factorial(order)
    return np.linalg.solve(powers.astype(float), values)


def check_field_equations(solution):
    """Apply the archived coordinate curvature engine to the reconstructed metric."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'results'/'2026-12-01-c220'/'code'))
    from jet import E, LC, Geometry

    r, u, a = R, U, A
    sigma = SIGMA
    kerr = sp.zeros(4)
    kerr[0, 0] = 2*r/sigma-1
    kerr[0, 3] = kerr[3, 0] = -2*r*a*(1-u*u)/sigma
    kerr[1, 1] = sigma/DELTA
    kerr[2, 2] = sigma
    kerr[3, 3] = (r*r+a*a+2*r*a*a*(1-u*u)/sigma)*(1-u*u)
    axis_ops = (lambda f: f.diff(r), lambda f: -sp.sqrt(1-u*u)*f.diff(u))

    def values(expressions, radius, cosine):
        flat = sp.lambdify((r, u, a), list(expressions), 'numpy', cse=True)(radius, cosine, solution.spin)
        return np.real_if_close(np.stack(np.broadcast_arrays(*flat, radius)[:-1], axis=-1))

    points = [(.13, .20), (.24, -.45), (.42, .58), (.78, -.23), (1.32, .71)]
    radii = solution.horizon+np.array([p[0] for p in points])
    cosines = np.array([p[1] for p in points])
    g = values(kerr, radii, cosines).reshape(-1, 4, 4)
    g_r = np.zeros((len(points), 4, 4, 4))
    g_rr = np.zeros((len(points), 4, 4, 4, 4))
    for i, di in enumerate(axis_ops, 1):
        g_r[:, i] = values(kerr.applyfunc(di), radii, cosines).reshape(-1, 4, 4)
        for j, dj in enumerate(axis_ops, 1):
            g_rr[:, i, j] = values(kerr.applyfunc(di).applyfunc(dj), radii, cosines).reshape(-1, 4, 4)
    background = Geometry({'': (g, g_r, g_rr)}, '', need=('R', 'J'))
    gamma_l = .5*np.einsum('nld,ndab->nlab', background.gi[E],
                           g_r.transpose(0, 2, 1, 3)+g_r.transpose(0, 2, 3, 1)-g_r)
    b = PONTRYAGIN**3
    b_r = np.zeros((len(points), 4))
    b_rr = np.zeros((len(points), 4, 4))
    for i, di in enumerate(axis_ops, 1):
        b_r[:, i] = values([di(b)], radii, cosines)[:, 0]
        for j, dj in enumerate(axis_ops, 1):
            b_rr[:, i, j] = values([dj(di(b))], radii, cosines)[:, 0]
    hess = b_rr-np.einsum('nlab,nl->nab', gamma_l, b_r)
    riemann = np.einsum('nae,nebcd->nabcd', g, background.Rud[E])
    upper_hess = np.einsum('nai,nbj,nij->nab', background.gi[E], background.gi[E], hess)
    volume = background.sqrtg[E].real
    dual = .5*np.einsum('n,abef,nep,nfq,npqcd->nabcd', volume, LC, background.gi[E], background.gi[E],
                         riemann, optimize=True)
    j_kerr = values([PONTRYAGIN], radii, cosines)[:, 0]
    np.testing.assert_allclose(j_kerr, -background.sqrtgJ[E].real/volume, rtol=1e-12, atol=1e-13)
    expected = 1.5*g*j_kerr[:, None, None]**4+16*np.einsum('nacdb,ncd->nab', dual, upper_hess)

    offsets = np.arange(-4, 5)
    derivative_weights = np.stack([difference_weights(offsets, order) for order in range(3)], axis=-1)
    curvature_checks = []
    for step in (0.003, 0.0015):
        dh = np.zeros_like(g_r)
        ddh = np.zeros_like(g_rr)
        h = np.zeros_like(g)
        weights = derivative_weights/step**np.arange(3)
        for p_index, (radius, cosine) in enumerate(zip(radii, cosines)):
            theta = np.arccos(cosine)
            grid = solution.metric(radius+step*offsets, theta+step*offsets)
            h[p_index] = grid[4, 4]
            dh[p_index, 1] = np.einsum('i,iab->ab', weights[:, 1], grid[:, 4])
            dh[p_index, 2] = np.einsum('i,iab->ab', weights[:, 1], grid[4, :])
            ddh[p_index, 1, 1] = np.einsum('i,iab->ab', weights[:, 2], grid[:, 4])
            ddh[p_index, 2, 2] = np.einsum('i,iab->ab', weights[:, 2], grid[4, :])
            ddh[p_index, 1, 2] = ddh[p_index, 2, 1] = np.einsum('i,j,ijab->ab', weights[:, 1], weights[:, 1], grid)
        result = Geometry({'': (g, g_r, g_rr), 'stationary': (h, dh, ddh)}, ('stationary',), need=('R',))
        computed = result.Ric[frozenset({'stationary'})]
        denominator = np.max(np.abs(expected), axis=(1, 2))
        discrepancy = np.max(np.abs(computed-expected), axis=(1, 2))
        curvature_checks.append({"step_in_r_and_theta": step,
                                 "maximum_absolute_residual_by_point": discrepancy.tolist(),
                                 "maximum_residual_over_source_by_point": (discrepancy/denominator).tolist()})
    return {"radii": radii.tolist(), "cosine_angles": cosines.tolist(), "panels": curvature_checks}


def check_horizon_thermodynamics(solution):
    r, a = solution.horizon, solution.spin
    u = np.array([0., .15, .35, .55, .75, .9, .98])
    sin2 = 1-u*u
    sigma, w = r*r+a*a*u*u, r*r+a*a
    omega0 = a/w
    kappa0 = (r-1)/w
    fields = solution.evaluate([r], u)
    displaced_radius = sigma*fields['J_metric'][0]/(8*(r-1))
    h = solution.metric([r], np.arccos(u), ingoing=True)[0]
    f_r = (sigma-2*r*r)/sigma**2
    g_vphi_r = -2*a*sin2*f_r
    g_phiphi_r = (2*r+2*a*a*sin2*f_r)*sin2
    g_xiphi_r = g_vphi_r+omega0*g_phiphi_r
    omega_shift = -(h[:, 0, 3]+omega0*h[:, 3, 3]
                    +displaced_radius*g_xiphi_r)/(w*w*sin2/sigma)
    entropy_ref, omega_ref, temperature_ref = map(float, first_law(a))

    xi_r = 1-a*omega0*sin2
    f_rr = 2*r*(r*r-3*(a*u)**2)/sigma**3
    background_norm_rr = 2*omega0**2*sin2+2*xi_r**2*f_rr
    step = .002
    offsets = np.arange(7)
    h_near = solution.metric(r+step*offsets, np.arccos(u), ingoing=True)
    norm_shift = h_near[..., 0, 0]+2*omega0*h_near[..., 0, 3]+omega0**2*h_near[..., 3, 3]
    norm_shift_r = difference_weights(offsets, 1)@norm_shift/step
    kappa_shift = (-(norm_shift_r+displaced_radius*background_norm_rr+2*omega_shift*g_xiphi_r)
                   /(2*xi_r)+kappa0*a*sin2*omega_shift/xi_r)
    t_shift = kappa_shift/kappa0

    # The binormal contraction of the dual Weyl tensor is -4 times C0,
    # where C0 is the coefficient of B_rr in F_ll.
    u_area, weights = roots_legendre(PRIME)
    sin2_area = 1-u_area*u_area
    gamma_area = r+1j*a*u_area
    sigma_area = np.abs(gamma_area)**2
    fields_area = solution.evaluate([r], u_area)
    h_area = solution.metric([r], np.arccos(u_area), ingoing=True)[0]
    dr_area = sigma_area*fields_area['J_metric'][0]/(8*(r-1))
    phi_phi = w*w*sin2_area/sigma_area
    phi_phi_r = (2*r+2*a*a*sin2_area*(sigma_area-2*r*r)/sigma_area**2)*sin2_area
    area_change = np.pi*w*np.dot(weights, (h_area[:, 2, 2]+2*r*dr_area)/sigma_area
                                 +(h_area[:, 3, 3]+phi_phi_r*dr_area)/phi_phi)
    j_kerr = sp.lambdify((R, U, A), PONTRYAGIN, 'numpy')(r, u_area, a).real
    psi2 = -1/gamma_area.conjugate()**3
    wald_local = 8*np.pi*w*np.dot(weights, j_kerr**3*2*psi2.imag)
    g_times_entropy = area_change/4+wald_local
    return {"cosine_angles": u.tolist(), "horizon_coordinate_shift_per_lambda_bar": displaced_radius.tolist(),
            "M_delta_Omega_H_per_lambda_bar": omega_shift.tolist(), "first_law_omega": omega_ref,
            "maximum_omega_discrepancy": float(np.max(np.abs(omega_shift-omega_ref))),
            "relative_temperature_shift_per_lambda_bar": t_shift.tolist(),
            "temperature_radial_derivative_step": step, "first_law_temperature": temperature_ref,
            "maximum_temperature_discrepancy": float(np.max(np.abs(t_shift-temperature_ref))),
            "G_delta_S_per_M2_lambda_bar": float(g_times_entropy),
            "area_over_four_contribution": float(area_change/4), "local_wald_contribution": float(wald_local),
            "first_law_entropy": entropy_ref, "entropy_discrepancy": abs(g_times_entropy-entropy_ref)}


def run():
    spin = .676
    target = StationaryCurvature(spin, radial_order=112, max_ell=36)
    target.ricci = RicciTransport(target, 80)
    r = [target.horizon, target.horizon+.02, target.horizon+.15, 2.3, 3.0, 4.5, 8.0]
    u = np.array([0., .15, .35, .55, .75, .9, .98])
    main = target.evaluate(r, u)
    controls = []
    for angular, radial, lmax, transport_order in ((72, 48, 16, 52), (96, 72, 26, 66), (132, 156, 42, 96)):
        alternative = StationaryCurvature(spin, angular_order=angular, radial_order=radial, max_ell=lmax)
        alternative.ricci = RicciTransport(alternative, transport_order)
        result = alternative.evaluate(r, u)
        controls.append({"angular_order": angular, "radial_order": radial, "max_ell": lmax,
                         "ricci_transport_order": transport_order,
                         "maximum_difference_by_projection": {
                             key: float(np.max(np.abs(result[key]-value))) for key, value in main.items()}})

    coefficients = target.two_far_coefficients()
    far = exterior_weyl(spin, 4, PRIME)
    np.testing.assert_allclose(coefficients, far, atol=1e-10, rtol=1e-9)
    moment_r = 2.3
    samples, ww = target.exterior_rule([moment_r])
    psi, *_ = target.radial(samples[0])
    weighted = ww[0]*(samples[0]-moment_r)**3/6
    direct = np.einsum('i,ij->j', weighted, psi)
    p = target.radial([moment_r])[2][0]
    direct_error = float(np.max(np.abs(direct-p)))
    np.testing.assert_allclose(direct, p, rtol=1e-7, atol=1e-9)
    hh, _, residual = target.trace_metric(r, u, derivative=True)
    assert np.max(np.abs(hh.imag)) < 1e-12
    np.testing.assert_allclose(residual, 0, atol=1e-11, rtol=0)
    field_check = check_field_equations(target)
    horizon_check = check_horizon_thermodynamics(target)
    assert max(max(panel["maximum_residual_over_source_by_point"]) for panel in field_check["panels"]) < 1e-6
    assert horizon_check["maximum_omega_discrepancy"] < 1e-6
    assert horizon_check["maximum_temperature_discrepancy"] < 1e-5
    assert horizon_check["entropy_discrepancy"] < 1e-6
    return {"scope":"Stationary, asymptotically flat Kerr correction at first order in lambda, with spin kept exact.",
            "physical_coupling_estimate":None, "finite_spin_c220":None, "chi":spin, "r_plus":target.horizon,
            "main_grid":{"angular_order": 109, "radial_order":112, "max_ell":36, "ricci_transport_order":80},
            "radii":r, "cosine_angles":u.tolist(), "refinement":controls,
            "g9_far_coefficients":pack_complex(far), "new_far_coefficients":pack_complex(coefficients),
            "potential_direct_vs_ode_max_error":direct_error,
            "trace_transport_max_residual":float(np.max(np.abs(residual))),
            "coordinate_ricci_equations":field_check, "horizon_thermodynamics":horizon_check,
            "base_109_exact_radial_lifts":exact_reconstruction_lift(),
            "profiles":{key:pack_complex(value) for key,value in main.items()}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    result = run()
    with args.report.open('x') as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write('\n')
