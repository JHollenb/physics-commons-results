"""Solve the leading stationary J^4 correction and evaluate its Kerr first law."""

import argparse
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.special import roots_legendre
import sympy as sp


PRIME = 109
STATIONARY_FACTOR = 96 * 288**3
DIPOLE = Q(3, 5) * STATIONARY_FACTOR
OCTUPOLE = Q(2, 5) * STATIONARY_FACTOR
HORIZON_COEFFICIENT = -DIPOLE / (25 * 2**25)
METRIC_OCTUPOLE_COEFFICIENT = Q(13, 4410) * OCTUPOLE / 2**20


def to_mp(value):
    return mp.mpf(value.numerator) / value.denominator


def radial_weight(x):
    return (x - 1) * (x - mp.mpf(2)/3)


def enclosed_source(x):
    # Integral of U(s) s^-23 from the horizon to x. expm1 avoids subtracting
    # three near-equal primitive differences close to the horizon.
    log_x = mp.log(x)
    return (
        -mp.expm1(-20*log_x)/20
        + 5*mp.expm1(-21*log_x)/63
        - mp.expm1(-22*log_x)/33
    )


def normalized_octupole(x):
    if x == 1:
        return mp.mpf(0)
    tail = mp.quad(lambda s: enclosed_source(s)/(s**4*radial_weight(s)**2),
                   [x, 2*x, mp.inf])
    return to_mp(22*OCTUPOLE/2**25) * radial_weight(x) * tail


def stationary_checks():
    x = sp.symbols('x', positive=True)
    u = (x-1)*(x-sp.Rational(2,3))
    stationary_operator = sp.diff(x**4*sp.diff(u,x),x)-10*x**3*u/(x-1)
    assert sp.simplify(stationary_operator) == 0
    integral = sp.integrate(sp.expand(u*x**-23),(x,1,sp.oo))
    assert integral == sp.Rational(13,13860)
    checks = []
    scale = to_mp(22*OCTUPOLE/2**25)
    for radius in (mp.mpf(1)+1/PRIME, mp.mpf(5)/4, mp.mpf(3)/2, mp.mpf(2), mp.mpf(3)):
        value = normalized_octupole(radius)
        y = value/radial_weight(radius)
        dy = -scale*enclosed_source(radius)/(radius**4*radial_weight(radius)**2)
        analytic_derivative = (2*radius-mp.mpf(5)/3)*y+radial_weight(radius)*dy
        error = abs(mp.diff(normalized_octupole, radius)-analytic_derivative)
        assert error < mp.mpf('1e-42')
        checks.append({'radius_over_2M':float(radius), 'M_A3_per_lambda_bar_chi_cubed':float(value),
                       'radial_derivative_error':float(error)})
    large_radius = mp.mpf(PRIME)**3
    far = normalized_octupole(large_radius) * large_radius**5 * 2**5
    assert abs(far/to_mp(METRIC_OCTUPOLE_COEFFICIENT)-1) < mp.mpf('5e-6')
    return {
        'radial_source_integral_exact':str(integral),
        'M_delta_Omega_H_per_lambda_bar_chi_cubed_exact':str(HORIZON_COEFFICIENT),
        'delta_h3_r_cubed_over_M4_per_lambda_bar_chi_cubed':str(METRIC_OCTUPOLE_COEFFICIENT),
        'large_radius_response':float(far),
        'profiles':checks,
    }


def entropy_response(chi, power=4):
    """Coefficient of lambda/M^(4*power-2) in G times entropy divided by M^2."""
    chi = abs(chi)
    if chi == 0:
        return mp.mpf(0)
    gap = mp.sqrt((1-chi)*(1+chi))
    rp = 1+gap
    q = chi/rp
    beta_over_mass = 4*mp.pi*rp/gap
    exponent = 6*power-4

    def integral(z):
        t = q*z
        shape = t*(3-t*t)*(1-3*t*t)/(1+t*t)**6
        return shape**power * (1+t*t) * (1-z**exponent)

    return beta_over_mass*mp.mpf(96)**power*q*mp.quad(integral,[0,1])/(
        4*exponent*chi*rp**exponent
    )


def direct_volume_integral(chi, power=4, order=96):
    """Independent 2D quadrature, using u=cos(theta) and v=r_plus/r."""
    points, weights = roots_legendre(order)
    v, u = (points[:,None]+1)/2, points[None,:]
    chi = float(chi)
    rp = 1+np.sqrt(1-chi**2)
    beta_over_mass = 4*np.pi*rp/(rp-1)
    r = rp/v
    t = chi*u/r
    j = (96/r**6)*t*(3-t*t)*(1-3*t*t)/(1+t*t)**6
    # dphi gives 2 pi, and the v quadrature weights map [-1,1] to [0,1].
    return beta_over_mass/16*np.sum(weights[:,None]*weights[None,:]*(r*r+(chi*u)**2)*j**power*rp/v**2)


def first_law(chi):
    gap = mp.sqrt((1-chi)*(1+chi))
    beta_over_mass = 4*mp.pi*(1+gap)/gap
    omega_mass = chi/(2*(1+gap))
    entropy = entropy_response(chi)
    derivative = mp.diff(entropy_response,chi)
    beta_change = -12*entropy-2*chi*derivative
    return entropy, (-derivative-omega_mass*beta_change)/beta_over_mass, -beta_change/beta_over_mass


def golden_read():
    configured = os.environ.get('PC2467_GOLDEN_VERIFICATION')
    if not configured:
        return {
            'status': 'not-run',
            'reason': 'Set PC2467_GOLDEN_VERIFICATION to a separately supplied public verification checkout.',
        }
    tower = Path(configured).expanduser().resolve()
    if not tower.is_dir():
        raise FileNotFoundError(f'PC2467_GOLDEN_VERIFICATION is not a directory: {tower}')
    sys.path.insert(0,str(tower))
    from golden_bridge_solver import (
        GoldenRing, apply_kernel, golden_roots, kernel_ratios, kernel_solve,
        reduce_fraction, solve_mod_prime_power,
    )

    digits = 4
    modulus = PRIME**digits
    roots = golden_roots(PRIME,digits)
    ring = GoldenRing(modulus)
    mixing = kernel_ratios(ring,[0,1])
    angular = [[1,reduce_fraction(c,modulus)] for c in (Q(-3,2),Q(6,5))]
    branches = []
    for phi in roots:
        dilation = pow(phi,-44,modulus)
        design = [[1,1],[1,dilation]]
        spin, response = 17,-9
        reads = [(spin+response*x)%modulus for _,x in design]
        for tick, dipole in enumerate(reads):
            octupole = (3,7)[tick]
            paired = [((a*dipole+b*octupole)%modulus,0) for a,b in angular]
            mixed = apply_kernel(ring,mixing,paired)
            recovered,no_solutions = kernel_solve(ring,mixing,mixed,roots)
            assert no_solutions == 1 and recovered == paired
            decoded = solve_mod_prime_power(angular,[row[0] for row in recovered],PRIME,digits)
            assert decoded == [dipole,octupole]
        inferred = solve_mod_prime_power(design,reads,PRIME,digits)
        assert inferred == [spin,response%modulus]
        holdout = (inferred[0]+inferred[1]*dilation**2)%modulus
        assert holdout == (spin+response*dilation**2)%modulus
        branches.append({'root_mod_109':phi%PRIME, 'dilation_mod_109':dilation%PRIME,
                         'held_out_third_radius':holdout})
    return {'modulus':modulus,'angular_determinant_mod_109':reduce_fraction(Q(27,10),PRIME),
            'injected_spin_and_second_power_coefficient':[17,-9],'branches':branches}


def run():
    mp.mp.dps = 62
    thermo = []
    for spin in ('0.0001','0.28','0.68','0.78','0.9','0.99'):
        chi = mp.mpf(spin)
        entropy, omega, temperature = first_law(chi)
        value = direct_volume_integral(chi)
        relative = abs(float(entropy)/value-1)
        assert relative < 1e-10
        thermo.append({'chi':spin, 'G_delta_entropy_over_M2_per_lambda_bar':float(entropy),
                       'M_delta_Omega_H_per_lambda_bar':float(omega),
                       'delta_T_over_T_per_lambda_bar':float(temperature),
                       'I_E_relative_error_between_integrals':relative})
    tiny = mp.mpf('0.0001')
    assert abs(first_law(tiny)[1]/tiny**3/to_mp(HORIZON_COEFFICIENT)-1) < mp.mpf('1e-6')
    return {
        'scope':'First order in the dimensionful J^4 coupling. Stationary metric through cubic spin. Kerr first law on the nonextremal branch.',
        'stationary':stationary_checks(),
        'thermodynamics':thermo,
        'two_angle_two_radius_golden_inverse':golden_read(),
        'physical_coupling_estimate':None,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    result = run()
    with args.report.open('x') as handle:
        json.dump(result,handle,indent=2,allow_nan=False)
        handle.write('\n')
