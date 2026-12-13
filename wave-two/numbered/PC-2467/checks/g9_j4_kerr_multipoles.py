"""Project the stationary Kerr source for (C *C)^p onto two exterior multipoles."""

import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre
import sympy as sp


R, U, A = sp.symbols('r u a', real=True)
I = sp.I
ROOT_TWO = sp.sqrt(2)
SIN_THETA = sp.sqrt(1-U**2)
Z = R-I*A*U
Z_BAR = R+I*A*U
SIGMA = Z*Z_BAR
DELTA = R**2-2*R+A**2
RHO, RHO_BAR = -1/Z, -1/Z_BAR
BETA = -RHO_BAR*U/(2*ROOT_TWO*SIN_THETA)
PI_BAR = -I*A*SIN_THETA/(ROOT_TWO*Z_BAR**2)
TAU = -I*A*SIN_THETA/(ROOT_TWO*SIGMA)
ANGULAR_DERIVATIVE = -SIN_THETA/(ROOT_TWO*Z_BAR)
PSI_TWO, PSI_TWO_BAR = -1/Z**3, -1/Z_BAR**3
PONTRYAGIN = -96*A*R*U*(3*R**2-A**2*U**2)*(R**2-3*A**2*U**2)/SIGMA**6
PRIME = 109


def projected_hessian(field):
    radial = sp.diff(field, R)
    angular = ANGULAR_DERIVATIVE*sp.diff(field, U)
    h_ll = sp.diff(radial, R)
    h_lm = sp.diff(angular, R)-PI_BAR*radial
    h_mm = ANGULAR_DERIVATIVE*sp.diff(angular, U)-(2*BETA-PI_BAR)*angular
    return (
        -I*(PSI_TWO-PSI_TWO_BAR)*h_ll,
        -I*(PSI_TWO+2*PSI_TWO_BAR)*h_lm,
        -I*(PSI_TWO-PSI_TWO_BAR)*h_mm,
    )


def projection_weights(ell):
    regular_radial = 1 if ell == 2 else R-1
    harmonic = (1-U**2)*sp.diff(sp.legendre(ell, U), U, 2)
    weight = SIGMA*DELTA**2*regular_radial*harmonic
    angular = -sp.diff(ANGULAR_DERIVATIVE*weight, U)+(-2*BETA-4*TAU)*weight
    radial = -sp.diff(weight, R)+(-4*RHO-RHO_BAR)*weight
    return (
        sp.diff(ANGULAR_DERIVATIVE*angular, U)+PI_BAR*angular,
        -sp.diff(angular, R)-2*RHO_BAR*angular
        -sp.diff(ANGULAR_DERIVATIVE*radial, U)+(2*PI_BAR-2*BETA)*radial,
        sp.diff(radial, R)+RHO_BAR*radial,
    )


@lru_cache(maxsize=None)
def source_projections(power):
    return sp.lambdify((R, U, A), projected_hessian(PONTRYAGIN**(power-1)), modules='numpy', cse=True)


@lru_cache(maxsize=None)
def adjoint_weights(ell):
    return sp.lambdify((R, U, A), projection_weights(ell), modules='numpy', cse=True)


def multipole_denominator(ell):
    return (ell+2)*(ell+1)*ell*(ell-1)


def exterior_weyl(spin, power, order):
    nodes, weights = roots_legendre(order)
    horizon = 1+np.sqrt((1-spin)*(1+spin))
    inverse_radius = (1+nodes[:, None])/2
    radii = horizon/inverse_radius
    measure = horizon/inverse_radius**2*weights[:, None]*weights[None, :]/2
    source = source_projections(power)(radii, nodes[None, :], spin)
    moments = []
    for ell in (2, 3):
        weights_for_ell = adjoint_weights(ell)(radii, nodes[None, :], spin)
        normalization = 2*power/multipole_denominator(ell)
        contribution = [np.sum(measure*value*weight) for value, weight in zip(source, weights_for_ell)]
        moments.append(normalization*sum(contribution))
    return np.array(moments)


def physical_multipoles(weyl, spin):
    c2, c3 = weyl
    mass_quadrupole = -c2.real
    current_octupole = 2*spin*mass_quadrupole-c3.imag
    return np.array([mass_quadrupole, current_octupole])


def exact_small_spin():
    # Only J^3 through a^3 is needed at this order. The moving integration
    # endpoint first changes at a^2, beyond both coefficients extracted here.
    source = projected_hessian((-288)**3*U**3/R**21)
    coefficients = []
    for ell, derivative in ((2, 1), (3, 0)):
        total = 0
        for value, weight in zip(source, projection_weights(ell)):
            integrand = sp.simplify(sp.diff(value*weight, A, derivative).subs(A, 0))
            angular = sp.integrate(sp.expand(integrand), (U, -1, 1))
            total += sp.integrate(sp.expand(angular), (R, 2, sp.oo))
        coefficients.append(8*total/multipole_denominator(ell))
    mass = -sp.re(coefficients[0])
    current = -sp.im(coefficients[1])
    assert mass == sp.Rational(9477, 880) and current == sp.Rational(9477, 2450)
    return mass, current


def reference_control():
    # Cano et al., arXiv:2208.01044, Eq. (4.14), (4.17), (4.20) and (4.21).
    # For the J^2 interaction, (delta kappa, delta SIOM)/epsilon_2 = g-h.
    controls = []
    for spin in (0.02, 0.08, 0.16, 0.28):
        measured = -physical_multipoles(exterior_weyl(spin, 2, PRIME), spin)/[spin**2, spin**3]
        x = spin**2
        reference = np.array([
            .7-1144/400+(39/44+780/400)*x+(179/208+165/400)*x**2,
            189/110-728/400+(109/52+860/400)*x+(349/176+185/400)*x**2,
        ])
        residual = measured-reference
        assert np.max(np.abs(residual)) < 4*spin**6+1e-12
        controls.append({'chi':spin, 'projected':measured.tolist(), 'published_through_chi4':reference.tolist(),
                         'residual':residual.tolist()})
    return controls


def run():
    controls = reference_control()
    exact_mass, exact_current = exact_small_spin()
    rows = []
    for spin in (0.0001, 0.02, 0.08, 0.28, 0.5, 0.6, 0.68, 0.69, 0.78, 0.87, 0.9, 0.95, 0.99):
        weyl = exterior_weyl(spin, 4, PRIME)
        low_order = exterior_weyl(spin, 4, 48)
        error = float(np.max(np.abs(weyl-low_order)))
        scale = float(np.max(np.abs(weyl)))
        assert error < scale*1e-9
        assert max(abs(weyl[0].imag), abs(weyl[1].real)) < scale*1e-10
        quadrupole, octupole = physical_multipoles(weyl, spin)
        rows.append({
            'chi':spin,
            'weyl_projection_ell2_real_ell3_imag':[float(weyl[0].real), float(weyl[1].imag)],
            'delta_M2_over_M3_and_delta_S3_over_M4_per_lambda_bar':[quadrupole, octupole],
            'spin_induced_normalized_deviations_per_lambda_bar':[-quadrupole/spin**2, -octupole/spin**3],
            'weyl_max_absolute_difference_48_and_109_nodes':error,
        })
    tiny = rows[0]['chi']
    mass, current = rows[0]['delta_M2_over_M3_and_delta_S3_over_M4_per_lambda_bar']
    assert abs(mass/(tiny**4*float(exact_mass))-1) < 1e-6
    assert abs(current/(tiny**3*float(exact_current))-1) < 1e-6
    flip_intervals = ((.68,.78), (.60,.68))
    flip_spins = [brentq(lambda spin: physical_multipoles(exterior_weyl(spin,4,PRIME),spin)[index], *interval)
                  for index, interval in enumerate(flip_intervals)]
    spin = .78
    reversed_read = physical_multipoles(exterior_weyl(-spin,4,PRIME),-spin)
    forward_read = physical_multipoles(exterior_weyl(spin,4,PRIME),spin)
    assert np.allclose(reversed_read, forward_read*[1,-1], rtol=1e-10, atol=0)
    return {
        'scope':'Linear in lambda for the isolated, stationary, asymptotically flat Kerr branch at fixed ADM charges. Spin is not expanded.',
        'M2_and_S3_zero_spins_in_selected_brackets':flip_spins,
        'exact_small_spin_M2_per_chi4_and_S3_per_chi3':[str(exact_mass), str(exact_current)],
        'J_squared_reference_controls':controls,
        'J_to_fourth_responses':rows,
        'physical_coupling_estimate':None,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    result = run()
    with args.report.open('x') as report:
        json.dump(result, report, indent=2, allow_nan=False)
        report.write('\n')
