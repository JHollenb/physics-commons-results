"""Check the Petrov-D ambiguity and absolute algebraic Weyl inverses."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sp

from g5_coupling_calibration import kerr_j
from g6_oriented_curvature_trace import kerr_i

WORKSPACE = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(WORKSPACE/'linearization-boundary-tower'/'verification'))
from golden_bridge_solver import GoldenRing, evaluate, golden_roots, reduce_fraction, solve_mod_prime_power

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'causal-diamond-volume-weyl-correction'/'checks'))
from check_oriented_pontryagin import METRIC, TETRAD, add_ricci, tides, weyl_from_EB

PRIME, DIGITS = 109, 4
MODULUS = PRIME**DIGITS
I, Q = sp.I, sp.Rational
NAMES = (
    'Re(p)^4', 'Re(p)^3 Im(p)', 'Re(p)^2 Im(p)^2', 'Re(p) Im(p)^3', 'Im(p)^4',
    'Re(p q^2)', 'Im(p q^2)', 'Re(conjugate(p) q^2)', 'Im(conjugate(p) q^2)',
    'Re(p abs(q)^2)', 'Im(p abs(q)^2)',
)


def invariants(weyl):
    return (sp.expand(sp.trace(weyl**2)/6), sp.expand(-sp.trace(weyl**3)/6))


def trace_templates(p, q):
    real_p, imag_p = sp.re(p), sp.im(p)
    quartics = [real_p**(4-k)*imag_p**k for k in range(5)]
    with_cubic = [p*q**2, sp.conjugate(p)*q**2, p*q*sp.conjugate(q)]
    return quartics + [part(value) for value in with_cubic for part in (sp.re, sp.im)]


def normalized_row(p, q):
    scale = sp.expand(p*sp.conjugate(p))**2
    return [sp.cancel(value/scale) for value in trace_templates(p, q)]


def as_residue(value):
    numerator, denominator = map(int, sp.sympify(value).as_numer_denom())
    return reduce_fraction(Fraction(numerator, denominator), MODULUS)


def kerr_invariants(radius, cosine):
    spin = Q(4, 5)
    w = sp.expand_complex((radius-I*spin*cosine)**-3)
    p, q = invariants(sp.diag(-2*w, w, w))
    assert 48*sp.re(p) == kerr_i(spin, radius, cosine)
    assert 48*sp.im(p) == kerr_j(spin, radius, cosine)
    return p, q


def transverse_waves(p):
    u = sp.Matrix([0, 1, I])
    v = sp.conjugate(u)
    pump, probe = Q(3, 4)*u*u.T, p*v*v.T
    assert invariants(pump) == (0, 0) and invariants(probe) == (0, 0)
    assert invariants(pump+probe) == (p, 0)
    return pump+probe


def operator_counts():
    rows = []
    for n in range(3, 10):
        monomials = [(a, b, c, d) for a in range(n//2+1) for b in range(n//2+1)
                     for c in range(n//3+1) for d in range(n//3+1)
                     if 2*(a+b)+3*(c+d) == n]
        kerr = {(2*a+3*c, 2*b+3*d) for a, b, c, d in monomials}
        # Each monomial supplies one Kerr column and, when it has no q,
        # a separate transverse-wave column. The rank formula groups the
        # entries by the bidegree on Kerr.
        pure = {(2*a, 2*b) for a, b, c, d in monomials if c+d == 0}
        with_cubic = {(2*a+3*c, 2*b+3*d) for a, b, c, d in monomials if c+d > 0}
        joint_rank = len(kerr)+len(pure & with_cubic)
        rows.append({'degree': n, 'operators': len(monomials),
                     'kerr_rank': len(kerr), 'joint_rank': joint_rank})
    assert [row['operators']-row['joint_rank'] for row in rows] == [0, 0, 0, 0, 0, 0, 4]
    return rows


def full_inverse():
    radius = Q(7, 4)
    cosines = [Q(k, 3) for k in range(-3, 4)]
    kerr = [kerr_invariants(radius, cosine) for cosine in cosines]
    p_wave = [sp.S.One, I, 1+I, 1+2*I]
    waves = [invariants(transverse_waves(p)) for p in p_wave]
    design = sp.Matrix([normalized_row(p, q) for p, q in kerr+waves])
    injected = sp.Matrix([Q(k, 17) for k in (5, -4, 8, 10, -7, 9, -5, 6, 3, 2, -1)])
    readout = design*injected
    inverse = design.inv()
    assert inverse*readout == injected
    residue = solve_mod_prime_power([[as_residue(a) for a in row] for row in design.tolist()],
                                    [as_residue(a) for a in readout], PRIME, DIGITS)
    assert residue == [as_residue(a) for a in injected]

    blind = sp.Matrix([1, 0, -6, 0, 1, -1, 0, 0, 0, 0, 0])
    assert design[:7, :]*blind == sp.zeros(7, 1)
    assert (design[8, :]*blind)[0] == 1
    assert design[:7, :].rank() == 7
    assert design[:9, [0, 2, 4, 5, 7, 9]].rank() == 6
    assert design[:7, [0, 2, 4, 5, 7, 9]].rank() == 4

    holdout_electric = sp.Matrix([[1, 2, 0], [2, -3, 1], [0, 1, 2]])
    holdout_magnetic = sp.Matrix([[-1, 3, -2], [3, 4, 1], [-2, 1, -3]])
    p_holdout, q_holdout = invariants(holdout_electric+I*holdout_magnetic)
    holdout = sp.Matrix([normalized_row(p_holdout, q_holdout)])
    assert (holdout*injected)[0] == (holdout*inverse*readout)[0]
    assert (holdout*blind)[0] != 0
    return {
        'kerr_spin_over_mass': '4/5', 'kerr_radius_over_mass': str(radius),
        'kerr_cosines': list(map(str, cosines)), 'transverse_wave_p': list(map(str, p_wave)),
        'kerr_rank': 7, 'joint_rank': 11, 'kerr_even_rank': 4, 'joint_even_rank': 6,
        'normalized_design_determinant_mod_109': as_residue(design.det()) % PRIME,
        'condition_number_of_normalized_design': float(np.linalg.cond(np.asarray(design, dtype=float))),
        'maximum_error_gain_for_Re_p_zero_quartic_in_normalized_reads':
            float(sum(abs(value) for value in inverse.row(4))),
        'injected_exact_coefficients': dict(zip(NAMES, map(str, injected))),
        'normalized_reads': list(map(float, readout)),
        'recovered_coefficients_mod_109_to_fourth': dict(zip(NAMES, residue)),
        'held_out_p_and_q': [str(p_holdout), str(q_holdout)],
        'held_out_normalized_read': str((holdout*injected)[0]),
        'held_out_error': '0',
        'opposite_J4_aliased_actions': {
            'coefficients_for_plus_action': dict(zip(NAMES, map(str, blind))),
            'kerr_difference': '0', 'normalized_difference_at_transverse_p_equals_i': '2',
        },
    }


def golden_trace():
    phi = (1+sp.sqrt(5))/2
    values = [sp.S.One, phi, -1/phi]
    weights = [-sp.S.One, 1/(phi*sp.sqrt(5)), phi/sp.sqrt(5)]
    moments = [sp.simplify(sum(weight*x**order for weight, x in zip(weights, values)))
               for order in (0, 2, 3, 4)]
    assert moments == [0, 0, 0, 1]
    j0 = Q(5, 13)
    background, j2, j3, j4 = Q(11, 17), Q(-5, 13), Q(3, 11), Q(2, 29)

    def read(j):
        return background+2*j2*j**2+4*j3*j**3+6*j4*j**4

    reads = [sp.simplify(read(j0*x)) for x in values]
    fit = sp.simplify(sum(w*y for w, y in zip(weights, reads))/(6*j0**4))
    assert fit == j4
    ring = GoldenRing(MODULUS)
    element_scale = (as_residue(j0), 0)
    settings = [(1, 0), (0, 1), (1, -1)]
    branches = []
    for root in golden_roots(PRIME, DIGITS):
        root_of_five = (2*root-1) % MODULUS
        sample = [evaluate(ring.mul(element_scale, setting), root, MODULUS) for setting in settings]
        x2 = [j**2 % MODULUS for j in sample]
        assert len({x % PRIME for x in x2}) == 3
        measured = [(as_residue(background)+2*as_residue(j2)*j**2
                     +4*as_residue(j3)*j**3+6*as_residue(j4)*j**4) % MODULUS for j in sample]
        interpolation = [[1, x, x**2] for x in x2]
        fit_by_lift = solve_mod_prime_power(interpolation, measured, PRIME, DIGITS)[2]
        fit_by_contrast = (-measured[0]+
                           ((root-1)*measured[1]+root*measured[2])*pow(root_of_five, -1, MODULUS))
        fit_by_contrast = fit_by_contrast*pow(6*as_residue(j0)**4, -1, MODULUS) % MODULUS
        assert fit_by_lift == 6*as_residue(j4) % MODULUS and fit_by_contrast == as_residue(j4)
        branches.append({'phi': root, 'signed_J': sample, 'trace': measured,
                         'coefficient_from_golden_contrast': fit_by_contrast})
    return {
        'J0': str(j0), 'trace_reads_exact': list(map(str, reads)),
        'moment_check_orders': [0, 2, 3, 4], 'moment_values': list(map(int, moments)),
        'injected_J4_coupling': str(j4), 'recovered_J4_coupling': str(fit),
        'uniform_trace_error_gain': str(1/(3*j0**4)),
        'modulus': MODULUS, 'branches': branches,
    }


def curvature_dilations():
    degrees = [0, *range(3, 9)]
    values = [as_residue(Q(k, 19)) for k in (2, -3, 9, 1, 8, -4, 13)]
    results = []
    for root in golden_roots(PRIME, DIGITS):
        assert next(order for order in range(1, PRIME) if pow(root, order, PRIME) == 1) == 108
        columns = [pow(root, 4*(1-n), MODULUS) for n in degrees]
        design = [[pow(value, k, MODULUS) for value in columns] for k in range(len(degrees))]
        reads = [sum(a*b for a, b in zip(row, values)) % MODULUS for row in design]
        fit = solve_mod_prime_power(design, reads, PRIME, DIGITS)
        assert fit == values
        results.append({'phi': root, 'column_bases_mod_109': [value % PRIME for value in columns],
                        'recovered_scaled_trace_coefficients': fit})
    return {'curvature_degrees_including_offset': degrees, 'modulus': MODULUS, 'branches': results}


def magnetic_read():
    electric = sp.diag(2, 1, -3)
    magnetic = sp.Matrix([[-1, 3, -2], [3, 4, 1], [-2, 1, -3]])
    ricci = sp.Matrix([[4, -2, 3, 4], [-2, 6, 1, -3], [3, 1, -1, 2], [4, -3, 2, 5]])
    weyl = weyl_from_EB(electric.tolist(), magnetic.tolist())
    riemann = add_ricci(weyl, ricci)
    ricci_only = add_ricci(weyl_from_EB(sp.zeros(3).tolist(), sp.zeros(3).tolist()), ricci)
    speed = sp.sqrt(5)/3
    gamma_squared = 1/(1-speed**2)

    scalar = (METRIC*ricci).trace()
    recovered_electric = (sp.Matrix(3, 3, lambda i, j: riemann[0, i+1, 0, j+1])
                          +ricci[1:, 1:]/2-sp.eye(3)*(ricci[0, 0]/2+scalar/6))
    d12, d23 = [record[2] for record in tides(riemann, speed)]
    d1 = -(2*d12+d23)/3
    recovered = sp.diag(d1, d1+d12, d1+d12+d23)
    raw_differences = []
    for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        velocities = [TETRAD[0]+sign*speed*TETRAD[k] for sign in (1, -1)]

        def difference(tensor):
            matrix = sp.Matrix(4, 4, lambda a, b: tensor[a, i, b, i])
            readings = [(u.T*matrix*u)[0]*gamma_squared for u in velocities]
            return sp.simplify(readings[0]-readings[1])

        raw, ricci_part = difference(riemann), difference(ricci_only)
        raw_differences.append([str(raw), str(ricci_part)])
        recovered[i-1, j-1] = recovered[j-1, i-1] = sp.simplify((raw-ricci_part)/(4*gamma_squared*speed))
    assert recovered_electric == electric and recovered == magnetic
    p, q = invariants(recovered_electric+I*recovered)
    same_j_controls = []
    for axis in (1, 2):
        off_diagonal = sp.zeros(3)
        off_diagonal[0, axis] = off_diagonal[axis, 0] = 1
        p_control, q_control = invariants(electric+I*off_diagonal)
        assert p_control == 2
        same_j_controls.append(str(q_control))
    assert same_j_controls == ['9/2', '5/2']
    return {'magnetic_recovered': [list(map(int, row)) for row in recovered.tolist()],
            'raw_and_ricci_off_diagonal_differences': raw_differences,
            'p_and_q_recovered': [str(p), str(q)],
            'q_for_equal_I_J_and_diagonal_magnetic_controls': same_j_controls}


def quadratic_discriminant():
    w = sp.symbols('w')
    t = sp.symbols('t', real=True)
    a, b, c, d, e = sp.symbols('a b c d e')
    perturbation = sp.Matrix([[a, b, c], [b, d, e], [c, e, -a-d]])
    p, q = invariants(sp.diag(-2*w, w, w)+t*perturbation)
    discriminant = sp.Poly(p**3-q**2, t)
    predicted = Q(3, 4)*w**4*((a+2*d)**2+4*e**2)
    assert discriminant.nth(0) == discriminant.nth(1) == 0
    assert sp.expand(discriminant.nth(2)-predicted) == 0
    result = {'quadratic_coefficient_for_general_symmetric_tracefree_perturbation': str(sp.factor(predicted))}
    phi = (1+sp.sqrt(5))/2
    coefficients = sp.Matrix([Q(3, 7), Q(-5, 13), Q(3, 11), Q(-2, 19)])
    rows = []
    fit = []
    polynomial_coefficients = []
    for coulomb in (sp.S.One, 1+I):
        for h in (sp.S.One, 1+I):
            mark = sp.diag(0, h/2, -h/2)
            w0 = sp.diag(-2*coulomb, coulomb, coulomb)
            p, q = invariants(w0+t*mark)
            delta = sp.expand(p**3-q**2)
            columns = [p*delta, sp.conjugate(p)*delta]
            row = [sp.expand(expr) for z in columns for expr in (sp.re(z), -sp.im(z))]
            polynomial = (sp.Matrix([row])*coefficients)[0].expand()
            samples = [phi**(-4*k) for k in range(4)]
            amplitudes = [phi**(-2*k) for k in range(4)]
            symmetric_reads = [(polynomial.subs(t, amplitude)+polynomial.subs(t, -amplitude)
                                -2*polynomial.subs(t, 0))/(2*u) for amplitude, u in zip(amplitudes, samples)]
            weights = [sp.prod(-y/(x-y) for j, y in enumerate(samples) if j != i)
                       for i, x in enumerate(samples)]
            quad = sp.simplify(sum(weight*y for weight, y in zip(weights, symmetric_reads)))
            assert quad == polynomial.coeff(t, 2)
            observer_row = [value.coeff(t, 2) for value in row]
            rows.append(observer_row)
            fit.append(quad)
            polynomial_coefficients.append([as_residue(polynomial.coeff(t, 2*k+2)) for k in range(4)])
    recovered = sp.Matrix(rows).inv()*sp.Matrix(fit)
    assert recovered == coefficients
    result['opposite_polarization_quadratures_recovered_coefficients'] = list(map(str, recovered))
    result['quadrature_design_determinant'] = str(sp.Matrix(rows).det())
    branches = []
    residue_rows = [[as_residue(value) for value in row] for row in rows]
    for root in golden_roots(PRIME, DIGITS):
        nodes = [pow(root, -4*k, MODULUS) for k in range(4)]
        interpolation = [[pow(node, k, MODULUS) for k in range(4)] for node in nodes]
        quadratures = []
        for coeffs in polynomial_coefficients:
            records = [sum(a*b for a, b in zip(row, coeffs)) % MODULUS for row in interpolation]
            quadratures.append(solve_mod_prime_power(interpolation, records, PRIME, DIGITS)[0])
        recovered = solve_mod_prime_power(residue_rows, quadratures, PRIME, DIGITS)
        assert recovered == [as_residue(value) for value in coefficients]
        branches.append({'phi': root, 'squared_amplitude_nodes': nodes, 'recovered_coefficients': recovered})
    result['golden_quadratic_recovery_mod_109_to_fourth'] = branches
    return result


def oblique_wave_symbol():
    cosine, sine = Q(3, 5), Q(4, 5)
    normal = sp.Matrix([cosine, sine, 0])
    first = sp.Matrix([sine, -cosine, 0])
    second = normal.cross(first)
    plus, cross, omega, real, imag = sp.symbols('h_plus h_cross omega L_re L_im', real=True)
    electric = omega**2/2*(plus*(first*first.T-second*second.T)
                           + cross*(first*second.T+second*first.T))
    magnetic = sp.Matrix(3, 3, lambda i, j: -normal.cross(electric.row(i).T)[j])
    wave = electric+I*magnetic
    transverse = first-I*second
    assert (wave-omega**2/2*(plus+I*cross)*transverse*transverse.T).applyfunc(sp.expand) == sp.zeros(3)
    split = (wave[1, 1]-wave[2, 2])**2+4*wave[1, 2]**2
    quadratic = sp.expand(Q(3, 4)*sp.re((real+I*imag)*split))
    expected_symbol = Q(3, 8)*omega**4*sine**4*sp.Matrix([[real, -imag], [-imag, -real]])
    assert (sp.hessian(quadratic, (plus, cross))-expected_symbol).applyfunc(sp.expand) == sp.zeros(2)
    return {'cos_sin_propagation_angle': [str(cosine), str(sine)],
            'normalized_polarization_symbol': [[str(value) for value in row] for row in
                                                (expected_symbol/(omega**4*sine**4)).tolist()]}


def weak_lens_integral():
    ray_integral = sp.simplify(sp.sqrt(sp.pi)*sp.gamma(Q(21, 2))/sp.gamma(11))
    assert ray_integral == Q(46189, 262144)*sp.pi
    offset, coefficient = as_residue(Q(3, 19)), as_residue(Q(-2, 7))
    results = []
    for root in golden_roots(PRIME, DIGITS):
        factor = pow(root, -34, MODULUS)
        readings = [(offset+coefficient*factor**k) % MODULUS for k in range(3)]
        solution = solve_mod_prime_power([[1, 1], [1, factor]], readings[:2], PRIME, DIGITS)
        assert solution == [offset, coefficient]
        assert (solution[0]+solution[1]*factor**2) % MODULUS == readings[2]
        results.append({'phi': root, 'impact_parameter_factor_to_power_minus_17': factor,
                        'recovered_coefficient': solution[1], 'third_read': readings[2]})
    return {'impact_parameter_power': -17, 'phase_prefactor': str(3*ray_integral/16),
            'group_delay_prefactor': str(9*ray_integral/16), 'golden_impact_parameter_replay': results}


def run():
    return {
        'scope': 'Exact algebraic and synthetic curvature records in a fixed matter frame.',
        'physical_coupling_estimate': None,
        'operator_counts': operator_counts(),
        'joint_Kerr_and_wave_inverse': full_inverse(),
        'minimal_golden_J4_trace': golden_trace(),
        'curvature_dilation_recovery': curvature_dilations(),
        'five_golden_magnetic_reads': magnetic_read(),
        'Kerr_quadratic_response': quadratic_discriminant(),
        'oblique_wave_principal_symbol': oblique_wave_symbol(),
        'weak_lens_phase_and_time_delay': weak_lens_integral(),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    result = run()
    with args.report.open('x') as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write('\n')
