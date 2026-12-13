"""Extract signed noncollinear graviton amplitudes from polarized tree rates."""

import argparse
from functools import cache
import json
from math import prod
from pathlib import Path

import numpy as np
import sympy as sp

from g17_eight_graviton_matching import (
    DIGITS, FULL, I, MODULUS, PRIME, Q, SECTORS, as_residue, contact_row,
    eh_tree, fixture_info, golden_roots, hodges_mhv, imaginary_109, mod_complex,
    momentum, planar_fixture, solve_mod_prime_power,
)

NATIVE_DIGITS = 3
NATIVE_MODULUS = PRIME**NATIVE_DIGITS
# Minus helicities on marked legs 6 and 8. All target masks below differ
# from this reference on one or two legs.
REFERENCE = (1 << 5) | (1 << 7)
INJECTION = Q(PRIME, 2**18)
MOMENTUM_SCALE = Q(1, 5)
COEFFICIENTS = {
    8: (Q(2, 13)+I/7, -Q(5, 17)+I/11),
    6: (Q(4, 11)-I/17, Q(1, 7)+I/13),
    5: (Q(3, 17)+2*I/19,),
    4: (-Q(3, 19),),
}


def partition(chirality):
    return sorted(range(8), key=lambda index: bool(chirality & (1 << index)))


def target_mask(plus_count):
    return FULL ^ ((1 << plus_count)-1)


def contact_amplitudes(directions, weights):
    result = [0]*(FULL+1)
    common = 2*prod(e**2 for e in weights)*INJECTION
    for chirality in range(FULL+1):
        plus_count = 8-chirality.bit_count()
        if plus_count not in SECTORS:
            continue
        ordered = tuple(directions[i] for i in partition(chirality))
        response = contact_row(ordered, plus_count)
        coefficient = sp.expand(common*sum(a*b for a, b in zip(response, COEFFICIENTS[plus_count])))
        result[chirality] = mod_complex(coefficient, NATIVE_MODULUS)
        result[FULL ^ chirality] = mod_complex(sp.conjugate(coefficient), NATIVE_MODULUS)
    return result


def variants(start, end):
    changed = start ^ end
    subset = changed
    while subset:
        yield start ^ subset, subset.bit_count()
        subset = (subset-1) & changed
    yield start, 0


def phase_nodes(golden, steps, modulus):
    """Use the finite-root part of the golden unit, at the declared precision."""
    assert (PRIME-1) % steps == 0
    lifted_root = pow(golden, modulus//PRIME, modulus)
    generator = pow(lifted_root, (PRIME-1)//steps, modulus)
    nodes = [pow(generator, k, modulus) for k in range(steps)]
    assert len({node % PRIME for node in nodes}) == steps
    assert pow(generator, steps, modulus) == 1
    return nodes


def harmonic(values, nodes, order, modulus):
    weighted = sum(value*pow(node, -order, modulus) for value, node in zip(values, nodes))
    return weighted*pow(len(nodes), -1, modulus) % modulus


def rooted_square(square, initial, modulus):
    """Choose the square root on the calibrated reference branch modulo 109."""
    value, known = initial % PRIME, PRIME
    assert value and (value*value-square) % known == 0
    while known < modulus:
        correction = ((square-value*value)//known)*pow(2*value, -1, PRIME) % PRIME
        value += known*correction
        known *= PRIME
    assert (value*value-square) % modulus == 0
    return value


def amplitude_read(directions, weights):
    momenta = tuple(momentum(t, e) for t, e in zip(directions, weights))
    contacts = contact_amplitudes(directions, weights)

    @cache
    def tree(start, end, phase):
        signs = [-1 if start & (1 << i) else 1 for i in range(8)]
        mixes = [(1, phase if (start ^ end) & (1 << i) else 0) for i in range(8)]
        return eh_tree(directions, momenta, signs, NATIVE_MODULUS, mixes)

    @cache
    def amplitude(start, end, phase, injection_sign):
        polynomial = sum(contacts[s]*pow(phase, order, NATIVE_MODULUS)
                         for s, order in variants(start, end))
        return (tree(start, end, phase)+injection_sign*polynomial) % NATIVE_MODULUS

    return tree, amplitude


def native_cycle(amplitude, start, end, nodes, sign):
    modulus = NATIVE_MODULUS
    distance = (start ^ end).bit_count()
    values = []
    for phase in nodes:
        direct = amplitude(start, end, phase, sign)
        if distance == 8:
            # Simultaneous helicity conjugation reverses all phase tags.
            conjugate = direct*pow(phase, -8, modulus) % modulus
        else:
            conjugate = amplitude(FULL ^ start, FULL ^ end, pow(phase, -1, modulus), sign)
        values.append(direct*conjugate % modulus)
    positive = harmonic(values, nodes, distance, modulus)
    negative = harmonic(values, nodes, -distance, modulus)
    return {"changed_legs": distance, "normalized_rate_residues": values,
            "positive_sideband": positive, "negative_sideband": negative}


def golden_rate_dilation(einstein_pair, contact_pair, golden):
    """Read a degree-18 interference from two scales and compare at a third."""
    modulus = NATIVE_MODULUS
    reference = prod(einstein_pair)
    linear = (einstein_pair[0]*contact_pair[1]+einstein_pair[1]*contact_pair[0]) % modulus
    quadratic = prod(contact_pair) % modulus
    tau = pow(golden, -1, modulus)
    x = pow(tau, 14, modulus)
    samples = []
    for scale in (1, tau, tau*tau % modulus):
        amplitudes = [(gr*pow(scale, 2, modulus)+delta*pow(scale, 16, modulus)) % modulus
                      for gr, delta in zip(einstein_pair, contact_pair)]
        rate = prod(amplitudes)-reference*pow(scale, 4, modulus)
        samples.append(rate*pow(scale, -18, modulus) % modulus)
    recovered = (samples[1]-x*samples[0])*pow(1-x, -1, modulus) % modulus
    assert recovered == linear
    assert samples[2] == (recovered+x*x*quadratic) % modulus
    return recovered, samples


def recover_native_fixture(directions, weights, plus_counts):
    modulus = NATIVE_MODULUS
    tree, amplitude = amplitude_read(directions, weights)
    ref, conjugate_ref = REFERENCE, FULL ^ REFERENCE
    order = partition(ref)
    hodges = hodges_mhv(tuple(directions[i] for i in order), tuple(weights[i] for i in order))
    eh_ref = mod_complex(hodges, modulus)
    eh_conjugate = mod_complex(sp.conjugate(hodges), modulus)
    assert tree(ref, ref, 1) == eh_ref and tree(conjugate_ref, conjugate_ref, 1) == eh_conjugate
    assert eh_ref % PRIME != 0 and eh_conjugate % PRIME != 0
    assert tree(0, 0, 1) == 0
    reference_template = contact_row(tuple(directions[i] for i in order), 6)
    reference_shift = sp.expand(2*INJECTION*prod(e**2 for e in weights)*
                                sum(a*b for a, b in zip(reference_template, COEFFICIENTS[6])))
    phase_anchor_ratio = sp.cancel(sp.expand(reference_shift*sp.conjugate(reference_shift))/
                                   sp.expand(hodges*sp.conjugate(hodges)))
    assert phase_anchor_ratio < Q(1, 100)
    unit = as_residue(2*prod(e**2 for e in weights)/2**18) % modulus
    rows = {1: [], -1: []}
    certificates = []
    for branch, golden in enumerate(golden_roots(PRIME, NATIVE_DIGITS)):
        nodes_by_count = {n: phase_nodes(golden, n, modulus) for n in (3, 6, 18)}
        cases = []
        for sign in (1, -1):
            mirror_nodes = nodes_by_count[18]
            mirror = native_cycle(amplitude, ref, conjugate_ref, mirror_nodes, sign)
            test_phase = mirror_nodes[1]
            direct_conjugate = amplitude(conjugate_ref, ref, pow(test_phase, -1, modulus), sign)
            assert direct_conjugate == (amplitude(ref, conjugate_ref, test_phase, sign)
                                        *pow(test_phase, -8, modulus)) % modulus
            root_conjugate = rooted_square(mirror["positive_sideband"], eh_conjugate, modulus)
            root = rooted_square(mirror["negative_sideband"], eh_ref, modulus)
            assert root == amplitude(ref, ref, 1, sign)
            assert root_conjugate == amplitude(conjugate_ref, conjugate_ref, 1, sign)
            mirror_linear, mirror_scales = golden_rate_dilation(
                (eh_conjugate, eh_conjugate), (root_conjugate-eh_conjugate, root_conjugate-eh_conjugate),
                golden,
            )
            shift_bar = mirror_linear*pow(2*eh_conjugate, -1, modulus) % modulus
            assert shift_bar == (root_conjugate-eh_conjugate) % modulus
            mirror["normalized_golden_scale_reads"] = mirror_scales
            fits = {}
            for plus_count in plus_counts:
                target = target_mask(plus_count)
                distance = (ref ^ target).bit_count()
                count = 3 if distance == 1 else 6
                sample = native_cycle(amplitude, ref, target, nodes_by_count[count], sign)
                restored = sample["positive_sideband"]*pow(root_conjugate, -1, modulus) % modulus
                restored_bar = sample["negative_sideband"]*pow(root, -1, modulus) % modulus
                assert restored == amplitude(target, target, 1, sign)
                conjugate_target = FULL ^ target
                assert restored_bar == amplitude(conjugate_target, conjugate_target, 1, sign)
                tree_value = tree(target, target, 1)
                tree_bar = tree(conjugate_target, conjugate_target, 1)
                residual = (restored-tree_value) % modulus
                residual_bar = (restored_bar-tree_bar) % modulus
                linear, scale_reads = golden_rate_dilation(
                    (tree_value, eh_conjugate), (residual, shift_bar), golden,
                )
                rate_only_residual = (linear-tree_value*shift_bar)*pow(eh_conjugate, -1, modulus) % modulus
                assert rate_only_residual == residual
                assert residual % PRIME == residual_bar % PRIME == 0
                contact = (residual//PRIME)*pow(unit, -1, modulus//PRIME) % (modulus//PRIME)
                contact_bar = (residual_bar//PRIME)*pow(unit, -1, modulus//PRIME) % (modulus//PRIME)
                design = contact_row(directions, plus_count)
                predicted = sign*sum(a*b for a, b in zip(design, COEFFICIENTS[plus_count]))
                expected = mod_complex(sp.expand(predicted), modulus//PRIME)
                expected_bar = mod_complex(sp.expand(sp.conjugate(predicted)), modulus//PRIME)
                assert (contact, contact_bar) == (expected, expected_bar), (
                    plus_count, sign, residual, residual_bar, unit, contact, contact_bar, expected, expected_bar,
                )
                sample.update({"restored_amplitude": restored, "restored_conjugate": restored_bar,
                               "tree_amplitude": tree_value, "tree_conjugate": tree_bar,
                               "normalized_golden_scale_reads": scale_reads,
                               "contact_from_golden_rate_dilation": rate_only_residual,
                               "contact_after_removed_common_factors": [contact, contact_bar]})
                if plus_count == 8:
                    intermediate = [s for s, power in variants(ref, target) if power == 1]
                    assert all(amplitude(s, s, 1, sign) == 0 for s in intermediate)
                    three = native_cycle(amplitude, ref, target, nodes_by_count[3], sign)
                    assert three["positive_sideband"] == sample["positive_sideband"]
                    assert three["negative_sideband"] == sample["negative_sideband"]
                    sample["three_step_control_with_empty_intermediate_sector"] = three
                fits[str(plus_count)] = sample
                if branch == 0:
                    rows[sign].append((plus_count, design, contact, contact_bar))
            cases.append({"injection_sign": sign, "mirror": mirror, "restored_reference": root,
                          "restored_reference_conjugate": root_conjugate, "targets": fits})
        certificates.append({"golden_root": golden, "phase_nodes": nodes_by_count, "cases": cases})
    return {"kinematics": fixture_info(directions, weights),
            "rounds": certificates, "Hodges_reference": str(hodges),
            "reference_tree_residues": [eh_ref, eh_conjugate],
            "reference_shift_to_Einstein_amplitude": float(sp.sqrt(phase_anchor_ratio)),
            "distinct_metric_current_solves": tree.cache_info().currsize}, rows


def invert_contacts(rows, sign):
    reconstructed = {}
    modulus = NATIVE_MODULUS//PRIME
    imag_unit = imaginary_109(modulus)
    inverse_two = pow(2, -1, modulus)
    inverse_two_i = pow(2*imag_unit, -1, modulus)
    determinants = {}
    for count in SECTORS:
        selected = [row for row in rows if row[0] == count]
        design = [[mod_complex(element, modulus) for element in row[1]] for row in selected]
        design_bar = [[mod_complex(sp.conjugate(element), modulus) for element in row[1]]
                      for row in selected]
        fitted = solve_mod_prime_power(design, [row[2] for row in selected], PRIME, NATIVE_DIGITS-1)
        fitted_bar = solve_mod_prime_power(design_bar, [row[3] for row in selected], PRIME, NATIVE_DIGITS-1)
        fitted_real = [(a+b)*inverse_two % modulus for a, b in zip(fitted, fitted_bar)]
        fitted_imag = [(a-b)*inverse_two_i % modulus for a, b in zip(fitted, fitted_bar)]
        assert fitted_real == [as_residue(sign*sp.re(a)) % modulus for a in COEFFICIENTS[count]]
        assert fitted_imag == [as_residue(sign*sp.im(a)) % modulus for a in COEFFICIENTS[count]]
        reconstructed[count] = [fitted_real, fitted_imag]
        determinants[count] = [int(sp.Matrix(matrix).det()) % PRIME for matrix in (design, design_bar)]
    value = sign*(2*sp.re(COEFFICIENTS[8][0])-2*sp.re(COEFFICIENTS[6][0])+COEFFICIENTS[4][0])/48**4
    residue = (2*reconstructed[8][0][0]-2*reconstructed[6][0][0]+reconstructed[4][0][0])
    residue = residue*pow(48**4, -1, modulus) % modulus
    assert residue == as_residue(value) % modulus
    return {"coefficient_residues": reconstructed, "residue_precision": modulus,
            "injected_J4_before_common_injection_factor": str(value), "recovered_J4_residue": residue,
            "direct_and_conjugate_determinants_mod_109": determinants}


def four_digit_controls():
    eps = Q(PRIME, 2**18)
    reference0 = Q(13, 11)+I/7
    reference = reference0+eps*(Q(1, 5)-I/19)
    zs = [reference, Q(1, 3)+I, -2+I/5, Q(4, 7)-I/9]
    mirror = zs+[Q(-3, 19)]+list(map(sp.conjugate, reversed(zs)))
    result = []
    for golden in golden_roots(PRIME, DIGITS):
        nodes = phase_nodes(golden, 18, MODULUS)
        coeff = [mod_complex(z, MODULUS) for z in mirror]
        powers = [sum(a*pow(node, k, MODULUS) for k, a in enumerate(coeff)) % MODULUS for node in nodes]
        rates = [y*y*pow(node, -8, MODULUS) % MODULUS for y, node in zip(powers, nodes)]
        sideband = harmonic(rates, nodes, 8, MODULUS)
        recovered = rooted_square(sideband, mod_complex(sp.conjugate(reference0), MODULUS), MODULUS)
        assert recovered == mod_complex(sp.conjugate(reference), MODULUS)
        quadrature_four = phase_nodes(golden, 4, MODULUS)
        quadrature_six = phase_nodes(golden, 6, MODULUS)
        imaginary = imaginary_109(MODULUS)
        def reads(orbit):
            return [(2+imaginary*(pow(z, 2, MODULUS)-pow(z, -2, MODULUS))) % MODULUS for z in orbit]
        assert reads(quadrature_four) == [2]*4
        assert harmonic(reads(quadrature_six), quadrature_six, 2, MODULUS) == imaginary
        result.append({"golden_root": golden, "mirror_square": sideband,
                       "recovered_reference_conjugate": recovered,
                       "four_step_aliased_rates": reads(quadrature_four),
                       "six_step_signed_sideband": imaginary})
    return result


def floating_noise_control():
    # A displaced complex reference, a generic intermediate, and a signed target.
    reference0, reference, target = 1.3-0.2j, 1.2-0.25j, -0.37+0.49j
    mirror = [reference, -0.4+0.3j, 0.53-0.15j, -0.02+0.19j, .53]
    mirror += [a.conjugate() for a in reversed(mirror[:-1])]
    target_cube = [reference, .91+.14j, target]
    delta = 1e-5

    def noisy_harmonic(coefficient, count, order):
        theta = 2*np.pi*np.arange(count)/count
        values = abs(np.polynomial.polynomial.polyval(np.exp(1j*theta), coefficient))**2
        values += delta*np.cos((order+0.37)*theta)
        return np.mean(values*np.exp(-1j*order*theta))

    estimate = noisy_harmonic(mirror, 18, 8).conjugate()**0.5
    if (estimate*reference0.conjugate()).real < 0:
        estimate = -estimate
    recovered = noisy_harmonic(target_cube, 6, 2)/estimate.conjugate()
    bound = (delta+abs(target)*delta/abs(reference))/np.sqrt(abs(reference)**2-delta)
    assert abs(recovered-target) <= bound
    return {"uniform_normalized_rate_error": delta, "amplitude_error": float(abs(recovered-target)),
            "amplitude_error_bound": float(bound)}


def rate_fixtures(scale=MOMENTUM_SCALE):
    directions_a = (0, 1, I, 1-I, 2+I, -2-I, 3-2*I, -3+2*I)
    energies_a = (1, 1, 1, -2, Q(-23, 16), Q(-7, 16), Q(15, 16), Q(-1, 16))
    directions_b = directions_a[:4]+(directions_a[4]-Q(1, 5),)+directions_a[5:]
    energies_b = (1, 1, 1, -2, Q(-4025, 2853), Q(-314, 951), Q(2426, 2853), Q(-104, 951))
    return ((directions_a, tuple(scale*e for e in energies_a)),
            (directions_b, tuple(scale*e for e in energies_b)))


def run():
    planar = [planar_fixture((0, 2, -1, 4, -3, 6, -5, 8)),
              planar_fixture((0, 1, -1, 3, -4, 6, -8, 9), 1)]
    order = partition(REFERENCE)
    planar_refs = [hodges_mhv(tuple(t[i] for i in order), tuple(e[i] for i in order))
                   for t, e in planar]
    assert planar_refs == [0, 0]
    first, second = rate_fixtures()
    a, rows_a = recover_native_fixture(*first, (8, 6, 5, 4))
    b, rows_b = recover_native_fixture(*second, (8, 6))
    inverse = {sign: invert_contacts(rows_a[sign]+rows_b[sign], sign) for sign in (1, -1)}
    return {"scope": "Polarized four-to-four vacuum Einstein tree rates with injected real local contacts.",
            "physical_coupling_estimate": None, "native_modulus": NATIVE_MODULUS,
            "common_injection_factor": str(INJECTION), "minus_legs_of_reference": [6, 8],
            "common_momentum_scale": str(MOMENTUM_SCALE), "planar_reference_control": list(map(str, planar_refs)),
            "first_geometry": a, "second_geometry": b, "inverse": inverse,
            "four_digit_phase_controls": four_digit_controls(), "floating_noise_control": floating_noise_control()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    result = run()
    with args.report.open("x") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")
