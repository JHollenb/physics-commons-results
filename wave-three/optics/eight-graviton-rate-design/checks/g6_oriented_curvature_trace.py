"""Reconstruct specified Weyl-invariant trace couplings on a Kerr reference."""

import json
from fractions import Fraction as Q

import numpy as np
import sympy as sp

from g5_coupling_calibration import kerr_j


def kerr_i(spin, radius, cosine):
    """I M^4 in the same dimensionless Kerr chart as kerr_j."""
    radial_square = radius ** 2
    projected_spin_square = (spin * cosine) ** 2
    return (
        48 * (radial_square - projected_spin_square)
        * (radial_square ** 2 - 14 * radial_square * projected_spin_square + projected_spin_square ** 2)
        / (radial_square + projected_spin_square) ** 6
    )


def trace_row(i, j):
    """Trace templates ordered by their separation into mirror sums and differences."""
    return [1, 2 * i ** 2, 6 * i ** 4, 2 * j ** 2, 6 * i ** 2 * j ** 2, 6 * j ** 4,
            2 * i * j, 6 * i ** 3 * j, 6 * i * j ** 3]


def trace_at(i, j, coefficients):
    return sum(template * coefficient for template, coefficient in zip(trace_row(i, j), coefficients))


def normalized_condition(matrix):
    array = np.asarray(matrix, dtype=float)
    return float(np.linalg.cond(array / np.linalg.norm(array, axis=0)))


def main():
    spin = Q(4, 5)
    equator_radii = [Q(5, 2), Q(3), Q(4)]
    pair_coordinates = [(Q(5, 2), Q(3, 5)), (Q(3), Q(3, 5)), (Q(5, 2), Q(4, 5))]
    # The first coefficient is a shared trace offset, including 4 Lambda M^2.
    injected = [Q(1, 1000), Q(1, 5000), Q(-1, 100), Q(1, 10000), Q(-1, 150),
                Q(1, 50), Q(-1, 20000), Q(1, 75), Q(1, 125)]
    equator = [(kerr_i(spin, r, 0), Q(0)) for r in equator_radii]
    pairs = [(kerr_i(spin, r, c), kerr_j(spin, r, c)) for r, c in pair_coordinates]
    for (r, c), (i, j) in zip(pair_coordinates, pairs):
        assert i != 0 and j != 0
        assert kerr_i(spin, r, -c) == i and kerr_j(spin, r, -c) == -j

    equator_reads = [trace_at(i, j, injected) for i, j in equator]
    pair_reads = [[trace_at(i, j, injected), trace_at(i, -j, injected)] for i, j in pairs]
    equator_design = sp.Matrix([trace_row(i, j)[:3] for i, j in equator])
    pair_design = sp.Matrix([[2, 6 * i ** 2, 6 * j ** 2] for i, j in pairs])
    base = list(equator_design.inv() * sp.Matrix(equator_reads))

    offset, i_squared, i_fourth = base
    even_reads = [((north + south) / 2 - (offset + 2 * i_squared * i ** 2 + 6 * i_fourth * i ** 4)) / j ** 2
                  for (north, south), (i, j) in zip(pair_reads, pairs)]
    odd_reads = [(north - south) / (2 * i * j)
                 for (north, south), (i, j) in zip(pair_reads, pairs)]
    even = list(pair_design.inv() * sp.Matrix(even_reads))
    odd = list(pair_design.inv() * sp.Matrix(odd_reads))
    recovered = base + even + odd
    assert recovered == injected

    full_design = sp.Matrix(
        [trace_row(i, j) for i, j in equator]
        + [trace_row(i, sign * j) for i, j in pairs for sign in (1, -1)]
    )
    trace_reads = equator_reads + [read for pair in pair_reads for read in pair]
    inverse = full_design.inv()
    assert list(inverse * sp.Matrix(trace_reads)) == recovered
    unsigned_design = full_design[:, :6]
    assert unsigned_design.rank() == 6
    odd_changes = full_design[:, 6:] * sp.Matrix(odd)
    for n in range(3, len(trace_reads), 2):
        assert odd_changes[n] == -odd_changes[n + 1]

    radius, cosine = Q(11, 4), Q(-7, 10)
    i, j = kerr_i(spin, radius, cosine), kerr_j(spin, radius, cosine)
    held_out = trace_at(i, j, injected)
    assert trace_at(i, j, recovered) == held_out
    keys = ["offset", "I2", "I4", "J2", "I2_J2", "J4", "I_J", "I3_J", "I_J3"]
    worst_case_error_gains = [sum(abs(weight) for weight in inverse.row(row)) for row in range(inverse.rows)]
    print(json.dumps({
        "status": "synthetic trace calibration at a Kerr reference",
        "physical_estimate": None,
        "spin_over_mass": float(spin),
        "dimensionless_fitted_coefficients_exact": dict(zip(keys, map(str, recovered))),
        "design_rank": 9,
        "rank_of_mirror_even_templates": 6,
        "column_normalized_condition_number": normalized_condition(full_design),
        "maximum_coefficient_error_per_unit_uniform_trace_error": dict(zip(keys, map(float, worst_case_error_gains))),
        "uniform_trace_error_for_sign_of_injected_J4": float(abs(injected[5]) / worst_case_error_gains[5]),
        "equatorial_radii_over_mass": list(map(str, equator_radii)),
        "equatorial_trace_reads": list(map(float, equator_reads)),
        "mirror_pair_coordinates_r_over_M_and_cosine": [[str(r), str(c)] for r, c in pair_coordinates],
        "trace_reads_plus_minus": [[float(v) for v in pair] for pair in pair_reads],
        "held_out_r_over_M_and_cosine": [str(radius), str(cosine)],
        "held_out_trace": float(held_out),
        "held_out_error": "0",
    }, indent=2))


if __name__ == "__main__":
    main()
