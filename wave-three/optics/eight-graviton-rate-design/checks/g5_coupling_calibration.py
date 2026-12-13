"""Exact synthetic calibration of the J^4 coupling from small-diamond areas."""

import json
from fractions import Fraction as Q
from math import sqrt


def kerr_j(spin, radius, cosine):
    """J M^4 in Kerr, with a choice of spacetime orientation."""
    projected_spin = spin * cosine
    radial_square = radius ** 2
    spin_square = projected_spin ** 2
    return (96 * radius * projected_spin * (3 * radial_square - spin_square)
            * (radial_square - 3 * spin_square) / (radial_square + spin_square) ** 6)


def edge_area(duration, trace, quartic, sixth=0):
    """Synthetic A/A_flat, with duration and curvature in mass units."""
    return 1 - trace * duration ** 2 / 72 + quartic * duration ** 4 + sixth * duration ** 6


def extrapolate_slope(full_difference, half_difference, duration):
    return (16 * half_difference - full_difference) / (3 * duration ** 2)


def main():
    spin = Q(4, 5)
    cosine = Q(3, 5)
    duration = Q(1, 20)
    injected_coupling = Q(1, 50)
    injected_j_squared_coupling = Q(1, 10_000)
    common_trace = Q(1, 1000)
    area_sigma = 1e-12
    control_quartic = Q(1, 500)
    control_sixth = Q(-1, 1000)
    positions = [(Q(5, 2), Q(1, 1000), Q(1, 1000)), (Q(3), Q(-1, 1500), Q(1, 3000))]
    rows = []
    mixed_operator_reads = []
    for radius, quartic, sixth in positions:
        j = kerr_j(spin, radius, cosine)
        assert j != 0 and kerr_j(spin, radius, 0) == 0
        assert kerr_j(spin, radius, -cosine) == -j
        trace = common_trace + 6 * injected_coupling * j ** 4
        full, half = [edge_area(t, trace, quartic) - edge_area(t, common_trace, control_quartic)
                      for t in (duration, duration / 2)]
        slope = extrapolate_slope(full, half, duration)
        recovered = -12 * slope / j ** 4
        sixth_difference = sixth - control_sixth
        slope_with_sixth = extrapolate_slope(full + sixth_difference * duration ** 6,
                                            half + sixth_difference * (duration / 2) ** 6, duration)
        with_sixth = -12 * slope_with_sixth / j ** 4
        assert recovered == injected_coupling
        assert with_sixth - recovered == 3 * sixth_difference * duration ** 4 / j ** 4

        mixed_trace = trace + 2 * injected_j_squared_coupling * j ** 2
        mixed_full, mixed_half = [
            edge_area(t, mixed_trace, quartic) - edge_area(t, common_trace, control_quartic)
            for t in (duration, duration / 2)
        ]
        mixed_slope = extrapolate_slope(mixed_full, mixed_half, duration)
        mixed_operator_reads.append((j ** 2, -72 * mixed_slope / j ** 2))
        rows.append({
            "radius_over_mass": float(radius),
            "j_times_mass_to_four": float(j),
            "signal_ricci_scalar_times_mass_squared": float(trace - common_trace),
            "signal_fractional_area_at_full_duration": float(slope * duration ** 2),
            "fractional_area_differences": {"full_duration": float(full), "half_duration": float(half)},
            "fractional_area_differences_exact": {"full_duration": str(full), "half_duration": str(half)},
            "quartic_area_coefficients_exact": {"off_equator": str(quartic), "equator": str(control_quartic)},
            "sixth_area_coefficients_exact": {"off_equator": str(sixth), "equator": str(control_sixth)},
            "recovered_lambda_over_mass_to_fourteen_exact": str(recovered),
            "bias_if_sixth_order_is_present": float(with_sixth - recovered),
            "lambda_over_mass_to_fourteen_sigma_from_independent_area_errors":
                4 * sqrt(514) * area_sigma / float(duration ** 2 * j ** 4),
            "lambda_over_mass_to_fourteen_if_j_squared_is_omitted": float(-12 * mixed_slope / j ** 4),
        })

    (x1, y1), (x2, y2) = mixed_operator_reads
    recovered_j_fourth = (y1 - y2) / (6 * (x1 - x2))
    recovered_j_squared = (y1 - 6 * recovered_j_fourth * x1) / 2
    assert recovered_j_fourth == injected_coupling and recovered_j_squared == injected_j_squared_coupling

    print(json.dumps({
        "status": "synthetic calibration only",
        "physical_lambda_m_to_fourteen": None,
        "physical_confidence_interval": None,
        "spin_over_mass": float(spin),
        "off_equator_cosine": float(cosine),
        "full_duration_over_mass": float(duration),
        "injected_lambda_over_mass_to_fourteen_exact": str(injected_coupling),
        "common_trace_times_mass_squared_exact": str(common_trace),
        "assumed_independent_sigma_per_fractional_area": area_sigma,
        "limitations": ["Kerr curvature used as the leading reference", "no measurement errors in J modelled"],
        "joint_operator_calibration": {
            "injected_j_squared_coupling_over_mass_to_six_exact": str(injected_j_squared_coupling),
            "recovered_j_squared_coupling_over_mass_to_six_exact": str(recovered_j_squared),
            "recovered_j_fourth_coupling_over_mass_to_fourteen_exact": str(recovered_j_fourth),
        },
        "rows": rows,
    }, indent=2))


if __name__ == "__main__":
    main()
