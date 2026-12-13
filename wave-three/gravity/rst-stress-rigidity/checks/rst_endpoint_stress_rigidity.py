#!/usr/bin/env python3
"""Portable replay of the RST full-stress collar comparison.

This is a self-contained copy of the public numerical check.  It evaluates the
two moment-matched smooth collars, the adapted-energy square identity, and the
base-109 refinement used in the accompanying proof.  It is a finite floating
point replay, not an interval-arithmetic proof.
"""

import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit
from numpy.polynomial.legendre import leggauss


N = 240
M = 8.0
PULSE = -math.expm1(-4.0 * M)
BUMP_WIDTH = 0.25
EVAPORATION_ENDPOINT = 29.92055845832015
CANONICAL = N / (12.0 * math.pi)


def step(s):
    if s <= 0.0:
        return 0.0, 0.0, 0.0
    if s >= 1.0:
        return 1.0, 0.0, 0.0
    x = -1.0 / s + 1.0 / (1.0 - s)
    value = expit(x)
    first = 1.0 / s**2 + 1.0 / (1.0 - s)**2
    second = -2.0 / s**3 + 2.0 / (1.0 - s)**3
    slope = value * (1.0 - value)
    return (
        value,
        slope * first,
        slope * (second + (1.0 - 2.0 * value) * first**2),
    )


def quadrature(nodes, center, width):
    points, weights = leggauss(nodes)
    return center + width * points, width * weights


def bump(x):
    y = 1.0 - x**2
    result = np.zeros_like(y)
    interior = y > 0.0
    result[interior] = np.exp(-1.0 / y[interior])
    return result


def bump_derivative(x):
    y = 1.0 - x**2
    result = np.zeros_like(y)
    interior = y > 0.0
    result[interior] = -2.0 * x[interior] * np.exp(-1.0 / y[interior]) / y[interior] ** 2
    return result


def sample_collar(half_width, center, order, polarity=1):
    cuts = sorted((-1.0, 0.0, 1.0, center - BUMP_WIDTH, center + BUMP_WIDTH))
    s, weights = np.concatenate(
        [
            quadrature(order, (left + right) / 2.0, (right - left) / 2.0)
            for left, right in zip(cuts[:-1], cuts[1:], strict=True)
        ],
        axis=1,
    )
    delta = half_width * s
    log_rise = np.log1p(PULSE * np.expm1(delta))
    early_slope = PULSE * np.exp(delta - log_rise)
    steps = np.array([step((point + 1.0) / 2.0)[:2] for point in s])
    taper, taper_derivative = 1.0 - steps[:, 0], -steps[:, 1] / 2.0
    base_slope = taper * early_slope + taper_derivative * log_rise / half_width
    base_slope_scaled = math.sqrt(half_width) * base_slope
    original_slope_scaled = math.sqrt(half_width) * early_slope * (s < 0.0)
    argument = (s - center) / BUMP_WIDTH
    spike_slope = bump_derivative(argument) / BUMP_WIDTH
    a = weights @ spike_slope**2
    b = weights @ (spike_slope * base_slope_scaled)
    c = weights @ (base_slope_scaled**2 - original_slope_scaled**2)
    amplitude = polarity * (PULSE - c) / (
        polarity * b + math.sqrt(b * b + a * (PULSE - c))
    )
    slope_scaled = base_slope_scaled + amplitude * spike_slope
    slope_square_difference = slope_scaled**2 - original_slope_scaled**2
    trace_difference = (
        (taper - (s < 0.0)) * log_rise
        + math.sqrt(half_width) * amplitude * bump(argument)
    )
    mass_error_times_four = weights @ slope_square_difference - PULSE
    centered_weighted_error_over_half_width = weights @ (
        np.expm1(delta) / half_width * slope_square_difference
        + 2.0 * np.exp(delta) * trace_difference
    )
    return {
        "dimensionless_center": center,
        "amplitude_before_square_root_of_half_width": amplitude,
        "four_times_unweighted_mass_residual": float(mass_error_times_four),
        "weighted_minus_unweighted_residual_over_half_width": float(
            centered_weighted_error_over_half_width
        ),
    }


def solve_profile(width, polarity):
    center = brentq(
        lambda value: sample_collar(width, value, 64, polarity)[
            "weighted_minus_unweighted_residual_over_half_width"
        ],
        -0.35,
        0.35,
        xtol=1e-14,
    )
    result = sample_collar(width, center, 120, polarity)
    assert abs(result["weighted_minus_unweighted_residual_over_half_width"]) < 1e-12
    assert abs(result["four_times_unweighted_mass_residual"]) < 1e-12
    return center, result["amplitude_before_square_root_of_half_width"]


def read_pair(depth, order):
    width = 109.0 ** (-depth)
    center, amplitude = solve_profile(width, 1)
    other_center, other_amplitude = solve_profile(width, -1)
    cuts = sorted(
        (
            -1.0,
            0.0,
            1.0,
            center - BUMP_WIDTH,
            center + BUMP_WIDTH,
            other_center - BUMP_WIDTH,
            other_center + BUMP_WIDTH,
        )
    )
    s, ds = np.concatenate(
        [
            quadrature(order, (left + right) / 2.0, (right - left) / 2.0)
            for left, right in zip(cuts[:-1], cuts[1:], strict=True)
        ],
        axis=1,
    )
    offsets = width * s
    early = np.log1p(PULSE * np.expm1(offsets))
    early_slope = PULSE * np.exp(offsets - early)
    steps = np.array([step((point + 1.0) / 2.0)[:2] for point in s])
    taper, taper_derivative = 1.0 - steps[:, 0], -steps[:, 1] / 2.0
    base = taper * early
    base_slope_times_sqrt_width = (
        taper * early_slope + taper_derivative * early / width
    ) * math.sqrt(width)

    def profile(spike_center, spike_amplitude):
        x = (s - spike_center) / BUMP_WIDTH
        return (
            base + math.sqrt(width) * spike_amplitude * bump(x),
            base_slope_times_sqrt_width
            + spike_amplitude * bump_derivative(x) / BUMP_WIDTH,
        )

    log_relative, gradient = profile(center, amplitude)
    _, other_gradient = profile(other_center, other_amplitude)
    scale = np.exp(log_relative)
    clock_width_times_exp32 = width * (ds @ (1.0 / scale))
    energy_over_canonical_exp32 = ds @ (scale * (other_gradient - gradient) ** 2) / 4.0
    signed_kinetic = ds @ (scale * (other_gradient**2 - gradient**2)) / 4.0
    signed_improvement = -ds @ (scale * gradient * (other_gradient - gradient)) / 2.0
    square_residual = abs(
        signed_kinetic + signed_improvement - energy_over_canonical_exp32
    )
    assert square_residual < 1e-13
    entropy_budget = (
        2.0
        * math.pi
        * CANONICAL
        * clock_width_times_exp32
        * energy_over_canonical_exp32
    )
    early_log_slope = 4.0 * M + math.log1p(PULSE * math.expm1(-width))
    prefix_energy = CANONICAL * (
        4.0 * M - early_log_slope + 1.0 - math.exp(-early_log_slope)
    ) / 4.0
    prefix_budget = 2.0 * math.pi * (2.0 * width) * prefix_energy
    return {
        "base_109_depth": depth,
        "bondi_half_width": width,
        "adapted_clock_interval": float(clock_width_times_exp32 * math.exp(-4.0 * M)),
        "matched_profile_excess_adapted_energy": 0.0,
        "opposite_profile_adapted_energy_in_canonical_units": float(
            CANONICAL * math.exp(4.0 * M) * energy_over_canonical_exp32
        ),
        "opposite_profile_information_budget": float(entropy_budget),
        "opposite_profile_information_budget_over_bondi_half_width": float(
            entropy_budget / width
        ),
        "information_budget_from_hawking_prefix_and_mass_only": float(prefix_budget),
        "prefix_simulation_operational_error_upper_bound": float(
            math.sqrt(-math.expm1(-prefix_budget))
        ),
        "square_identity_absolute_residual": float(square_residual),
    }


def main():
    rows = []
    key = "opposite_profile_information_budget_over_bondi_half_width"
    for depth in range(1, 7):
        coarse = read_pair(depth, 64)
        fine = read_pair(depth, 96)
        assert abs(coarse[key] - fine[key]) < 2e-9
        rows.append(fine)
    assert abs(rows[-1][key] - N * PULSE / 3.0) < 2e-4
    reciprocal = math.exp(-4.0 * M)
    seam_mixing_coefficient = (1.0 - reciprocal) ** 2 / (4.0 * math.pi**2) * quad(
        lambda x: x / ((x + 1.0) ** 2 * (1.0 + x * reciprocal) ** 2),
        1.0,
        2.0,
    )[0]
    print(
        json.dumps(
            {
                "scope": "Positive outgoing conformal profiles matching both benchmark stress moments",
                "N": N,
                "M": M,
                "evaporation_endpoint": EVAPORATION_ENDPOINT,
                "logarithmic_shale_harmonic_coefficient_per_species": seam_mixing_coefficient,
                "limiting_opposite_profile_information_budget_over_bondi_half_width": N
                * PULSE
                / 3.0,
                "profiles": rows,
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
