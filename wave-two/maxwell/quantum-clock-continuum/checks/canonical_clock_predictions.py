"""Verify the canonical clock-response identities in golden and Maxwell examples."""

import json
from math import log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, eigvalsh

from quantum_clock_continuum import COUPLING, operators


def positive_root(matrix):
    eigenvalues, basis = eigh(matrix, check_finite=False)
    assert eigenvalues[0] > 0
    return (basis*np.sqrt(eigenvalues))@basis.T


def ground_width(a, b):
    root = positive_root(a-b)
    inverse = np.linalg.inv(root)
    return inverse@positive_root(root@(a+b)@root)@inverse


def overlap_loss(width, other):
    inverse = np.linalg.inv(positive_root(width))
    eigenvalues = eigvalsh(inverse@other@inverse, check_finite=False)
    logarithmic_widths = np.log(eigenvalues)
    return float(-np.expm1(-np.log1p(2*np.sinh(logarithmic_widths/4)**2).sum()))


def canonical_response(a, b, a_prime, b_prime):
    """Differentiate W(A-B)W=A+B, then read the pair tangent."""
    width = ground_width(a,b)
    root = positive_root(width)
    inverse = np.linalg.inv(root)
    energy, basis = eigh(root@(a-b)@root, check_finite=False)
    gap = energy[:,None]+energy
    perturbation = inverse@(a_prime+b_prime)@inverse-root@(a_prime-b_prime)@root
    tangent = -(basis.T@perturbation@basis)/(2*gap)
    weights = abs(tangent)**2/2
    metric = float(weights.sum())
    inertia = float(2*np.sum(weights/gap))
    lightest_gap = float(gap.min())

    def imaginary_frequency_inertia(xi):
        return float(2*np.sum(weights*gap/(gap**2+xi**2)))

    reconstructed, error = quad(imaginary_frequency_inertia,0,np.inf,epsabs=2e-15,epsrel=2e-11)
    return width, {
        "metric_from_canonical_tangent": metric,
        "zero_frequency_inertia": inertia,
        "metric_from_integrated_imaginary_frequency_inertia": reconstructed/pi,
        "quadrature_error_estimate": error/pi,
        "pair_gap_lower_bound": lightest_gap,
        "static_susceptibility_magnitude": float(2*np.sum(weights*gap)),
    }


def golden_check():
    phi = (1+sqrt(5))/2
    squeeze_rate = 2*log(phi)
    # H_s has position stiffness exp(-2 r) and inverse kinetic coefficient exp(+2 r).
    one, zero = np.ones((1,1)), np.zeros((1,1))
    width, result = canonical_response(one,zero,zero,-2*squeeze_rate*one)
    exact_metric = squeeze_rate**2/2
    assert abs(result["metric_from_canonical_tangent"]-exact_metric) < 1e-14
    assert abs(result["zero_frequency_inertia"]-exact_metric) < 1e-14
    single_step_overlap = 1-overlap_loss(width,np.array([[np.exp(-2*squeeze_rate)]]))
    assert abs(single_step_overlap-2/3) < 1e-14
    return {"squeeze_rate": squeeze_rate, "unit_frequency_reference": result,
            "one_golden_step_squared_vacuum_overlap": single_step_overlap}


def maxwell_check():
    _, frequency, number, pair = operators(2)
    reference = 0.5
    a, b = np.diag(frequency)+COUPLING*reference*number, COUPLING*reference*pair
    a_prime, b_prime = COUPLING*number, COUPLING*pair
    width, result = canonical_response(a,b,a_prime,b_prime)
    _, double_gap = canonical_response(2*a,2*b,2*a_prime,2*b_prime)
    overlap_rows = []
    for step in (0.2,0.1,0.05):
        losses = [overlap_loss(width,ground_width(a+sign*step*a_prime,b+sign*step*b_prime))
                  for sign in (1,-1)]
        overlap_rows.append({"step": step, "losses": losses,
                             "metric_from_overlap": sum(losses)/(2*step*step)})
    assert abs(overlap_rows[-1]["metric_from_overlap"]/result["metric_from_canonical_tangent"]-1) < 2e-6
    assert abs(result["metric_from_integrated_imaginary_frequency_inertia"]/
               result["metric_from_canonical_tangent"]-1) < 1e-9
    assert abs(double_gap["metric_from_canonical_tangent"]/result["metric_from_canonical_tangent"]-1) < 1e-12
    assert abs(2*double_gap["zero_frequency_inertia"]/result["zero_frequency_inertia"]-1) < 1e-12
    return {"mode_cutoff": 2, "polarized_modes": len(frequency), "reference_q": reference,
            "canonical_result": result, "same_map_double_energy_scale": double_gap,
            "ground_state_overlap_controls": overlap_rows}


if __name__ == "__main__":
    print(json.dumps({"golden_squeeze": golden_check(), "maxwell": maxwell_check()},indent=2,sort_keys=True))
