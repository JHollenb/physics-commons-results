"""Compare the Maxwell vacuum metric, static subtraction, and dynamic clock inertia."""

import json
from math import sqrt

import numpy as np
from scipy.linalg import eigh, eigvalsh

from chronological_maxwell_focus import vacuum_cutoffs
from maxwell_clock_backreaction import FREQUENCY, aperture_parameters
from quantum_clock_continuum import COUPLING, INERTIA, operators
from quantum_maxwell_focus import modes


def vacuum_overlap_loss(frequency, number, pair, position):
    """Ground-state overlap with the free vacuum via its Gaussian position width."""
    a = np.diag(frequency)+COUPLING*position*number
    b = COUPLING*position*pair
    eigen, basis = eigh(a-b, check_finite=False)
    assert eigen[0] > 0
    root = (basis*np.sqrt(eigen))@basis.T
    inverse_root = (basis/np.sqrt(eigen))@basis.T
    positive, axes = eigh(root@(a+b)@root, check_finite=False)
    assert positive[0] > 0
    width = inverse_root@((axes*np.sqrt(positive))@axes.T)@inverse_root
    logarithmic_width = np.log(eigvalsh(width,check_finite=False))
    return float(-np.expm1(-np.log1p(2*np.sinh(logarithmic_width/4)**2).sum()))


def main():
    _, aperture_l2, gradient_l2 = aperture_parameters()
    inertia = INERTIA+1.5*COUPLING*aperture_l2
    stiffness = INERTIA*FREQUENCY**2-COUPLING*gradient_l2/2
    reference_frequency = sqrt(stiffness/inertia)
    assert reference_frequency < 2

    cutoffs = np.array([2,4,8,12])
    n, omega, direction, _ = modes(int(cutoffs[-1]))
    metric = COUPLING**2*vacuum_cutoffs(n,omega,direction,cutoffs,lambda f: 1/f**2)
    mass = 2*COUPLING**2*vacuum_cutoffs(n,omega,direction,cutoffs,lambda f: 1/f**3)
    driven = 2*COUPLING**2*vacuum_cutoffs(n,omega,direction,cutoffs,
                                           lambda f: 1/(f*(f*f-reference_frequency**2)))

    _, frequency, number, pair = operators(2)
    overlap = []
    for step in (0.4,0.2,0.1,0.05):
        losses = [vacuum_overlap_loss(frequency,number,pair,sign*step) for sign in (1,-1)]
        overlap.append({"step": step, "squared_overlap_losses": losses,
                        "symmetric_metric_estimate": sum(losses)/(2*step**2)})
    assert abs(overlap[-1]["symmetric_metric_estimate"]/metric[0]-1) < 2e-5

    print(json.dumps({
        "coupling": COUPLING,
        "calibrated_clock_inertia": inertia,
        "uncorrected_small_oscillation_frequency": reference_frequency,
        "pair_threshold_lower_bound": 2,
        "quantum_geometric_rows": [
            {"cutoff": int(k), "vacuum_metric_at_zero": float(g),
             "born_huang_scalar_at_zero": float(g/(2*inertia)),
             "adiabatic_inertia": float(dm), "dynamic_inertia_at_reference_frequency": float(dynamic)}
            for k,g,dm,dynamic in zip(cutoffs,metric,mass,driven)
        ],
        "independent_vacuum_overlap_cutoff_2": overlap,
    }, indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
