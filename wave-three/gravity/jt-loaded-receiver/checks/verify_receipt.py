#!/usr/bin/env python3
"""Check arithmetic and scope labels in the fixed C28 receipt.

This small checker validates the published baseline numbers and their rounding
relationships. It does not certify a continuum Choi sign.
"""

import json
from decimal import Decimal
from pathlib import Path


def main():
    path = Path(__file__).with_name("c28_receipt.json")
    data = json.loads(path.read_text())
    assert data["finite_grid_sign_is_not_continuum_certificate"] is True
    assert data["status"].startswith("finite-and-conditional")
    lo, hi = data["first_pair_parseval_mass_interval"]
    assert 0.0320120747413466 < lo < hi < 0.0320120747413471
    assert data["first_pair_action_norm_upper"] > 0.253029
    wlo, whi = data["finite_joint_W_interval"]
    assert data["joint_strict_pt_W_threshold"] == 3.47e-11
    assert 1.64047249e-10 <= wlo <= whi <= 1.64047251e-10
    target = data["scaled_coordinate_norm_target"]
    trial = data["degree18_trial_scaled_coordinate_norm"]
    tolerance = data["adverse_signed_change_tolerance"]
    assert abs((trial - tolerance) - target) < 1e-12
    assert data["gamma_sigma_upper"] > 0
    assert data["reciprocal_sigma"] > 0
    assert data["known_signed_charges_upper"] < data["remaining_adverse_return_budget"]
    spec_path = path.parent.parent / "receiver_spec.json"
    spec = json.loads(spec_path.read_text(), parse_float=Decimal)
    baseline = spec["finite_baseline_only"]
    plus_lo, plus_hi = baseline["finite_squared_norm_plus_interval"]
    minus_lo, minus_hi = baseline["finite_squared_norm_minus_interval"]
    kappa = Decimal(4) / 109
    a, b = 1 - kappa, 1 + kappa
    assert Decimal(str(wlo)) <= a * plus_lo - b * minus_hi
    assert a * plus_hi - b * minus_lo <= Decimal(str(whi))
    square_weight = Decimal("2.5")
    output_tolerance = baseline["joint_output_error_sufficient"]
    transferred_lower = (square_weight * a / (square_weight + a) * plus_lo
                         - square_weight * b / (square_weight - b) * minus_hi
                         - square_weight * output_tolerance**2)
    assert transferred_lower > Decimal("3.57e-11")
    print(json.dumps({
        "verdict": "baseline arithmetic valid; no continuum sign certified",
        "receiver": data["receiver"],
        "incident_threshold": data["incident_modulus_sufficient"],
        "scaled_target": target,
        "degree18_trial": trial,
        "adverse_tolerance": tolerance,
        "parseval_mass_interval": [lo, hi],
        "finite_joint_W_interval": [wlo, whi],
        "conditional_continuum_W_lower": str(transferred_lower),
        "continuum_status": "open",
    }, indent=2))


if __name__ == "__main__":
    main()
