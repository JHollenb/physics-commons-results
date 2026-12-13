#!/usr/bin/env python3
"""Small, dependency-free replay of the conservative noisy-snapshot bound."""

import json
import math


def certificate(omega, gap, lipschitz, period, mesh_radius, noise, branch_gap):
    E = 2.0 * noise + 2.0 * lipschitz * period * mesh_radius
    alpha = 2.0 * math.asin(E / 2.0) if E < 2.0 else math.inf
    return {
        "E": E,
        "alpha": alpha,
        "endpoint_gap_ok": bool(alpha < branch_gap),
        "interior_gap_ok": bool(omega * gap + alpha < math.pi),
        "certified_same_winding": bool(alpha < branch_gap and omega * gap + alpha < math.pi),
    }


def main():
    exact = certificate(1.0, math.pi * 0.9, 0.0, 2.0 * math.pi, 0.0, 0.0, math.pi)
    noisy = certificate(1.0, 2.0, 0.01, 4.0, 0.1, 0.02, 1.0)
    equality = certificate(1.0, math.pi, 0.0, 2.0 * math.pi, 0.0, 0.0, math.pi)
    assert exact["certified_same_winding"]
    assert noisy["certified_same_winding"]
    assert not equality["certified_same_winding"]
    out = {"exact_subthreshold": exact, "noisy_example": noisy, "equality_case": equality}
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
