"""Standalone exact checks for the sharp-cutoff proof (Python 3.10+)."""

from fractions import Fraction
from itertools import product
import json
from math import gcd

from check_full_cutoffs import noncyclic_actions, pole_support, binary_prefix
from check_lens_cutoffs import prefix


def check_dihedral_slacks():
    # Bilinear slack polynomials in r, ell.  Express them in shifted
    # monomials on the allowed rectangles. Nonnegative coefficients
    # establish the inequalities throughout each rectangle.
    cases = (
        ("direct odd", 3, 3, lambda r, ell: (r - 2) * ell - r),
        ("direct even", 2, 3, lambda r, ell: (r - 1) * ell - r + 1),
        ("linked odd", 3, 2, lambda r, ell: (r - 2) * ell - r + 1),
        ("linked even", 2, 2, lambda r, ell: (r - 1) * ell - r + 1),
    )
    result = {}
    for name, r, ell, f in cases:
        z = f(r, ell)
        a = f(r + 1, ell) - z
        b = f(r, ell + 1) - z
        c = f(r + 1, ell + 1) - z - a - b
        assert min(z, a, b, c) >= 0
        for i, j in product(range(4), repeat=2):
            assert f(r + i, ell + j) == z + a * i + b * j + c * i * j
        result[name] = {"origin": [r, ell], "coefficients": [z, a, b, c],
                        "basis": ["1", "r-r0", "ell-ell0", "(r-r0)(ell-ell0)"]}
    return result


def verify_lens_weights(cap):
    checked = 0
    for order in range(3, cap + 1):
        for q in range(1, order):
            if gcd(q, order) != 1:
                continue
            cutoff = order + 4
            by_shell = [tuple(sum((a + sign * q * (j - a)) % order == 0 for a in range(1, j))
                              for sign in (1, -1)) for j in range(cutoff + 3)]
            spectrum = prefix(order, q, cutoff)
            for k, (positive, negative) in enumerate(spectrum):
                inner = sum(4 * (j > 0 and j % order == 0) + 2 * sum(by_shell[j]) + (j == 0)
                            for j in range(k, -1, -2))
                assert (positive, negative) == tuple(inner + 2 * n for n in by_shell[k + 2])
            checked += 1
    return checked

def verify_pole_support(cap):
    counts = {"one_sided": 0, "two_nontrivial_projections": 0}
    for order, _, pairs in noncyclic_actions(cap):
        if {b for _, b in pairs} == {0, Fraction(1, 2)}:
            counts["one_sided"] += 1
            if order == 8:
                assert binary_prefix(order, pairs, 2)[0] == (0, 3)
            continue
        counts["two_nontrivial_projections"] += 1
        w, v = pole_support(pairs)
        assert sum(w.values()) <= order // 2 and sum(v.values()) <= order // 2
    return counts

def check_witness(cap):
    reference = prefix(cap - 1, 1, cap - 3)
    rival = prefix(cap, 1, cap - 3)
    assert reference[:-1] == rival[:-1]
    assert reference[-1] != rival[-1]
    k = cap - 3
    # All other same-orientation homogeneous lenses are separated at k.
    assert all(prefix(p, 1, k)[k] != reference[k]
               for p in range(3, cap + 1) if p != cap - 1)
    return {"orders": [cap - 1, cap], "first_distinguishing_degree": k,
            "distinguishing_values": [reference[-1], rival[-1]]}


if __name__ == "__main__":
    report = {"nonnegative_dihedral_slacks": check_dihedral_slacks(),
              "lens_models_checked": verify_lens_weights(48),
              "pole_support_checked_through_512": verify_pole_support(512),
              "homogeneous_lens_witness": check_witness(128)}
    print(json.dumps(report, indent=2))
