#!/usr/bin/env python3
"""Portable exact checks for the Bell-record subgroup baseline.

The checks use only the finite module Z_N^2 and integer arithmetic.  They
independently replay the radical decomposition for all canonical subgroups
generated at N=2,...,10, plus 21 N=12 controls, and the gcd/Lucas kernel
formula for a collection of small SL(2,Z) clocks and primitive readout rows.
"""

from itertools import combinations
from math import gcd, isqrt
import json


def add(a, b, n):
    return ((a[0] + b[0]) % n, (a[1] + b[1]) % n)


def symplectic(a, b, n):
    return (a[0] * b[1] - a[1] * b[0]) % n


def generated(generators, n):
    subgroup = {(0, 0)}
    todo = [(0, 0)]
    while todo:
        x = todo.pop()
        for generator in generators:
            y = add(x, generator, n)
            if y not in subgroup:
                subgroup.add(y)
                todo.append(y)
    return frozenset(subgroup)


def all_canonical_subgroups(n):
    labels = [(a, b) for a in range(n) for b in range(n)]
    result = {generated([g], n) for g in labels}
    result.update(generated(pair, n) for pair in combinations(labels, 2))
    return sorted(result, key=lambda subgroup: (len(subgroup), tuple(sorted(subgroup))))


def is_commuting(subgroup, n):
    return all(symplectic(a, b, n) == 0 for a, b in combinations(subgroup, 2))


def element_order(label, n):
    x = (0, 0)
    for order in range(1, n * n + 1):
        x = add(x, label, n)
        if x == (0, 0):
            return order
    raise AssertionError("finite-group order search exceeded the module size")


def is_cyclic(subgroup, n):
    return any(element_order(label, n) == len(subgroup) for label in subgroup)


def radical_invariants(subgroup, n):
    module = [(a, b) for a in range(n) for b in range(n)]
    perp = frozenset(
        label
        for label in module
        if all(symplectic(label, element, n) == 0 for element in subgroup)
    )
    radical = subgroup & perp
    order_k = len(subgroup)
    order_r = len(radical)
    quotient_order = order_k // order_r
    ell = isqrt(quotient_order)
    assert ell * ell == quotient_order
    assert n % (order_r * ell) == 0
    multiplicity = n // (order_r * ell)
    assert len(perp) * order_k == n * n
    return {
        "N": n,
        "K": order_k,
        "K_perp": len(perp),
        "R": order_r,
        "ell": ell,
        "m": multiplicity,
        "commuting": is_commuting(subgroup, n),
        "cyclic": is_cyclic(subgroup, n),
    }


def matrix_multiply(left, right, n):
    return tuple(
        tuple(
            sum(left[i][k] * right[k][j] for k in range(2)) % n
            for j in range(2)
        )
        for i in range(2)
    )


def matrix_power(matrix, exponent, n):
    result = ((1, 0), (0, 1))
    base = tuple(tuple(entry % n for entry in row) for row in matrix)
    while exponent:
        if exponent & 1:
            result = matrix_multiply(result, base, n)
        base = matrix_multiply(base, base, n)
        exponent >>= 1
    return result


def row_action(row, matrix, n):
    return (
        (row[0] * matrix[0][0] + row[1] * matrix[1][0]) % n,
        (row[0] * matrix[0][1] + row[1] * matrix[1][1]) % n,
    )


def kernel_of_rows(rows, n):
    return frozenset(
        (x, y)
        for x in range(n)
        for y in range(n)
        if all((row[0] * x + row[1] * y) % n == 0 for row in rows)
    )


def lucas(P, index):
    previous, current = 0, 1
    for _ in range(index):
        previous, current = current, P * current - previous
    return previous


def gcd_lucas_replay():
    clocks = (
        ((1, 1), (0, 1)),
        ((1, 0), (1, 1)),
        ((2, 1), (1, 1)),
        ((1, 2), (1, 3)),
        ((2, -1), (-1, 1)),
    )
    schedules = ((0,), (0, 1), (0, 2), (0, 3), (0, 2, 5), (0, 4, 10))
    checked = 0
    for n in range(2, 10):
        for clock in clocks:
            assert clock[0][0] * clock[1][1] - clock[0][1] * clock[1][0] == 1
            P = clock[0][0] + clock[1][1]
            for a in range(n):
                for b in range(n):
                    if gcd(gcd(a, b), n) != 1:
                        continue
                    row = (a, b)
                    beta = row[0] * (row[0] * clock[0][1] + row[1] * clock[1][1]) - row[1] * (
                        row[0] * clock[0][0] + row[1] * clock[1][0]
                    )
                    for schedule in schedules:
                        rows = [
                            row_action(row, matrix_power(clock, tick, n), n)
                            for tick in schedule
                        ]
                        unresolved = kernel_of_rows(rows, n)
                        positive_ticks = schedule[1:]
                        gap = 0
                        for tick in positive_ticks:
                            gap = gcd(gap, tick)
                        predicted = gcd(n, beta * lucas(P, gap))
                        assert len(unresolved) == predicted
                        assert is_cyclic(unresolved, n)
                        checked += 1
    return checked


def main():
    cases = []
    for n in range(2, 11):
        cases.extend((n, subgroup) for subgroup in all_canonical_subgroups(n))

    n12 = all_canonical_subgroups(12)
    noncommuting = [subgroup for subgroup in n12 if not is_commuting(subgroup, 12)]
    commuting = [subgroup for subgroup in n12 if is_commuting(subgroup, 12)]
    cases.extend((12, subgroup) for subgroup in noncommuting[:19])
    cases.extend((12, subgroup) for subgroup in commuting[:2])
    assert len(cases) == 195

    invariants = [radical_invariants(subgroup, n) for n, subgroup in cases]
    noncommuting_count = sum(not item["commuting"] for item in invariants)
    assert noncommuting_count == 65

    controls = {
        "N2_full": radical_invariants(generated([(1, 0), (0, 1)], 2), 2),
        "N4_noncommuting": radical_invariants(generated([(2, 0), (0, 1)], 4), 4),
        "N4_isotropic_noncyclic": radical_invariants(generated([(2, 0), (0, 2)], 4), 4),
        "N6_cyclic_order_3": radical_invariants(generated([(2, 0)], 6), 6),
    }
    assert controls["N2_full"]["ell"] == 2 and controls["N2_full"]["m"] == 1
    assert controls["N4_noncommuting"]["R"] == 2
    assert controls["N4_isotropic_noncyclic"]["ell"] == 1
    assert controls["N6_cyclic_order_3"]["m"] == 2

    gcd_cases = gcd_lucas_replay()
    print(json.dumps({
        "verdict": "exact Bell-record subgroup and gcd/Lucas controls pass",
        "subgroup_cases": len(cases),
        "noncommuting_subgroup_cases": noncommuting_count,
        "gcd_lucas_cases": gcd_cases,
        "controls": controls,
        "meaning": {
            "ell": "sqrt(|K|/|R|)",
            "multiplicity_m": "N/sqrt(|K||R|)",
            "uniform_subgroup_entanglement": "E_D=E_C=E_N=log2(m)",
        },
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
