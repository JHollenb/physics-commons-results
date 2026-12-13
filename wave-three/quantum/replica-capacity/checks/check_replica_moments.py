"""Exact fixtures for flagged erasure channels with matching permutation moments."""

from fractions import Fraction
from math import lcm, prod


def signed_multiplicities(nodes):
    weights = [
        Fraction((-1) ** (len(nodes) - 1))
        / (node**2 * prod(node - other for other in nodes if other != node))
        for node in nodes
    ]
    scale = lcm(*(weight.denominator for weight in weights))
    return [int(scale * weight) for weight in weights]


def power_sum(spectrum, exponent):
    return sum(mult * value**exponent for value, mult in spectrum)


def fixture(max_order):
    epsilon = Fraction(1, 2)
    while True:
        nodes = [epsilon] + [Fraction(n) for n in range(1, max_order)]
        counts = signed_multiplicities(nodes)
        left = [(node, count) for node, count in zip(nodes, counts) if count > 0]
        right = [(node, -count) for node, count in zip(nodes, counts) if count < 0]
        left_trace = power_sum(left, 1)
        right_trace = power_sum(right, 1)
        if left_trace >= 3 * right_trace:
            break
        epsilon /= 2
    common = (left_trace - 3 * right_trace) / 2
    if common:
        left.append((common, 1))
        right.append((common, 1))
    total = power_sum(left, 1) + power_sum(right, 1)
    left = [(value / total, mult) for value, mult in left]
    right = [(value / total, mult) for value, mult in right]
    assert power_sum(left, 1) == Fraction(3, 4)
    assert power_sum(right, 1) == Fraction(1, 4)
    for order in range(2, max_order + 1):
        assert power_sum(left, order) == power_sum(right, order)
    assert power_sum(left, max_order + 1) != power_sum(right, max_order + 1)
    return epsilon, left, right


if __name__ == "__main__":
    epsilon, left, right = fixture(2)
    assert epsilon == Fraction(1, 4)
    assert power_sum(left, 2) == power_sum(right, 2) == Fraction(1, 72)
    assert power_sum(left, 3) == Fraction(1, 1536)
    assert power_sum(right, 3) == Fraction(1, 1152)
    print("m=2 exact example: p2=1/72, p3(A)=1/1536, p3(B)=1/1152")
    for order in range(2, 11):
        epsilon, left, right = fixture(order)
        left_rank = sum(mult for _, mult in left)
        right_rank = sum(mult for _, mult in right)
        print(
            f"through order {order}: exact equality, "
            f"epsilon={epsilon}, ranks {left_rank}, {right_rank}"
        )
