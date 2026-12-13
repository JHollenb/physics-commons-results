"""Exact certificates for two fixed-node examples."""

from fractions import Fraction as Q
from itertools import combinations

from sympy import Matrix, Rational


def check_pick(nodes, values):
    matrix = Matrix([
        [Rational((1 - u * v) / (1 - x * y)) for y, v in zip(nodes, values)]
        for x, u in zip(nodes, values)
    ])
    for order in range(1, len(nodes) + 1):
        for index in combinations(range(len(nodes)), order):
            assert matrix.extract(index, index).det() >= 0
    assert matrix.det() == 0


if __name__ == "__main__":
    check_pick([Q(0), Q(1, 2)], [Q(2, 3), Q(1, 4)])
    print("One node x=1/2, radius 2/3 at error 1/4: exact boundary certificate")
    check_pick([Q(0), Q(1, 4), Q(1, 2)], [Q(1, 8), Q(0), Q(0)])
    print("Two noiseless nodes x=1/4 and 1/2, radius 1/8: exact boundary certificate")
