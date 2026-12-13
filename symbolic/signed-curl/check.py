"""Exact checks of the unsigned reconstruction and the orientation tests."""

from collections import Counter
from functools import lru_cache

import sympy as sp


X, T = sp.symbols("x t")


@lru_cache(maxsize=None)
def primitive_cosine_polynomial(order):
    """A square-free polynomial whose roots are cos(2πj/d) for units j mod d."""
    resultant = sp.resultant(sp.cyclotomic_poly(order, T), T**2 - 2 * X * T + 1, T)
    return sp.Poly(resultant, X, domain=sp.QQ).sqf_part().monic()


def rational(expression):
    return sp.cancel(sp.together(expression), extension=True)


def recover_from_unsigned(weighted, order_bound):
    """Split a single rational function by its poles without using group labels."""
    numerator, denominator = [sp.Poly(part, X, domain=sp.QQ)
                              for part in sp.fraction(weighted)]
    pieces = {}
    masses = {}
    for order in range(1, order_bound + 1):
        primitive = primitive_cosine_polynomial(order)
        local_denominator = denominator.gcd(primitive**2)
        if local_denominator.degree() == 0:
            continue
        other = denominator.exquo(local_denominator)
        local_numerator = (numerator * other.invert(local_denominator)).rem(local_denominator)
        piece = local_numerator.as_expr() / local_denominator.as_expr()
        assert order != 4
        pieces[order] = piece
        masses[order] = piece.subs(X, 0)

    assert rational(sum(pieces.values()) - weighted) == 0
    masses[4] = 1 - sum(masses.values())
    recovered = sp.S.Zero
    for order, mass in masses.items():
        primitive = primitive_cosine_polynomial(order)
        # The logarithmic derivative sums 1/(x-u) over the distinct primitive cosines.
        marginal = 2 * mass * primitive.diff().as_expr() / (primitive.degree() * primitive.as_expr())
        recovered += (pieces.get(order, 0) + X * marginal - mass) / X**2
    return rational(recovered), {d: mass for d, mass in masses.items() if mass}


def lens(order, q):
    return [(sp.Rational(j, order), sp.Rational(q * j, order), 1) for j in range(order)]


def quaternion_times_cyclic():
    # Q8 has the SU(2) eigenangle 0 on 1, π on −1, and π/2 on its six other elements.
    left_classes = [(sp.S.Zero, 1), (sp.S.Half, 1), (sp.Rational(1, 4), 6)]
    return [(left + sp.Rational(j, 3), left - sp.Rational(j, 3), size)
            for left, size in left_classes for j in range(3)]


def check(label, angle_classes, expect_symmetric, expected_lowest):
    size = sum(multiplicity for _, _, multiplicity in angle_classes)
    weighted = scalar = asymmetry = sp.S.Zero
    m_plus = m_minus = sp.S.Zero
    counts = Counter()
    for a, b, multiplicity in angle_classes:
        assert a.q == b.q  # both plane rotations have the element's order
        counts[int(a.q)] += multiplicity
        alpha, beta = 2 * sp.pi * a, 2 * sp.pi * b
        u, v = sp.cos(alpha), sp.cos(beta)
        resolvent = sp.Rational(multiplicity, size) / ((X - u) * (X - v))
        weighted += u * v * resolvent
        scalar += resolvent
        asymmetry += sp.sin(alpha) * sp.sin(beta) * resolvent
        m_plus += sp.Rational(multiplicity, size) * (1 + 2 * sp.cos(alpha + beta))
        m_minus += sp.Rational(multiplicity, size) * (1 + 2 * sp.cos(alpha - beta))

    recovered, masses = recover_from_unsigned(rational(weighted), order_bound=24)
    histogram = dict(sorted((d, size * w) for d, w in masses.items()))
    assert rational(recovered - scalar) == 0
    assert histogram == counts
    assert (rational(asymmetry) == 0) == expect_symmetric
    lowest = (sp.simplify(m_plus), sp.simplify(m_minus))
    assert lowest == expected_lowest
    print(f"{label}: counts {histogram}, signed (+2,-2) {lowest}, symmetric {expect_symmetric}")


if __name__ == "__main__":
    check("S3", lens(1, 1), True, (3, 3))
    check("RP3", lens(2, 1), True, (3, 3))
    check("L(3,1)", lens(3, 1), False, (1, 3))
    check("L(4,1)", lens(4, 1), False, (1, 3))
    check("L(5,2)", lens(5, 2), True, (1, 1))
    check("L(8,3)", lens(8, 3), False, (1, 1))
    check("L(10,3)", lens(10, 3), True, (1, 1))
    check("L(12,5)", lens(12, 5), False, (1, 1))
    check("Q8 x C3", quaternion_times_cyclic(), False, (0, 1))
    print("All nine scalar rational functions reconstructed exactly.")
