"""Independent low-rank checks for the noisy-moments paper. Python standard library."""

from decimal import Decimal, localcontext
from fractions import Fraction


def moments(spectrum, orders):
    return tuple(sum(x**order for x in spectrum) for order in orders)


def sup_distance(left, right):
    return max(abs(a - b) for a, b in zip(left, right))


def rank_two_segment(mass):
    """Both endpoints of the segment (p2,p3) at fixed branch mass."""
    return [moments(pair, (2, 3)) for pair in ((mass, 0), (mass / 2, mass / 2))]


def edge_distance(start, end):
    """Minimize max(|x|,|y|) over one plane segment by its linear pieces."""
    dx, dy = end[0] - start[0], end[1] - start[1]
    parameters = [Fraction(0), Fraction(1)]
    for sign in (-1, 1):
        slope = dx - sign * dy
        if slope:
            parameter = (sign * start[1] - start[0]) / slope
            if 0 <= parameter <= 1:
                parameters.append(parameter)
    return min(
        max(abs(start[0] + t * dx), abs(start[1] + t * dy))
        for t in parameters
    )


def segment_distance(low_mass, high_mass):
    """Compute distance from zero to the boundary of the difference parallelogram."""
    if low_mass == high_mass:
        return Fraction(0)
    low_points = rank_two_segment(low_mass)
    high_points = rank_two_segment(high_mass)
    corners = [
        tuple(x - y for x, y in zip(high_points[i], low_points[j]))
        for i, j in ((0, 0), (1, 0), (1, 1), (0, 1))
    ]
    # At unequal masses, exact identifiability puts zero outside the parallelogram.
    return min(edge_distance(corners[i - 1], corner) for i, corner in enumerate(corners))


def rank_two_formula(s, t):
    h = t - s
    return max(h**2 * (3 * s + h) / (2 + 3 * t), t**2 / 2 - s**2)


def check_rank_two():
    denominator = 28
    grid = [Fraction(i, denominator) for i in range(denominator + 1)]
    count = 0
    for i, s in enumerate(grid):
        for t in grid[i:]:
            assert segment_distance(s, t) == rank_two_formula(s, t), (s, t)
            count += 1
    zero, one = Fraction(0), Fraction(1)
    half, third = one / 2, one / 3
    orders = (2, 3)
    a, b = (zero, zero), (half, half)
    a_prime, b_prime = (third / 2, third / 2), (2 * third, zero)
    assert sum(a) + sum(b) == sum(a_prime) + sum(b_prime) == one
    assert sum(a_prime) - sum(a) == third
    distance = max(
        sup_distance(moments(a, orders), moments(a_prime, orders)),
        sup_distance(moments(b, orders), moments(b_prime, orders)),
    )
    assert distance == Fraction(1, 18)
    print(f"Rank two: {count} exact segment distances; off-center fixture = {distance}")


def rank_three_witness(s, h, kappa):
    """Rank-three specialization of (11), solving its tail quadratic explicitly."""
    b = kappa / (3 * s**2 + 4 * s**3)
    gap = 1 - b * h**2
    linear_term = gap - 2 * b * h**2
    discriminant = linear_term**2 + gap**2 + 4 * b * h * s + 2 * b**2 * h**4
    x = linear_term + discriminant.sqrt()
    y = (x + gap) / 2
    macro = s - h * x
    low = (macro, h * x, Decimal(0))
    high = (macro + b * h**3, h * y, h * y)
    assert min(low + high) >= 0
    return low, high


def check_rank_three():
    with localcontext() as context:
        context.prec = 70
        half = Decimal(1) / 2
        kappa = 2 + 3 * Decimal(2).sqrt() / 2
        leading = 2 * kappa / 5
        print(f"Rank three: predicted distance / gap^3 = {leading:.12f}")
        for exponent in (2, 3, 4, 5):
            h = Decimal(10) ** -exponent
            a, a_prime = rank_three_witness(half, h, kappa)
            b_prime, b = rank_three_witness(half - h, h, kappa)
            tolerance = Decimal("1e-65")
            assert abs(sum(a) + sum(b) - 1) < tolerance
            assert abs(sum(a_prime) + sum(b_prime) - 1) < tolerance
            assert abs(sum(a_prime) - sum(a) - h) < tolerance
            assert sup_distance(moments(a, (2,)), moments(a_prime, (2,))) < tolerance
            assert sup_distance(moments(b, (2,)), moments(b_prime, (2,))) < tolerance
            distance = max(
                sup_distance(moments(a, (3, 4)), moments(a_prime, (3, 4))),
                sup_distance(moments(b, (3, 4)), moments(b_prime, (3, 4))),
            )
            ratio = distance / h**3
            print(f"  gap = {h}, observed distance / gap^3 = {ratio:.12f}")
        assert abs(ratio / leading - 1) < Decimal("0.001")


if __name__ == "__main__":
    check_rank_two()
    check_rank_three()
