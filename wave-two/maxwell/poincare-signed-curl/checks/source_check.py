"""Exact checks for the signed curl spectrum and Maxwell return."""

import sympy as sp


PHI = (1 + sp.sqrt(5)) / 2
TRACE_CLASSES = (
    (2, 1), (-2, 1), (0, 30), (1, 20), (-1, 20),
    (PHI, 12), (-PHI, 12), (PHI - 1, 12), (1 - PHI, 12),
)
GROUP_ORDER = 120


def invariant_counts(character, max_degree):
    sums = [sp.S.Zero] * (max_degree + 1)
    for trace, count in TRACE_CLASSES:
        weight = count * character(sp.sympify(trace))
        previous, current = sp.S.Zero, sp.S.One
        for degree in range(max_degree + 1):
            sums[degree] += weight * current
            previous, current = current, sp.expand(trace * current - previous)
    return [sp.simplify(total / GROUP_ORDER) for total in sums]


def first_signed_modes(invariants):
    negative = next(k for k in range(len(invariants)) if invariants[k])
    positive = next(k for k in range(len(invariants) - 2) if invariants[k + 2])
    return (-(negative + 2), (negative + 3) * invariants[negative],
            positive + 2, (positive + 1) * invariants[positive + 2])


def eta_at_zero(character):
    terms = []
    for trace, count in TRACE_CLASSES:
        if trace != 2:
            x = sp.sympify(trace)
            terms.append(count * character(x) * (2 + x) / (2 - x))
    return sp.simplify(-sum(terms) / GROUP_ORDER)


def check_spectra():
    assert sum(count for _, count in TRACE_CLASSES) == GROUP_ORDER
    z = sp.symbols("z")
    generating_function = sum(
        sp.Rational(count, GROUP_ORDER) / (1 - trace*z + z**2)
        for trace, count in TRACE_CLASSES
    )
    invariant_series = (1 + z**30) / ((1 - z**12) * (1 - z**20))
    assert sp.cancel(generating_function - invariant_series, extension=sp.sqrt(5)) == 0

    cases = [
        ("trivial", lambda _: 1, (-2, 3, 12, 11), sp.Rational(-361, 180)),
        ("defining adjoint", lambda x: x**2 - 1, (-4, 5, 2, 1), sp.Rational(-23, 20)),
        ("conjugate adjoint", lambda x: x.subs(sp.sqrt(5), -sp.sqrt(5))**2 - 1,
         (-8, 9, 6, 5), sp.Rational(9, 20)),
    ]
    for label, character, modes, eta in cases:
        assert first_signed_modes(invariant_counts(character, 12)) == modes
        assert eta_at_zero(character) == eta
        print(f"{label}: signed frequencies and multiplicities {modes}, eta = {eta}")

    cyclic_order = 120
    cyclic_invariants = [
        sum(weight % cyclic_order == 0 for weight in range(-n, n + 1, 2))
        for n in range(3)
    ]
    assert first_signed_modes(cyclic_invariants) == (-2, 3, 2, 1)
    eta_cyclic = -sp.Rational((cyclic_order - 1) * (cyclic_order - 2), 3 * cyclic_order)
    assert eta_cyclic == -sp.Rational(7021, 180)
    print(f"cyclic control: signed frequencies and multiplicities (-2, 3, 2, 1), eta = {eta_cyclic}")


def check_bounce_and_contrast():
    t = sp.symbols("t", real=True)
    a0, c = sp.symbols("a0 c", positive=True)
    a = a0 * (1 + (c*t / (2*a0))**2)
    sigma = 2 * sp.atan(c*t / (2*a0))
    assert sp.simplify(sp.diff(sigma, t) - c/a) == 0
    duration = sp.limit(sigma, t, sp.oo) - sp.limit(sigma, t, -sp.oo)
    assert duration == 2*sp.pi
    k = sp.symbols("k", integer=True)
    assert sp.simplify(sp.exp(-sp.I * (k + 2) * duration)) == 1

    theta, beta, A, B, epsilon = sp.symbols("theta beta A B epsilon", real=True)
    electric = A * sp.Matrix([sp.cos(theta), sp.sin(theta)])
    magnetic = A * sp.Matrix([sp.sin(theta), -sp.cos(theta)])
    reference_e = B * sp.Matrix([sp.cos(beta), sp.sin(beta)])
    reference_b = B * sp.Matrix([sp.sin(beta), -sp.cos(beta)])
    contrast = 2*epsilon * (electric.dot(reference_e) + magnetic.dot(reference_b))
    assert sp.trigsimp(contrast - 4*epsilon*A*B*sp.cos(theta - beta)) == 0
    print("conformal duration, integer-mode return, and phase contrast verified")


if __name__ == "__main__":
    check_spectra()
    check_bounce_and_contrast()
