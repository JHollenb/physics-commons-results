"""Small symbolic check of the nonplanar fixtures and helicity contact inverse."""

from sympy import Matrix, zeros

from g17_eight_graviton_matching import contact_row, fixture_info, hodges_mhv, mod_complex, momentum
from g18_graviton_polarized_rates import REFERENCE, partition, rate_fixtures


fixtures = rate_fixtures()
reference_order = partition(REFERENCE)
for index, (directions, weights) in enumerate(fixtures, start=1):
    assert sum((momentum(t, e) for t, e in zip(directions, weights)), zeros(4, 1)) == zeros(4, 1)
    fixture_info(directions, weights)
    ordered_directions = tuple(directions[i] for i in reference_order)
    ordered_weights = tuple(weights[i] for i in reference_order)
    reference = hodges_mhv(ordered_directions, ordered_weights)
    assert reference != 0
    assert reference == hodges_mhv(ordered_directions, ordered_weights, removed=(1, 3, 5))
    print(f"fixture {index}: conserved momenta, nonzero Einstein reference {reference}")

sectors = ((8, 2, 69), (6, 2, 77), (5, 1, 21), (4, 1, 43))
for positives, count, expected in sectors:
    design = Matrix([contact_row(directions, positives) for directions, _ in fixtures[:count]])
    determinant = mod_complex(design.det(), 109)
    assert determinant == expected
    print(f"{positives} positive helicities: determinant {determinant} modulo 109")
