"""Check signed Weyl recovery from two pairs of opposite-velocity tides."""

import json
from itertools import product

import sympy as sp

from acd import R6, eta, weyl_from_EB


COMPONENTS = tuple(product(R6, repeat=4))
TETRAD = tuple(sp.eye(4).col(index) for index in R6)
METRIC = sp.diag(*eta)


def direct_pontryagin(weyl):
    value = 0
    for a, b, c, d in COMPONENTS:
        dual = sum(sp.LeviCivita(a, b, e, f) * eta[e] * eta[f] * weyl[e][f][c][d]
                   for e, f in product(R6, repeat=2)) / 2
        value += eta[a] * eta[b] * eta[c] * eta[d] * weyl[a][b][c][d] * dual
    return value


def add_ricci(weyl, ricci):
    scalar = (METRIC * ricci).trace()
    riemann = {}
    for a, b, c, d in COMPONENTS:
        ricci_part = (METRIC[a, c] * ricci[b, d] - METRIC[a, d] * ricci[b, c]
                      - METRIC[b, c] * ricci[a, d] + METRIC[b, d] * ricci[a, c]) / 2
        scalar_part = scalar * (METRIC[a, c] * METRIC[b, d] - METRIC[a, d] * METRIC[b, c]) / 6
        riemann[a, b, c, d] = weyl[a][b][c][d] + ricci_part - scalar_part
    return riemann


def tides(riemann, speed):
    inverse_gamma_squared = 1 - speed ** 2
    contrasts = []
    for i, j, k in ((1, 2, 3), (2, 3, 1)):
        plus, minus = [sum(riemann[a, i, c, j] * u[a] * u[c] for a, c in product(R6, repeat=2))
                       / inverse_gamma_squared for u in (TETRAD[0] + speed * TETRAD[k],
                                                        TETRAD[0] - speed * TETRAD[k])]
        diagonal_difference = sp.simplify((plus - minus) * inverse_gamma_squared / (2 * speed))
        contrasts.append((sp.simplify(plus), sp.simplify(minus), diagonal_difference))
    return contrasts


def check_fixture(label, electric, magnetic, ricci):
    weyl = weyl_from_EB(electric.tolist(), magnetic.tolist())
    riemann = add_ricci(weyl, ricci)
    scalar = (METRIC * ricci).trace()
    recovered_electric = (sp.Matrix(3, 3, lambda i, j: riemann[0, i + 1, 0, j + 1])
                          + ricci[1:, 1:] / 2 - sp.eye(3) * (ricci[0, 0] / 2 + scalar / 6))
    assert recovered_electric == electric
    j_direct = direct_pontryagin(weyl)
    rows = []
    for speed in (sp.Rational(3, 5), sp.sqrt(5) / 3):
        records = tides(riemann, speed)
        d12, d23 = (record[2] for record in records)
        assert d12 == magnetic[1, 1] - magnetic[0, 0]
        assert d23 == magnetic[2, 2] - magnetic[1, 1]
        j_recovered = 16 * (-recovered_electric[0, 0] * d12 + recovered_electric[2, 2] * d23)
        assert j_direct == j_recovered
        rows.append({
            "speed": str(speed),
            "cross_tides_plus_minus": [[str(plus), str(minus)] for plus, minus, _ in records],
            "magnetic_diagonal_differences": [str(d12), str(d23)],
            "recovered_J": str(j_recovered),
        })
    return {"fixture": label, "direct_J": str(j_direct), "reads": rows}


def main():
    electric = sp.diag(2, 1, -3)
    vacuum = sp.zeros(4)
    with_matter = sp.Matrix([[4, -2, 3, 4], [-2, 6, 1, -3], [3, 1, -1, 2], [4, -3, 2, 5]])
    generic_magnetic = sp.Matrix([[-1, 3, -2], [3, 4, 1], [-2, 1, -3]])
    rows = [
        check_fixture("vacuum duality twin, B=+2E", electric, 2 * electric, vacuum),
        check_fixture("vacuum duality twin, B=-2E", electric, -2 * electric, vacuum),
        check_fixture("mixed Ricci components and nonaligned B", electric, generic_magnetic, with_matter),
    ]
    assert rows[0]["direct_J"] == "448" and rows[1]["direct_J"] == "-448"
    prime = 109
    sqrt_five_residue = 2 * 11 - 1
    assert sqrt_five_residue ** 2 % prime == 5
    speed_residue = sqrt_five_residue * pow(3, -1, prime) % prime
    gain_residue = 3 * sqrt_five_residue * pow(2, -1, prime) % prime
    assert (speed_residue, gain_residue) == (7, 86)
    print(json.dumps({
        "status": "exact tensor fixtures",
        "orientation": "epsilon_0123 = +1",
        "golden_setting_modulo_109": {"phi": 11, "speed": speed_residue, "contrast_gain": gain_residue},
        "rows": rows,
    }, indent=2))


if __name__ == "__main__":
    main()
