"""Check the C28 protocol parameters and real rational qubit fixtures."""
from decimal import Decimal
from fractions import Fraction as Q
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def read(filename):
    return json.loads((ROOT / filename).read_text(), parse_float=Decimal)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def aperture(x):
    """Integral of 140 u^3 (1-u)^3 between zero and clipped x."""
    x = min(Q(1), max(Q(0), x))
    return x**4 * (35 - 84*x + 70*x**2 - 20*x**3)


def check_protocol(spec):
    fields, gates = spec["fields"], spec["laboratory_gates"]
    require(fields["lowest_weight"] == 1 and fields["boundary_dilaton"] == 3,
            "field or energy convention")
    require(Q(fields["heat_time"]) == Q(9, 20), "heat time")
    require(gates["three_clocked_gates_per_side"] is True and
            len(gates["weights_real"]) == len(gates["weights_imag"]) == 3,
            "common three-pulse schedule")
    require(spec["opening"]["cutoff"] == 28 and
            spec["readout"]["postselection"] is False, "opening or readout")
    cold, low, high = (Q(gates[k]) for k in ("cold_upper", "hot_lower", "hot_upper"))
    require((cold, low, high) == (Q(29, 50), Q(18, 25), Q(8, 5)), "aperture data")
    # For E >= cold the cold argument is nonpositive. For E <= low the
    # hot argument is nonpositive. These two regions cover the spectrum.
    require(0 < cold <= low < high and aperture(0) == 0 and aperture(1) == 1,
            "overlap or endpoint error")
    print("Protocol uses three pulses per side and disjoint cold and hot filters.")


def block_dets(matrix):
    return tuple(matrix[a][a]*matrix[b][b] - matrix[a][b]*matrix[b][a]
                 for a, b in ((0, 3), (1, 2)))


def check_fixture(fixture):
    name = fixture["name"]
    p = list(map(Q, fixture["diagonal"]))
    z, y = Q(fixture["z"]), Q(fixture["y"])
    require(len(p) == 4 and min(p) >= 0, name)
    require(sum(p[:2]) == sum(p[2:]) == Q(1, 2), name + " reference marginal")
    state = [[Q(0)]*4 for _ in range(4)]
    for i in range(4):
        state[i][i] = p[i]
    state[0][3] = state[3][0] = z
    state[1][2] = state[2][1] = y
    require(min(block_dets(state)) >= 0, name + " input positivity")
    if name == "source-off replacement":
        require(p == [Q(1, 2), 0, Q(1, 2), 0] and y == z == 0, name)
    # Transpose the second qubit directly, (ab, cd) <- (ad, cb).
    basis = [divmod(i, 2) for i in range(4)]
    pt = [[state[2*a+d][2*c+b] for c, d in basis] for a, b in basis]
    dets = block_dets(pt)
    require(dets == (p[0]*p[3] - y*y, p[1]*p[2] - z*z), name + " transpose")
    least = min(dets)
    sign = "negative" if least < 0 else "positive" if least > 0 else "zero"
    require(sign == fixture["expected_sign"], name + " sign")
    print(f"{name} -> {sign} (even determinant {dets[0]}, odd {dets[1]})")
    return sign


def main():
    check_protocol(read("receiver_spec.json"))
    receipt = read("checks/c28_receipt.json")
    require(receipt["continuum_status"] == "open" and
            receipt["continuum_sign_certified"] is False, "continuum status")
    fixtures = receipt["fixtures"]
    require({f["name"] for f in fixtures} == {
        "source-off replacement", "maximally mixed", "even Bell",
        "odd Bell", "separability boundary"}, "fixture coverage")
    observed = {check_fixture(f) for f in fixtures}
    require(observed == set(receipt["allowed_signs"]) ==
            {"negative", "zero", "positive"}, "sign coverage")
    print("The source-on continuum sign remains open.")


if __name__ == "__main__":
    main()
