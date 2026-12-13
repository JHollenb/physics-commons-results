"""Check the signed prefix and mirror criterion on small oriented lens spaces."""

from math import gcd


def invariant_count(order, twist, left_degree, right_degree):
    """Count weights fixed by the generator with angles 2pi/order and twist times that."""
    coefficient = 2 * (1 - twist)
    modulus = 2 * order
    divisor = gcd(coefficient, modulus)
    period = modulus // divisor
    inverse = pow(coefficient // divisor, -1, period) if period > 1 else 0
    total = 0
    for weight in range(-left_degree, left_degree + 1, 2):
        rhs = -(1 + twist) * weight + (1 - twist) * right_degree
        if rhs % divisor:
            continue
        residue = (rhs // divisor * inverse) % period
        if residue <= right_degree:
            total += (right_degree - residue) // period + 1
    return total


def prefix(order, twist, cutoff):
    return tuple(
        (
            invariant_count(order, twist, k + 2, k),
            invariant_count(order, twist, k, k + 2),
        )
        for k in range(cutoff + 1)
    )


def run():
    """Enumerate twists modulo inverse and distinguish them by exact integer spectra."""
    order_caps = (8, 16, 24, 32, 48)
    maximum_order = max(order_caps)
    spectra = {}
    for order in range(1, maximum_order + 1):
        for twist in range(1, max(2, order)):
            if gcd(order, twist) != 1:
                continue
            inverse = pow(twist, -1, order) if order > 1 else 1
            if inverse < twist:
                continue
            record = prefix(order, twist, 2 * maximum_order - 3)
            mirror_symmetric = all(positive == negative for positive, negative in record)
            assert mirror_symmetric == ((twist * twist + 1) % order == 0), (order, twist)
            spectra[order, twist] = record

    for cap in order_caps:
        cutoff = 2 * cap - 3
        records = [record for (order, _), record in spectra.items() if order <= cap]
        assert len({record[:cutoff + 1] for record in records}) == len(records)
        least = next(
            degree for degree in range(cutoff + 1)
            if len({record[:degree + 1] for record in records}) == len(records)
        )
        print(f"m={cap}: {len(records)} oriented lens classes, least separating degree {least}")
    print(f"Mirror criterion checked on {len(spectra)} oriented lens classes")


if __name__ == "__main__":
    run()
