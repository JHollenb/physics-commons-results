"""Check the stored binary64 fiducial with FLINT ball arithmetic."""

import hashlib
import json
from pathlib import Path

from flint import acb, arb, ctx


def main():
    ctx.prec = 128
    path = Path(__file__).with_name("fiducial.txt")
    fiducial = [
        acb(arb(float(real)), arb(float(imaginary)))
        for real, imaginary in (line.split() for line in path.read_text().splitlines())
    ]
    dimension = len(fiducial)
    assert dimension == 2208
    conjugate = [value.conjugate() for value in fiducial]
    norm_squared = sum(value * value for value in map(abs, fiducial))
    norm_fourth = norm_squared**2
    target_overlap = arb(1) / (dimension + 1)
    overlap_bound = arb("9.09e-18")

    for translation in range(dimension):
        row = (
            conjugate[(index + translation) % dimension] * value
            for index, value in enumerate(fiducial)
        )
        for modulation, overlap in enumerate(acb.dft(list(row))):
            if translation == modulation == 0:
                continue
            error = abs((overlap.real**2 + overlap.imag**2) / norm_fourth - target_overlap)
            assert error < overlap_bound, (translation, modulation, error)

    # The antiunitary is the positive-sign unitary DFT, followed by the
    # quadratic diagonal, applied to the conjugate vector.
    transformed = acb.dft(conjugate, inverse=True)
    for index, value in enumerate(transformed):
        exponent = ((dimension + 1) * index * index) % (2 * dimension)
        chirp = (acb(0, arb.pi() * exponent / dimension)).exp()
        transformed[index] = chirp * value * arb(dimension).sqrt()

    phase = sum(left * right for left, right in zip(conjugate, transformed)) / norm_squared
    residual_squared = sum(abs(value - phase * original)**2
                           for value, original in zip(transformed, fiducial))
    symmetry_bound = arb("1e-13")
    assert (residual_squared / norm_squared).sqrt() < symmetry_bound

    # The induced integer matrix has order 48 modulo d.
    a, b, c, e = (1, 0, 0, 1)
    for power in range(1, 49):
        a, b, c, e = b, (a + b) % dimension, e, (c + e) % dimension
        if (a, b, c, e) == (1, 0, 0, 1):
            break
    assert power == 48 and (a, b, c, e) == (1, 0, 0, 1)
    print(json.dumps({
        "dimension": dimension,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "checked_nonidentity_overlaps": dimension**2 - 1,
        "strict_overlap_error_bound": "9.09e-18",
        "strict_projective_symmetry_residual_bound": "1e-13",
        "matrix_order": power,
        "precision_bits": ctx.prec,
    }, indent=2))


if __name__ == "__main__":
    main()
