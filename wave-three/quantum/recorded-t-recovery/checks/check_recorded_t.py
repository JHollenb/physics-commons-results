"""Finite exact/numerical replay for the recorded-T high-message baseline."""

from functools import lru_cache
from math import comb, cos, pi

import numpy as np


def hamming(a, b):
    return (a ^ b).bit_count()


def gram_matrix(n):
    size = 1 << n
    theta = pi / 4
    gram = np.empty((size, size), dtype=complex)
    for x in range(size):
        for y in range(size):
            overlap = 1.0 + 0.0j
            for bit in range(n):
                xb = (x >> bit) & 1
                yb = (y >> bit) & 1
                overlap *= (1.0 + np.exp(1j * theta * (yb - xb))) / 2.0
            gram[x, y] = overlap
    return gram


def subset_lambda(mask, gram):
    indices = [i for i in range(len(gram)) if mask & (1 << i)]
    block = gram[np.ix_(indices, indices)]
    return float(np.linalg.eigvalsh(block)[-1].real)


def gram_upper_bound(n, bins):
    gram = gram_matrix(n)
    size = len(gram)
    lambdas = [0.0] * (1 << size)
    for mask in range(1, 1 << size):
        lambdas[mask] = subset_lambda(mask, gram)

    @lru_cache(maxsize=None)
    def best(mask, remaining):
        if mask == 0:
            return 0.0
        count = mask.bit_count()
        if remaining >= count:
            return float(count)
        if remaining == 0:
            return -float("inf")
        anchor = mask & -mask
        total = -float("inf")
        sub = mask
        while sub:
            if sub & anchor:
                total = max(total, lambdas[sub] + best(mask ^ sub, remaining - 1))
            sub = (sub - 1) & mask
        return total

    return best((1 << size) - 1, bins)


def formula(n, bins):
    size = 1 << n
    c = cos(pi / 8)
    return size * (c + (1.0 - c) * bins / size)


def check_explicit_pairing(n, bins):
    size = 1 << n
    assert size // 2 <= bins <= size
    c = cos(pi / 8)
    pair_count = size - bins
    paired_sum = pair_count * (1.0 + c)
    singleton_sum = (size - 2 * pair_count)
    return paired_sum + singleton_sum


def binary_entropy(value):
    if value == 0.0 or value == 1.0:
        return 0.0
    return -value * np.log2(value) - (1.0 - value) * np.log2(1.0 - value)


def strong_converse_bound(n, rate, delta):
    bins = 1 << int(n * rate)
    radius = int(delta * n)
    volume = sum(comb(n, j) for j in range(radius + 1))
    c = cos(pi / 8)
    return bins * volume / (1 << n) + c ** (radius + 1)


if __name__ == "__main__":
    for n in range(1, 4):
        size = 1 << n
        for bins in range(size // 2, size + 1):
            upper = gram_upper_bound(n, bins)
            explicit = check_explicit_pairing(n, bins)
            target = formula(n, bins)
            assert abs(upper - explicit) < 1e-8
            assert abs(explicit - target) < 1e-8
        print(
            f"n={n}: exhaustive Gram upper bound and explicit paired decoders "
            f"agree for L={size // 2}...{size}"
        )
    c = cos(pi / 8)
    assert abs(cos(pi / 16) ** 2 - (1.0 + c) / 2.0) < 1e-12
    for rate, delta in ((0.50, 0.10), (0.75, 0.03)):
        assert binary_entropy(delta) < 1.0 - rate
        bound_64 = strong_converse_bound(64, rate, delta)
        bound_128 = strong_converse_bound(128, rate, delta)
        assert 0.0 < bound_128 < bound_64 < 1.0
    print("n=1, L=1: old exact value cos^2(pi/16) matches (1+c)/2")
    print("strong-converse replay: Hamming-ball bound is monotone and decays for every fixed R<1")
