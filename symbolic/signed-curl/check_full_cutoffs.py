"""Enumerate free spherical actions and separate exact signed-curl prefixes."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
import json
from math import gcd, lcm

from check_lens_cutoffs import prefix


def angle(turns):
    """SU(2) conjugacy angle in turns, between zero and one half."""
    turns = Fraction(turns) % 1
    return min(turns, 1 - turns)


def binary_groups(cap):
    """Yield a name, cyclic quotient order, and counts by (angle, quotient)."""
    for r in range(2, cap // 2 + 1):
        for d in (1, 2, 4):
            for u in range(d):
                for v in range(d):
                    if (2 * u) % d or (2 * v - r * u) % d or gcd(d, u, v) != 1:
                        continue
                    terms = Counter((angle(Fraction(j, 2 * r)), j * u % d) for j in range(2 * r))
                    terms.update((Fraction(1, 4), (v + j * u) % d) for j in range(2 * r))
                    yield f"Dic({r})[{u},{v}]", d, terms

    q8 = Counter({Fraction(0): 1, Fraction(1, 2): 1, Fraction(1, 4): 6})
    coset = Counter({Fraction(1, 6): 4, Fraction(1, 3): 4})
    tetra = q8 + coset + coset
    octa_coset = Counter({Fraction(1, 4): 12, Fraction(1, 8): 6, Fraction(3, 8): 6})
    icosa = Counter({Fraction(0): 1, Fraction(1, 2): 1, Fraction(1, 4): 30,
                     Fraction(1, 6): 20, Fraction(1, 3): 20})
    icosa.update({Fraction(j, 10): 12 for j in (1, 2, 3, 4)})
    for name, cosets in (("2T", [tetra]), ("2T", [q8, coset, coset]),
                         ("2O", [tetra + octa_coset]), ("2O", [tetra, octa_coset]),
                         ("2I", [icosa])):
        yield name, len(cosets), Counter({(a, i): n for i, row in enumerate(cosets) for a, n in row.items()})


def noncyclic_actions(cap):
    """Goursat fiber products, with the noncyclic projection on the left."""
    for name, d, left in binary_groups(cap):
        left_size = sum(left.values())
        for right_size in range(lcm(2, d), 2 * cap * d // left_size + 1, lcm(2, d)):
            if (Fraction(1, 2), right_size // 2 % d) not in left:
                continue
            pairs = Counter()
            for (a, i), count in left.items():
                for j in range(i, right_size, d):
                    pairs[a, angle(Fraction(j, right_size))] += count
            equal = {a: n for (a, b), n in pairs.items() if a == b}
            if equal != {Fraction(0): 1, Fraction(1, 2): 1}:
                continue
            order = left_size * right_size // (2 * d)
            assert 2 * order == sum(pairs.values())
            yield order, f"{name}/C({right_size}) quotient {d}", pairs


@cache
def units(n):
    return tuple(k for k in range(n) if gcd(k, n) == 1)


@cache
def ramanujan(n):
    # c_n(j) = sum of d*mu(n/d) over d dividing gcd(n,j).
    return tuple(n * (j % n == 0) - sum(ramanujan(d)[j % d] for d in range(1, n) if n % d == 0)
                 for j in range(n))


@cache
def traced_characters(a, b, cutoff):
    n = lcm(a.denominator, b.denominator)
    p, q = int(n * a), int(n * b)
    c = ramanujan(n)

    def rectangle(left, right, old):
        # Add the boundary of the SU(2) weight rectangle to degree (left-2,right-2).
        top_bottom = sum(c[(p * x + q * y) % n]
                         for x in (-left, left) for y in range(-right, right + 1, 2))
        sides = sum(c[(p * x + q * y) % n]
                    for x in range(-left + 2, left, 2) for y in ((-right, right) if right else (0,)))
        return old + top_bottom + sides

    totals = []
    for k in range(cutoff + 1):
        totals.append(rectangle(k + 2, k, totals[k - 2] if k >= 2 else 0))
    return tuple(Fraction(value, len(units(n))) for value in totals)


def binary_prefix(order, pairs, cutoff):
    positive = [Fraction(0)] * (cutoff + 1)
    negative = positive.copy()
    for (a, b), count in pairs.items():
        for k, value in enumerate(traced_characters(a, b, cutoff)):
            positive[k] += count * value
        for k, value in enumerate(traced_characters(b, a, cutoff)):
            negative[k] += count * value
    result = tuple((p / (2 * order), q / (2 * order)) for p, q in zip(positive, negative, strict=True))
    assert all(v.denominator == 1 and 0 <= v <= (k + 1) * (k + 3)
               for k, row in enumerate(result) for v in row)
    return tuple(tuple(map(int, row)) for row in result)


def pole_support(pairs):
    """Possible poles of W,V, as exact rotation turns with multiplicity."""
    w, v = {}, {}
    for a, b in pairs:
        u, t = angle(a - b), angle(a + b)
        for support, zero in ((w, {Fraction(1, 4)}), (v, {Fraction(0), Fraction(1, 2)})):
            if u in zero or t in zero:
                continue
            order = 2 if u == t else 1
            for key in (u, t):
                support[key] = max(order, support.get(key, 0))
    return w, v


def catalogue(cap):
    cutoff = max(0, 2 * cap - 3)
    for n in range(1, cap + 1):
        for q in range(1, max(2, n)):
            if gcd(q, n) == 1 and (n == 1 or q <= pow(q, -1, n)):
                yield n, f"L({n},{q})", prefix(n, q, cutoff)
    for n, name, pairs in noncyclic_actions(cap):
        record = binary_prefix(n, pairs, cutoff)
        yield n, name, record
        yield n, name + " mirror", tuple((b, a) for a, b in record)


def run(cap):
    records = {}
    for n, name, record in catalogue(cap):
        # The pinned full-spectrum rigidity and 2*cap-3 bound identify duplicate group data.
        if record in records and records[record][0] != n:
            raise ArithmeticError("distinct group orders have equal complete prefixes")
        records.setdefault(record, (n, name))
    history = []
    for bound in range(1, cap + 1):
        panel = {r: name for r, (n, name) in records.items() if n <= bound}
        last_collision = None
        for k in range(max(0, 2 * bound - 3) + 1):
            seen = {}
            collision = None
            for record, name in panel.items():
                head = record[:k + 1]
                if head in seen:
                    collision = (seen[head], name)
                    break
                seen[head] = name
            if collision is None:
                break
            last_collision = collision
        else:
            raise ArithmeticError(f"cutoff bound failed at order cap {bound}")
        history.append({"cap": bound, "classes": len(panel), "cutoff": k,
                        "collision_through_previous_degree": last_collision})
    return history


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cap", type=int)
    args = parser.parse_args()
    if args.cap < 1:
        parser.error("cap must be positive")
    print(json.dumps(run(args.cap), indent=2))
