"""Exact finite regression checks for the Möbius generators in proof.md."""

from fractions import Fraction


RADIUS = Fraction(1, 4)
LETTERS = {"A": (-3, -1), "a": (-1, -3), "B": (1, 3), "b": (3, 1)}
INVERSE = {"A": "a", "a": "A", "B": "b", "b": "B"}


def transform(letter, point):
    pole, target = LETTERS[letter]
    if point is None:
        return Fraction(target)
    return target - RADIUS**2 / (point - pole)


def transform_word(word, point):
    for letter in reversed(word):
        point = transform(letter, point)
    return point


def check():
    separation = min(abs(p - q) for p in (-3, -1, 1, 3) for q in (-3, -1, 1, 3) if p != q)
    contraction = RADIUS**2 / (separation - RADIUS)**2
    assert contraction == Fraction(1, 49)
    for letter, (pole, target) in LETTERS.items():
        assert LETTERS[INVERSE[letter]] == (target, pole)
        assert transform(INVERSE[letter], transform(letter, Fraction(10))) == 10
    print(f"Four disjoint pole/target disks; exact noncancelling Lipschitz bound {contraction}.")

    preceding = {"": None}
    for depth in range(1, 7):
        intervals = {}
        for prefix, parent in preceding.items():
            for letter in LETTERS:
                if prefix and letter == INVERSE[prefix[-1]]:
                    continue
                word = prefix + letter
                center = Fraction(LETTERS[letter][1])
                lower = transform_word(prefix, center - RADIUS)
                upper = transform_word(prefix, center + RADIUS)
                assert 0 < upper - lower <= 2 * RADIUS * contraction**(depth - 1)
                assert lower < transform_word(word, None) < upper
                if parent is not None:
                    assert parent[0] < lower and upper < parent[1]
                intervals[word] = (lower, upper)
        ordered = sorted(intervals.values())
        assert all(left[1] < right[0] for left, right in zip(ordered, ordered[1:]))
        assert len(intervals) == 4 * 3**(depth - 1)
        print(f"Depth {depth}: {len(intervals)} disjoint nested intervals; exact checks passed.")
        preceding = intervals


if __name__ == "__main__":
    check()
