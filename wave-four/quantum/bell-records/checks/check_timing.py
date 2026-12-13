"""Replay the residue and contiguous-arc timing policies with exact counts."""

from collections import Counter
from decimal import Decimal, localcontext


PRIME = 109
LABELS = 27
PERIOD = PRIME * LABELS


def entropy(counts):
    total = Decimal(sum(counts.values()))
    p = [Decimal(count) / total for count in counts.values() if count]
    return -sum(value * value.ln() for value in p) / Decimal(2).ln()


def gain(encoding, jitter_in_200):
    # The two neighboring offsets have this integer weight each, out of 200.
    jitter = ((-1, jitter_in_200), (0, 200 - 2 * jitter_in_200), (1, jitter_in_200))
    total_gain = Decimal(0)
    for precision, period in enumerate((LABELS, PERIOD), start=1):
        timing, flag, joint = Counter(), Counter(), Counter()
        for start in range(PERIOD):
            for delta, count in jitter:
                partial = start % period
                label = encoding((start + delta) % PERIOD)
                timing[partial] += count
                flag[label] += count
                joint[partial, label] += count
        mass = Decimal((PRIME - 1) * PRIME ** (precision - 1)) / PRIME**2
        total_gain += mass * (entropy(timing) + entropy(flag) - entropy(joint))
    return total_gain


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        for jitter in (0, 1):
            residue = gain(lambda t: t % LABELS, jitter)
            arcs = gain(lambda t: t // PRIME, jitter)
            assert (arcs > residue) == bool(jitter)
            if jitter:
                assert Decimal(".0467503307") < arcs - residue < Decimal(".0467503310")
            print(f"jitter={Decimal(jitter) / 100:.2f}: residue={residue:.10f}, arcs={arcs:.10f}, gap={arcs - residue:.10f} bits")
