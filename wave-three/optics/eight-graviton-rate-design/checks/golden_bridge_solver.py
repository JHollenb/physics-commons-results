"""Exact golden sampling solver over Z[phi]/p^e and Z/p^e.

A cleaned port of the golden bridge solver (research/papers/mathematics-of-hidden-information/code/
geometry-109/golden_bridge_solver.py) and of the Taylor-model step of golden_radar_minimax.py, keeping only
what golden-sampling-and-recovery.md uses:

* arithmetic in Z[phi]/m, elements a + b*phi stored as pairs (a, b) with phi^2 = phi + 1;
* Hensel lifts of the two golden roots modulo p^e and the two evaluation maps (branches);
* the golden sampling kernel K[i][j] = rho^|t_i - t_j|, rho = phi^-1, applied in two sweeps, and its
  inverse by the factorization D K D^T = diag(1, 1 - r_1^2, ...) of Theorem 3.1, solved branch by branch
  with an exact count of solutions (Corollary 3.2);
* Vandermonde systems modulo p^e solved by elimination modulo p and digit-by-digit lifting (Lemma 4.1);
* the declared Taylor model at golden-power nodes s * phi^(-2t) (Theorem 4.2, Corollary 4.3).

Standard library only.
"""

from fractions import Fraction
from math import gcd

ZERO = (0, 0)
ONE = (1, 0)
RHO = (-1, 1)  # phi^-1 = phi - 1


class GoldenRing:
    """Z[phi]/m with phi^2 = phi + 1."""

    def __init__(self, modulus):
        self.modulus = modulus

    def element(self, value):
        a, b = value
        return a % self.modulus, b % self.modulus

    def add(self, x, y):
        return (x[0] + y[0]) % self.modulus, (x[1] + y[1]) % self.modulus

    def sub(self, x, y):
        return (x[0] - y[0]) % self.modulus, (x[1] - y[1]) % self.modulus

    def mul(self, x, y):
        a, b = x
        c, d = y
        return (a * c + b * d) % self.modulus, (a * d + b * c + b * d) % self.modulus

    def pow(self, x, n):
        if n < 0:
            # phi is a unit: phi^-1 = phi - 1, so negative powers of rho are powers of phi.
            if x != RHO:
                raise ValueError("negative powers are implemented for rho only")
            x, n = (0, 1), -n
        result = ONE
        while n:
            if n & 1:
                result = self.mul(result, x)
            x = self.mul(x, x)
            n >>= 1
        return result


def reduce_fraction(value, modulus):
    value = Fraction(value)
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


def golden_roots(p, e):
    """The two roots of X^2 - X - 1 modulo p^e, lifted by Newton's method from the roots modulo p."""
    roots = [x for x in range(p) if (x * x - x - 1) % p == 0]
    if len(roots) != 2:
        raise ValueError(f"X^2 - X - 1 does not have two distinct roots modulo {p}")
    lifted = []
    for g in roots:
        m = p
        while m < p**e:
            m = min(m * m, p**e)
            g = (g - (g * g - g - 1) * pow(2 * g - 1, -1, m)) % m
        lifted.append(g % p**e)
    return tuple(lifted)


def evaluate(element, root, modulus):
    """The branch map Z[phi]/p^e -> Z/p^e, phi -> root."""
    return (element[0] + element[1] * root) % modulus


def kernel_ratios(ring, positions):
    """r_i = rho^(t_i - t_(i-1)) for increasing integer positions."""
    gaps = [b - a for a, b in zip(positions[:-1], positions[1:])]
    if any(g <= 0 for g in gaps):
        raise ValueError("positions must be strictly increasing")
    return [ring.pow(RHO, g) for g in gaps]


def dense_kernel(ring, positions):
    return [[ring.pow(RHO, abs(x - y)) for y in positions] for x in positions]


def dense_apply(ring, matrix, vector):
    out = []
    for row in matrix:
        acc = ZERO
        for w, v in zip(row, vector):
            acc = ring.add(acc, ring.mul(w, v))
        out.append(acc)
    return out


def apply_kernel(ring, ratios, vector):
    """y = K x in two linear sweeps (left-to-right and right-to-left geometric accumulation)."""
    left = [vector[0]]
    for r, v in zip(ratios, vector[1:]):
        left.append(ring.add(v, ring.mul(r, left[-1])))
    right = vector[-1]
    for i in range(len(ratios) - 1, -1, -1):
        right = ring.add(vector[i], ring.mul(ratios[i], right))
        left[i] = ring.sub(ring.add(left[i], right), vector[i])
    return left


def pivots(ring, ratios):
    return [ONE] + [ring.sub(ONE, ring.mul(r, r)) for r in ratios]


def difference(ring, ratios, values):
    """(D y)_0 = y_0, (D y)_i = y_i - r_i y_(i-1)."""
    return [values[0]] + [ring.sub(cur, ring.mul(r, prev)) for r, prev, cur in zip(ratios, values[:-1], values[1:])]


def transpose_difference(ring, ratios, values):
    """(D^T z)_i = z_i - r_(i+1) z_(i+1)."""
    return [ring.sub(cur, ring.mul(r, nxt)) for r, cur, nxt in zip(ratios, values[:-1], values[1:])] + [values[-1]]


def scalar_solve(a, b, modulus):
    """One solution of a x = b mod modulus and the number of solutions, or None."""
    d = gcd(a, modulus)
    if b % d:
        return None
    m = modulus // d
    x = (b // d) * pow(a // d, -1, m) % m if m > 1 else 0
    return x, d


def kernel_solve(ring, ratios, values, roots):
    """Solve K x = y over Z[phi]/p^e via D K D^T = Lambda, one branch at a time.

    Returns (x, count) with count the number of solutions, or (None, 0) if the system is inconsistent.
    """
    m = ring.modulus
    inv = pow(roots[0] - roots[1], -1, m)
    coords, count = [], 1
    for piv, val in zip(pivots(ring, ratios), difference(ring, ratios, values)):
        solved = [scalar_solve(evaluate(piv, r, m), evaluate(val, r, m), m) for r in roots]
        if None in solved:
            return None, 0
        (left, n_left), (right, n_right) = solved
        b = (left - right) * inv % m
        coords.append(((left - roots[0] * b) % m, b))
        count *= n_left * n_right
    return transpose_difference(ring, ratios, coords), count


def _eliminate_mod_p(rows, p):
    """Row-reduce a square matrix modulo the prime p; return its inverse modulo p or None if singular."""
    n = len(rows)
    a = [[x % p for x in row] + [int(i == j) for j in range(n)] for i, row in enumerate(rows)]
    for c in range(n):
        piv = next((r for r in range(c, n) if a[r][c]), None)
        if piv is None:
            return None
        a[c], a[piv] = a[piv], a[c]
        inv = pow(a[c][c], -1, p)
        a[c] = [x * inv % p for x in a[c]]
        for r in range(n):
            if r != c and a[r][c]:
                f = a[r][c]
                a[r] = [(x - f * y) % p for x, y in zip(a[r], a[c])]
    return [row[n:] for row in a]


def solve_mod_prime_power(rows, rhs, p, e):
    """Solve a square system modulo p^e by solving modulo p once and lifting one base-p digit at a time.

    Raises ArithmeticError when the matrix is singular modulo p (Lemma 4.1: then it is not invertible
    modulo any p^e).
    """
    inv = _eliminate_mod_p(rows, p)
    if inv is None:
        raise ArithmeticError("matrix is singular modulo p")
    n = len(rows)
    x = [0] * n
    stride = 1
    for _ in range(e):
        residual = [int(y) - sum(int(a) * v for a, v in zip(row, x)) for row, y in zip(rows, rhs)]
        if any(r % stride for r in residual):
            raise ArithmeticError("lifting failed a forward check")
        digit_rhs = [(r // stride) % p for r in residual]
        digit = [sum(a * b for a, b in zip(row, digit_rhs)) % p for row in inv]
        x = [v + stride * d for v, d in zip(x, digit)]
        stride *= p
    return [v % p**e for v in x]


def vandermonde(nodes, count, modulus):
    return [[pow(u, k, modulus) for k in range(count)] for u in nodes]


def taylor_nodes(ring, scale, steps):
    """Golden-power nodes u_t = s * phi^(-2t) = s * rho^(2t) in Z[phi]/p^e."""
    s = (reduce_fraction(scale, ring.modulus), 0)
    return [ring.mul(s, ring.pow(RHO, 2 * t)) for t in steps]


def taylor_record(ring, coefficients, node):
    """sum_k c_k u^k in Z[phi]/p^e for scalar rational coefficients c_k."""
    out = ZERO
    power = ONE
    for c in coefficients:
        out = ring.add(out, ring.mul((reduce_fraction(c, ring.modulus), 0), power))
        power = ring.mul(power, node)
    return out


def recover_taylor(p, e, scale, steps, mixed_records):
    """The golden bridge solver for a declared Taylor model of len(steps) coefficients.

    mixed_records are the records at the sorted steps after mixing by the golden kernel K. The solver
    unmixes them with kernel_solve, then solves the Vandermonde system in each branch. Returns the
    unmixed records and the coefficient vector recovered in each branch.
    """
    steps = list(steps)
    if steps != sorted(steps):
        raise ValueError("steps must be sorted")
    m = p**e
    ring = GoldenRing(m)
    roots = golden_roots(p, e)
    records, count = kernel_solve(ring, kernel_ratios(ring, steps), mixed_records, roots)
    if records is None or count != 1:
        raise ArithmeticError(f"mixing kernel is not invertible (solution count {count})")
    nodes = taylor_nodes(ring, scale, steps)
    branches = []
    for r in roots:
        design = vandermonde([evaluate(u, r, m) for u in nodes], len(steps), m)
        branches.append(solve_mod_prime_power(design, [evaluate(y, r, m) for y in records], p, e))
    return records, branches


def v_p(n, p):
    if n == 0:
        return float("inf")
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def collision_digits(p, e, scale, steps):
    """For each pair of steps, the number of base-p digits on which their nodes agree (min(e, v_p of the
    node difference)), in each branch. Distinct steps modulo the period give 0."""
    m = p**e
    ring = GoldenRing(m)
    roots = golden_roots(p, e)
    nodes = taylor_nodes(ring, scale, steps)
    out = {}
    for i in range(len(steps)):
        for j in range(i + 1, len(steps)):
            diff = ring.sub(nodes[i], nodes[j])
            out[(steps[i], steps[j])] = [min(e, v_p(evaluate(diff, r, m), p)) for r in roots]
    return out


__all__ = [
    "ONE", "RHO", "ZERO", "GoldenRing", "apply_kernel", "collision_digits", "dense_apply", "dense_kernel",
    "difference", "evaluate", "golden_roots", "kernel_ratios", "kernel_solve", "pivots", "recover_taylor",
    "reduce_fraction", "scalar_solve", "solve_mod_prime_power", "taylor_nodes", "taylor_record",
    "transpose_difference", "v_p", "vandermonde",
]
