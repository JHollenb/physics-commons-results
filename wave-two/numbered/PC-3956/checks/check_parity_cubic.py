"""The cubic RNC term -(1/6) nabla R x^3 does not contribute through relative order l^4 (paper Sec. 3.1).

Its first-order effect is linear in a cubic metric perturbation h3. Under x -> -x the diamond maps to itself
(p <-> q) and h3 changes sign, so the first-order volume change vanishes. We check this directly with
random cubic symmetric perturbations h3_ab(x) (not even required to come from a curvature tensor):
first-order world-function shift sigma3 = (1/2) int_0^1 h3_ab(z(s)) D^a D^b ds for both cones,
boundary term int du u^3 (e3_lower + e3_upper) and Jacobian term (1/2) tr h3 over the flat diamond.
Cross terms h2*h3 are O(lam^5) and odd under the same map; (h3)^2 is O(lam^6).
"""
import os
import random
import sys
import time
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

from acd import R6, ang, eta, n, r, s, sphere, t

t0 = time.time()
rng = random.Random(2)
X = sp.symbols('X0:4')
monos = [X[a] * X[b] * X[c] for a, b, c in product(R6, repeat=3) if a <= b <= c]
u = sp.symbols('u')
ok = True
for trial in range(3):
    h3 = [[0] * 4 for _ in R6]
    for a in R6:
        for b in range(a, 4):
            h3[a][b] = h3[b][a] = sum(sp.Rational(rng.randint(-4, 4), rng.randint(1, 3)) * m for m in monos)
    x = [t, r * n[0], r * n[1], r * n[2]]

    def sigma3(A, Bp):
        D = [Bp[a] - A[a] for a in R6]
        z = {X[a]: A[a] + s * D[a] for a in R6}
        q = sp.expand(sum(h3[a][b].subs(z) * D[a] * D[b] for a in R6 for b in R6))
        return sp.integrate(q, (s, 0, 1)) / 2
    s3p = sphere(sigma3([-1, 0, 0, 0], x).subs(t, u - 1)).subs(r, u)
    s3q = sphere(sigma3(x, [1, 0, 0, 0]).subs(t, 1 - u)).subs(r, u)
    e3p, e3q = sp.expand(-s3p / u ** 2), sp.expand(-s3q / u ** 2)
    Vb = ang(sp.integrate(sp.expand(u ** 3 * (e3p + e3q)), (u, 0, 1)))
    tr3 = sp.expand(sum(eta[a] * h3[a][a] for a in R6).subs({X[a]: x[a] for a in R6}) / 2)
    f = sp.expand(tr3 * r ** 2)
    Vj = ang(sp.integrate(sp.integrate(f, (r, 0, 1 - t)), (t, 0, 1)) + sp.integrate(sp.integrate(f, (r, 0, 1 + t)), (t, -1, 0)))
    # control: the same functional on the lower half alone is generically nonzero
    Vlow = ang(sp.integrate(sp.expand(u ** 3 * e3p), (u, 0, 1)))
    print(f'trial {trial}: boundary {sp.simplify(Vb)}, jacobian {sp.simplify(Vj)}, (control: lower cone alone {sp.simplify(Vlow)})')
    ok = ok and sp.simplify(Vb) == 0 and sp.simplify(Vj) == 0 and sp.simplify(Vlow) != 0
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
