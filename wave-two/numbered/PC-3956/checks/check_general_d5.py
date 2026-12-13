"""Independent test of the corrected general-d formula at d = 5 (paper Eq. 6.5), with the full method.

acd_d.acd_volume_d is the dimension-general form of acd.acd_volume (world-function cones, edge shift, exact
sqrt(-g) series). First it is cross-checked against acd.acd_volume at d = 4. Then, for random 5D Weyl tensors
(E^2, H^2, D^2 independent in d = 5), the relative l^4 correction is compared with
  corrected: [(7d^3+58d^2+146d+116)E^2 + 3(d+2)(d+6)H^2 - (3/2)(d+2)D^2] / [90(d-1)(d+1)(d+2)(d+3)(d+4)] / V_flat
  Wang Eq. 79: [(7d^3+58d^2+146d+108)E^2 + 6(d+2)(d+6)H^2 - (3/2)(d+2)D^2] / [same] / V_flat,
with V_flat = 2/(d(d-1)) per unit sphere area. The nabla-nabla-Weyl term is not included.
"""
import os
import random
import sys
import time
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

from acd import acd_volume, random_traceless, weyl_from_EB
from acd_d import acd_volume_d

t0 = time.time()
ok = True
rng = random.Random(4)
C4 = weyl_from_EB(random_traceless(rng), random_traceless(rng))
a4 = acd_volume(C4)['total4']
b4 = acd_volume_d({k: C4[k[0]][k[1]][k[2]][k[3]] for k in product(range(4), repeat=4)}, 4)['total4']
print('d=4 cross-check acd vs acd_d:', a4, b4, a4 == b4, round(time.time() - t0, 1), 's', flush=True)
ok = ok and a4 == b4


def weyl_random(dim):
    et = [-1] + [1] * (dim - 1)
    Nd = range(dim)

    def sym():
        m = [[sp.Rational(rng.randint(-3, 3), rng.randint(1, 2)) for _ in Nd] for _ in Nd]
        return [[m[a][b] + m[b][a] for b in Nd] for a in Nd]
    hs = [(sym(), sym()) for _ in range(2)]
    R = {(a, b, c, e): sum(h[a][c] * k[b][e] + h[b][e] * k[a][c] - h[a][e] * k[b][c] - h[b][c] * k[a][e] for h, k in hs)
         for a, b, c, e in product(Nd, repeat=4)}
    g = [[et[a] if a == b else 0 for b in Nd] for a in Nd]
    Ric = [[sum(et[p] * R[p, a, p, b] for p in Nd) for b in Nd] for a in Nd]
    Rs = sum(et[a] * Ric[a][a] for a in Nd)
    C = {}
    for a, b, c, e in product(Nd, repeat=4):
        C[a, b, c, e] = (R[a, b, c, e]
                         - sp.Rational(1, dim - 2) * (g[a][c] * Ric[b][e] - g[a][e] * Ric[b][c] - g[b][c] * Ric[a][e] + g[b][e] * Ric[a][c])
                         + Rs / ((dim - 1) * (dim - 2)) * (g[a][c] * g[b][e] - g[a][e] * g[b][c]))
    return C


d = 5
den = 90 * (d - 1) * (d + 1) * (d + 2) * (d + 3) * (d + 4)
Vf = sp.Rational(2, d * (d - 1))
for trial in range(2):
    C = weyl_random(d)
    S = range(1, d)
    E2 = sum(C[0, i, 0, j] ** 2 for i in S for j in S)
    H2 = sum(C[0, i, j, k] ** 2 for i in S for j in S for k in S)
    D2 = sum(C[i, j, k, l] ** 2 for i in S for j in S for k in S for l in S)
    o = acd_volume_d(C, d)
    corr = ((7 * d ** 3 + 58 * d ** 2 + 146 * d + 116) * E2 + 3 * (d + 2) * (d + 6) * H2 - sp.Rational(3, 2) * (d + 2) * D2) / den / Vf
    wang = ((7 * d ** 3 + 58 * d ** 2 + 146 * d + 108) * E2 + 6 * (d + 2) * (d + 6) * H2 - sp.Rational(3, 2) * (d + 2) * D2) / den / Vf
    print(f'd=5 trial {trial}: E^2={E2} H^2={H2} D^2={D2}')
    print(f'   computed {o["total4"]}  (pieces {o})')
    print(f'   corrected formula {corr}  equal: {o["total4"] == corr};   Wang Eq.79 {wang}', round(time.time() - t0, 1), 's', flush=True)
    ok = ok and o['total4'] == corr and o['V2'] == 0
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
