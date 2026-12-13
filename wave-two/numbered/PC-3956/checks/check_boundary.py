"""Cone boundaries from the world function (paper Sec. 3.2-3.4), compared with Wang's Eq. 74.

Write the upper cone as r = u (1 + e2(u,n) + e4(u,n)), u = 1 - t, and the lower cone with u = 1 + t (l = 1).
For random vacuum Weyl data we check:
  1. e2 = E_ij n^i n^j / 6 exactly, on both cones, for every u (pointwise on the sphere).
  2. The angular average <e4 + e2^2>(u) as a polynomial in u, fitted to E^2 and B^2, on both cones.
  3. The same average computed from Wang's Eq. 74 (his abridged r^+), as a polynomial in u.
  4. The boundary volume term  (1/V0) * sum over cones  int dOmega int_0^1 du u^3 (e4 + e2^2)  =  E^2/36 + B^2/225.
"""
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

from acd import (EB_invariants, ang, check_riemann, cone, metric_pert, n, r, random_traceless, sphere, t,
                 weyl_from_EB, world_function)

t0 = time.time()
rng = random.Random(1)
u = sp.symbols('u')
I3 = range(3)
Z = [[0] * 3 for _ in I3]
ok = True
avg = {}
for name, (E, B) in {'pure E': (random_traceless(rng), Z), 'pure B': (Z, random_traceless(rng)),
                     'generic': (random_traceless(rng), random_traceless(rng))}.items():
    C = weyl_from_EB(E, B)
    check_riemann(C)
    E2, B2, _ = EB_invariants(C)
    h2, h4 = metric_pert(C)
    x = [t, r * n[0], r * n[1], r * n[2]]
    sp_ = [sphere(e.subs(t, u - 1)) for e in world_function([-1, 0, 0, 0], x, h2, h4)]
    sq_ = [sphere(e.subs(t, 1 - u)) for e in world_function(x, [1, 0, 0, 0], h2, h4)]
    e2p, e4p = cone(sp_, u)
    e2q, e4q = cone(sq_, u)
    Enn = sum(E[i][j] * n[i] * n[j] for i in I3 for j in I3)
    c1 = sphere(e2p - Enn / 6) == 0 and sphere(e2q - Enn / 6) == 0
    four_pi = 4 * sp.pi
    ap = sp.expand(ang(e4p + e2p ** 2) / four_pi)
    aq = sp.expand(ang(e4q + e2q ** 2) / four_pi)
    # Wang Eq. 74, upper cone, l = 1, t = 1 - u: r+ = u {1 + a2 + a4}
    H = [[[C[0][i + 1][j + 1][k + 1] for k in I3] for j in I3] for i in I3]
    tt = 1 - u
    EEn = sum(E[i][k] * E[k][j] * n[i] * n[j] for i in I3 for j in I3 for k in I3)
    br = sum(n[i] * n[j] * (sum(E[i][l] * E[l][j] for l in I3)
                            + sum((sum(H[i][m][j] * H[l][m][k] for m in I3) - E[i][j] * E[l][k]) * n[l] * n[k]
                                  for l in I3 for k in I3)) for i in I3 for j in I3)
    a2 = Enn / 6
    a4 = Enn ** 2 / 24 - EEn * tt / 45 + u ** 2 * br / 90
    aw = sp.expand(ang(a4 + a2 ** 2) / four_pi)
    V0 = 2 * sp.pi / 3
    Vb = sp.simplify((ang(sp.integrate(u ** 3 * (e4p + e2p ** 2 + e4q + e2q ** 2), (u, 0, 1)))) / V0)
    print(f'{name}: E^2={E2} B^2={B2}')
    print(f'   e2 = E_nn/6 on both cones: {c1}')
    print(f'   <e4+e2^2>(u) lower cone: {sp.factor(ap)}')
    print(f'   <e4+e2^2>(u) upper cone: {sp.factor(aq)}')
    print(f'   <a4+a2^2>(u) from Wang Eq.74: {sp.factor(aw)}   equal to ours: {sp.expand(aw - aq) == 0}')
    print(f'   boundary volume term: {Vb}   E^2/36 + B^2/225 = {E2 / 36 + B2 / 225}')
    avg[name] = (E2, B2, aq)
    ok = ok and c1 and sp.expand(ap - aq) == 0 and sp.expand(aw - aq) == 0 and sp.simplify(Vb - E2 / 36 - B2 / 225) == 0
# closed form of <e4 + e2^2>(u) in terms of E^2, B^2
cE = sp.expand(avg['pure E'][2] / avg['pure E'][0])
cB = sp.expand(avg['pure B'][2] / avg['pure B'][1])
E2g, B2g, ag = avg['generic']
print('closed form: <e4 + e2^2>(u) = E^2 (', cE, ') + B^2 (', cB, ')')
print('   holds on generic sample:', sp.expand(ag - E2g * cE - B2g * cB) == 0)
ok = ok and sp.expand(ag - E2g * cE - B2g * cB) == 0
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
