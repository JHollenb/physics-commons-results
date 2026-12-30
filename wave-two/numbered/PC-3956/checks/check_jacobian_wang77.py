"""Volume element sqrt(-g) at quartic order, and where Wang's Eq. 77 departs from his Eq. 76 (paper Sec. 3.6, 6.1).

With x = (t, r n):
  1. Our sqrt(-g) series (from h2, h4) equals Wang's Eq. 76, -(1/180) C^g_m^a_n C_g r a s x^m x^n x^r x^s, pointwise.
  2. Decompose Eq. 76 by powers of t. The t^4 and r^4 parts agree with Wang's Eq. 77 pointwise on the sphere;
     the t^1 and t^3 parts are odd in n and average to zero; the t^2 r^2 part differs.
  3. The t^2 r^2 coefficient of Eq. 76 is -(1/180) Q_ij n^i n^j with
        Q_ij = 2 E_kl D_kilj - 2 E_ik E_kj + 2 H_kli H_klj + 2 H_kli H_lkj        (paper Eq. 3.8)
     (checked pointwise), whose trace is 3 H^2 = 6 B^2 (the E terms cancel by the vacuum condition D_kikj = E_ij).
     Wang's bracket  2 E^lk D_likj + 4 H^l_i^k H_(l|j|k) + 2 E_ik E^k_j  has trace 2E^2 + 3H^2 + 2E^2 = 4E^2 + 3H^2.
  4. Integrated over the flat diamond: ours -E^2/1260 + B^2/3150; with Eq. 77, -17 E^2/18900 + B^2/3150.
"""
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

from acd import (EB_invariants, R6, ang, check_riemann, eta, metric_pert, n, r, random_traceless, sphere, t,
                 weyl_from_EB)

t0 = time.time()
rng = random.Random(11)
I3 = range(3)
ok = True
jac = []
for trial in range(3):
    E_in, B_in = random_traceless(rng), random_traceless(rng)
    if trial == 0:
        B_in = [[0] * 3 for _ in I3]
    if trial == 1:
        E_in = [[0] * 3 for _ in I3]
        B_in = [[1, 0, 0], [0, -1, 0], [0, 0, 0]]
    C = weyl_from_EB(E_in, B_in)
    check_riemann(C)
    E2, B2, _ = EB_invariants(C)
    E = [[C[0][i + 1][0][j + 1] for j in I3] for i in I3]
    H = [[[C[0][i + 1][j + 1][k + 1] for k in I3] for j in I3] for i in I3]
    D = [[[[C[i + 1][j + 1][k + 1][l + 1] for l in I3] for k in I3] for j in I3] for i in I3]
    H2 = sum(H[i][j][k] ** 2 for i in I3 for j in I3 for k in I3)
    h2, h4 = metric_pert(C)
    x = [t, r * n[0], r * n[1], r * n[2]]
    Hh, H4 = h2(x), h4(x)
    tr2 = sum(eta[a] * Hh[a][a] for a in R6)
    tr4 = sum(eta[a] * H4[a][a] for a in R6)
    trsq = sum(eta[a] * Hh[a][b] * eta[b] * Hh[b][a] for a in R6 for b in R6)
    s4 = sp.expand(tr4 / 2 + tr2 ** 2 / 8 - trsq / 4)  # sqrt(-det(eta + h)) at quartic order (tr h2 = 0)
    M = [[sum(C[g][m][a][v] * x[m] * x[v] for m in R6 for v in R6) for a in R6] for g in R6]
    w76 = sp.expand(-sp.Rational(1, 180) * sum(eta[g] * eta[a] * M[g][a] ** 2 for g in R6 for a in R6))
    c1 = sphere(s4 - w76) == 0
    # Wang Eq. 77
    nn = n
    q2w = sum((2 * sum(E[l][k] * D[l][i][k][j] for l in I3 for k in I3)
               + 4 * sum(H[l][i][k] * (H[l][j][k] + H[k][j][l]) / 2 for l in I3 for k in I3)
               + 2 * sum(E[i][k] * E[k][j] for k in I3)) * nn[i] * nn[j] for i in I3 for j in I3)
    q4w = sum((E[i][j] * E[l][k] - 2 * sum(H[i][m][j] * H[l][m][k] for m in I3)
               + sum(D[m][i][p][j] * D[m][l][p][k] for m in I3 for p in I3)) * nn[i] * nn[j] * nn[l] * nn[k]
              for i in I3 for j in I3 for l in I3 for k in I3)
    w77 = sp.expand(-sp.Rational(1, 180) * (E2 * t ** 4 + q2w * r ** 2 * t ** 2 + q4w * r ** 4))
    c76 = sp.Poly(sphere(w76), t).as_dict()
    c77 = sp.Poly(sphere(w77), t).as_dict()
    get = lambda dct, k: dct.get((k,), sp.Integer(0))
    same_t4 = sphere(get(c76, 4) - get(c77, 4)) == 0
    same_t0 = sphere(get(c76, 0) - get(c77, 0)) == 0
    odd_avg = [ang(get(c76, k)) for k in (1, 3)]
    # correct t^2 r^2 matrix
    Q = sum((2 * sum(E[k][l] * D[k][i][l][j] for k in I3 for l in I3) - 2 * sum(E[i][k] * E[k][j] for k in I3)
             + 2 * sum(H[k][l][i] * H[k][l][j] for k in I3 for l in I3)
             + 2 * sum(H[k][l][i] * H[l][k][j] for k in I3 for l in I3)) * nn[i] * nn[j] for i in I3 for j in I3)
    c_Q = sphere(get(c76, 2) - (-sp.Rational(1, 180)) * Q * r ** 2) == 0
    trQ = sp.simplify(ang(Q) * 3 / (4 * sp.pi))  # trace = 3 <Q_ij n^i n^j>
    tr_parts = [sp.simplify(ang(e) * 3 / (4 * sp.pi)) for e in (
        sum(2 * sum(E[l][k] * D[l][i][k][j] for l in I3 for k in I3) * nn[i] * nn[j] for i in I3 for j in I3),
        sum(4 * sum(H[l][i][k] * (H[l][j][k] + H[k][j][l]) / 2 for l in I3 for k in I3) * nn[i] * nn[j] for i in I3 for j in I3),
        sum(2 * sum(E[i][k] * E[k][j] for k in I3) * nn[i] * nn[j] for i in I3 for j in I3))]
    V0 = 2 * sp.pi / 3
    flat_int = lambda f: ang(sp.integrate(sp.integrate(sp.expand(f * r ** 2), (r, 0, 1 - t)), (t, 0, 1))
                             + sp.integrate(sp.integrate(sp.expand(f * r ** 2), (r, 0, 1 + t)), (t, -1, 0)))
    j76 = sp.simplify(flat_int(w76) / V0)
    j77 = sp.simplify(flat_int(w77) / V0)
    print(f'trial {trial}: E^2={E2} B^2={B2}')
    print(f'   ours == Eq.76 pointwise: {c1}; t^4 parts agree: {same_t4}; r^4 parts agree: {same_t0}; '
          f'odd-t parts average to {odd_avg}')
    print(f'   Eq.76 t^2r^2 coefficient == -(1/180) Q_ij n n: {c_Q};  tr Q = {trQ} (3H^2 = {3 * H2}, 6B^2 = {6 * B2})')
    print(f'   traces of Wang Eq.77 bracket terms [E.D, sym HH, EE] = {tr_parts}  (2E^2 = {2 * E2});  total = {sum(tr_parts)}')
    print(f'   Jacobian volume term: Eq.76 -> {j76} (-E^2/1260 + B^2/3150 = {-E2 / 1260 + B2 / 3150});  '
          f'Eq.77 -> {j77} (-17E^2/18900 + B^2/3150 = {-17 * E2 / 18900 + B2 / 3150})')
    ok = ok and c1 and same_t4 and same_t0 and odd_avg == [0, 0] and c_Q and trQ == 3 * H2 == 6 * B2
    ok = ok and tr_parts == [2 * E2, 3 * H2, 2 * E2]
    ok = ok and sp.simplify(j76 - (-E2 / 1260 + B2 / 3150)) == 0 and sp.simplify(j77 - (-17 * E2 / 18900 + B2 / 3150)) == 0
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
if not ok:
    sys.exit(1)
