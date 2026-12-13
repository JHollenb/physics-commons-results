"""Leading (order l^2) terms with matter: diamond volume and waist area (paper Sec. 7.2).

Not needed for the vacuum result; used for the remark on fixed-speed measurements. For random algebraic
curvature tensors in 4D (not Ricci-flat) we compute, with the same RNC/world-function method:
  volume:      V/V_flat - 1 = l^2 [a Ric(u,u) + b R]
  waist area:  A/A_flat - 1 = l^2 [c Ric(u,u) + d R]   (A = area of the 2-surface where the two cones meet)
and compare with Gibbons-Solodukhin (hep-th/0703098, Eqs. 73 and 81 at d = 4, tau = 2l):
  V/V_flat - 1 = -R tau^2/180 + Ric(u,u) tau^2/30,   A/A_flat - 1 = -R tau^2/72.
Then the fixed-speed statement: for unit u = gamma (1, beta n), the volumes measure Q(u,u) with
Q = Ric + (R/6) g. Over all directions n at one speed beta, the kernel of Q -> {Q(u,u)} is spanned by
Q_0 = diag(-beta^2, 1, 1, 1); it has R != 0. We check ranks (9 directions: +-e_i, (e_i+e_j)/sqrt2) for
beta = 3/5 and beta = sqrt(5)/3, with and without adding the waist area (which measures R).
"""
import os
import random
import sys
import time
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

from acd import R6, ang, eta, metric_pert, n, r, sphere, t, world_function

t0 = time.time()
rng = random.Random(9)
u = sp.symbols('u')


def riemann_random():
    def sym():
        m = [[sp.Rational(rng.randint(-3, 3), rng.randint(1, 2)) for _ in R6] for _ in R6]
        return [[m[a][b] + m[b][a] for b in R6] for a in R6]
    hs = [(sym(), sym()) for _ in range(2)]
    R = [[[[sum(h[a][c] * k[b][e] + h[b][e] * k[a][c] - h[a][e] * k[b][c] - h[b][c] * k[a][e] for h, k in hs)
            for e in R6] for c in R6] for b in R6] for a in R6]
    return R


rows = []
for trial in range(3):
    R = riemann_random()
    Ric = [[sum(eta[p] * R[p][a][p][b] for p in R6) for b in R6] for a in R6]
    Rs = sum(eta[a] * Ric[a][a] for a in R6)
    h2, h4 = metric_pert(R)
    x = [t, r * n[0], r * n[1], r * n[2]]
    s2p = sphere(world_function([-1, 0, 0, 0], x, h2, h4)[1].subs(t, u - 1)).subs(r, u)
    s2q = sphere(world_function(x, [1, 0, 0, 0], h2, h4)[1].subs(t, 1 - u)).subs(r, u)
    e2p, e2q = sp.expand(-s2p / u ** 2), sp.expand(-s2q / u ** 2)
    V0 = 2 * sp.pi / 3
    Vb = ang(sp.integrate(u ** 3 * (e2p + e2q), (u, 0, 1)))
    H2 = h2(x)
    s2 = sp.expand(sum(eta[a] * H2[a][a] for a in R6) / 2)
    f = sp.expand(s2 * r ** 2)
    Vj = ang(sp.integrate(sp.integrate(f, (r, 0, 1 - t)), (t, 0, 1)) + sp.integrate(sp.integrate(f, (r, 0, 1 + t)), (t, -1, 0)))
    vol = sp.simplify((Vb + Vj) / V0)
    # waist: r = 1 + (e2p + e2q)/2 at u = 1; tangential trace of h2 at x = (0, n)
    rho = (e2p.subs(u, 1) + e2q.subs(u, 1)) / 2
    Hn = h2([0, n[0], n[1], n[2]])
    Ptr = sum(((1 if i == j else 0) - n[i] * n[j]) * Hn[i + 1][j + 1] for i in range(3) for j in range(3))
    area = sp.simplify(ang(2 * rho + Ptr / 2) / (4 * sp.pi))
    rows.append((Ric[0][0], Rs, vol, area))
    print(f'trial {trial}: Ric(u,u)={Ric[0][0]} R={Rs}  volume {vol}  waist {area}', flush=True)
a, b = sp.symbols('a b')
ok = True
for idx, name, pred in [(2, 'volume', (sp.Rational(4, 30), -sp.Rational(4, 180))), (3, 'waist area', (0, -sp.Rational(4, 72)))]:
    sol = sp.solve([a * R00 + b * Rs - row[idx] for row in rows[:2] for R00, Rs in [(row[0], row[1])]], [a, b])
    res = sp.simplify(sol[a] * rows[2][0] + sol[b] * rows[2][1] - rows[2][idx])
    print(f'{name}: l^2 [ {sol[a]} Ric(u,u) + {sol[b]} R ],  held-out residual {res};  Gibbons-Solodukhin (tau=2l): '
          f'{pred[0]} Ric(u,u) + {pred[1]} R')
    ok = ok and res == 0 and (sol[a], sol[b]) == pred

# fixed-speed rank: unknown symmetric Ric (10 components); R = eta^ab Ric_ab
q = sp.symbols('q0:10')
idx = [(a_, b_) for a_ in R6 for b_ in R6 if a_ <= b_]
Ricv = [[0] * 4 for _ in R6]
for (a_, b_), sym_ in zip(idx, q):
    Ricv[a_][b_] = Ricv[b_][a_] = sym_
Rsc = sum(eta[a_] * Ricv[a_][a_] for a_ in R6)
for beta in (sp.Rational(3, 5), sp.sqrt(5) / 3):
    gam = 1 / sp.sqrt(1 - beta ** 2)
    dirs = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, 0, 0], [0, -1, 0], [0, 0, -1],
            [1 / sp.sqrt(2), 1 / sp.sqrt(2), 0], [1 / sp.sqrt(2), 0, 1 / sp.sqrt(2)], [0, 1 / sp.sqrt(2), 1 / sp.sqrt(2)]]
    rows_ = []
    for nv in dirs:
        uv = [gam] + [gam * beta * c for c in nv]
        val = sum(Ricv[a_][b_] * uv[a_] * uv[b_] for a_ in R6 for b_ in R6) - Rsc / 6  # Q(u,u) = Ric(u,u) - R/6
        rows_.append([sp.diff(val, v) for v in q])
    M9 = sp.Matrix(rows_)
    M10 = M9.col_join(sp.Matrix([[sp.diff(Rsc, v) for v in q]]))
    ker = M9.nullspace()
    kv = ker[0] / ker[0][0] if ker else None
    kerRic = sp.Matrix(4, 4, lambda a_, b_: kv[idx.index((min(a_, b_), max(a_, b_)))]) if ker else None
    Qk = (kerRic + (sum(eta[a_] * kerRic[a_, a_] for a_ in R6) / 6) * sp.diag(*eta)) if ker else None
    print(f'beta = {beta}: rank(9 volumes) = {M9.rank(simplify=True)}, rank(9 volumes + waist area) = {M10.rank(simplify=True)}; '
          f'kernel Ric ~ {[sp.nsimplify(sp.simplify(kerRic[i_, i_])) for i_ in R6]} (diagonal, off-diagonal zero: '
          f'{all(sp.simplify(kerRic[a_, b_]) == 0 for a_ in R6 for b_ in R6 if a_ != b_)}); '
          f'Q = Ric + (R/6) g on kernel ~ {[sp.simplify(Qk[i_, i_] / Qk[1, 1]) for i_ in R6]}; R on kernel = {sp.simplify(sum(eta[a_] * kerRic[a_, a_] for a_ in R6))}')
    ok = ok and M9.rank(simplify=True) == 9 and M10.rank(simplify=True) == 10 and sp.simplify(Qk[0, 0] / Qk[1, 1] + beta ** 2) == 0
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
