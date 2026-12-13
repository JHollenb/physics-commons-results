"""Exact causal-diamond volume in a constant-amplitude vacuum plane wave (paper Sec. 4.2-4.3).

Brinkmann metric  ds^2 = -2 du dv + dx^2 + dy^2 + kappa (x^2 - y^2) du^2,  k = sqrt(kappa).
Endpoints p = (u,v,x,y) = (0,0,0,0), q = (L, L, 0, 0); proper time tau = sqrt(2 L L) = sqrt(2) L, l = tau/2.
Checks:
  1. The metric is Ricci-flat and sqrt(-g) = 1; the axis x = y = 0, v = u is a geodesic; in the orthonormal frame
     e0 = (d_u + d_v)/sqrt2, e1 = d_x, e2 = d_y, e3 = (d_u - d_v)/sqrt2 the electric and magnetic parts have
     E^2 = B^2 = kappa^2/2.
  2. The transverse minimizers solve x'' = K x, and the minimal costs are x^T P(s) x with
     P = diag(k coth(ks), k cot(ks)) (from p) and Q = diag(k coth(k(L-s)), k cot(k(L-s))) (to q).
  3. V = pi v1^2 int_0^L ds / sqrt(det S),  S = P + Q, reproduces V_flat = pi tau^4/24 at kappa = 0.
  4. V/V_flat = 1 + kappa^2 tau^4/1008 + O(kappa^4 tau^8) = 1 + kappa^2 l^4/63 + ...
  5. The exact integral, evaluated numerically for small kappa, approaches the series.
"""
import time
from itertools import product

import mpmath as mp
import sympy as sp

t0 = time.time()
ok = True
U, Vv, X, Y = sp.symbols('u v x y', real=True)
kap, k, L, s, tau, eps = sp.symbols('kappa k L s tau epsilon', positive=True)
crd = [U, Vv, X, Y]
N = range(4)
Hf = kap * (X ** 2 - Y ** 2)
g = sp.Matrix([[Hf, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
gi = g.inv()
print('det g =', sp.simplify(g.det()))
ok = ok and sp.simplify(g.det()) == -1
Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], crd[c]) + sp.diff(g[d, c], crd[b]) - sp.diff(g[b, c], crd[d]))
                         for d in N) / 2) for c in N] for b in N] for a in N]
Rup = [[[[sp.simplify(sp.diff(Gam[a][d][b], crd[c]) - sp.diff(Gam[a][c][b], crd[d])
                      + sum(Gam[a][c][e] * Gam[e][d][b] - Gam[a][d][e] * Gam[e][c][b] for e in N))
          for d in N] for c in N] for b in N] for a in N]
Rl = [[[[sp.simplify(sum(g[a, p] * Rup[p][b][c][d] for p in N)) for d in N] for c in N] for b in N] for a in N]
Ric = sp.Matrix(4, 4, lambda b, d: sp.simplify(sum(Rup[a][b][a][d] for a in N)))
print('Ricci = 0:', Ric == sp.zeros(4))
ok = ok and Ric == sp.zeros(4)
# axis geodesic: x(tau) = (tau/sqrt2, tau/sqrt2, 0, 0); acceleration = Gamma U U at x=y=0
Uvec = [1 / sp.sqrt(2), 1 / sp.sqrt(2), 0, 0]
acc = [sp.simplify(sum(Gam[a][b][c] * Uvec[b] * Uvec[c] for b in N for c in N).subs({X: 0, Y: 0})) for a in N]
print('axis is a geodesic (Gamma U U = 0 on axis):', acc)
ok = ok and all(a_ == 0 for a_ in acc)
# orthonormal frame on the axis and E, B
fr = [Uvec, [0, 0, 1, 0], [0, 0, 0, 1], [1 / sp.sqrt(2), -1 / sp.sqrt(2), 0, 0]]
g0 = g.subs({X: 0, Y: 0})
gram = sp.Matrix(4, 4, lambda A, Bq: sp.simplify(sum(g0[a, b] * fr[A][a] * fr[Bq][b] for a in N for b in N)))
print('frame Gram matrix:', gram.tolist())
ok = ok and gram == sp.diag(-1, 1, 1, 1)
Cf = {}
for A, B_, C_, D in product(N, repeat=4):
    Cf[A, B_, C_, D] = sp.simplify(sum(Rl[a][b][c][d].subs({X: 0, Y: 0}) * fr[A][a] * fr[B_][b] * fr[C_][c] * fr[D][d]
                                       for a, b, c, d in product(N, repeat=4)))
Em = sp.Matrix(3, 3, lambda i, j: Cf[0, i + 1, 0, j + 1])
Bm = sp.Matrix(3, 3, lambda l_, i: sp.Rational(1, 2) * sum(sp.LeviCivita(j, kk, l_) * Cf[0, i + 1, j + 1, kk + 1]
                                                            for j in range(3) for kk in range(3)))
E2 = sp.simplify(sum(e ** 2 for e in Em))
B2 = sp.simplify(sum(e ** 2 for e in Bm))
print('E =', Em.tolist(), ' E^2 =', E2, '   B^2 =', B2)
ok = ok and E2 == kap ** 2 / 2 and B2 == kap ** 2 / 2

# 2. minimal transverse action from the origin to X at u = s: x(w) = X f(w)/f(s), cost = X^2 f'(s)/f(s)
w = sp.symbols('w', positive=True)
for f, Kd in [(sp.sinh(k * w), k ** 2), (sp.sin(k * w), -k ** 2)]:
    el = sp.simplify(sp.diff(f, w, 2) - Kd * f)  # Euler-Lagrange x'' = K x
    xs = f / f.subs(w, s)
    cost = sp.simplify(sp.integrate(sp.diff(xs, w) ** 2 + Kd * xs ** 2, (w, 0, s)))
    print(f'  K = {Kd}: EL residual {el}, cost/X^2 = {cost}, f\'(s)/f(s) = {sp.simplify(sp.diff(f, w).subs(w, s) / f.subs(w, s))}')
    ok = ok and el == 0 and sp.simplify(cost - sp.diff(f, w).subs(w, s) / f.subs(w, s)) == 0
Sp = k * sp.cosh(k * s) / sp.sinh(k * s) + k * sp.cosh(k * (L - s)) / sp.sinh(k * (L - s))
Sm = k * sp.cos(k * s) / sp.sin(k * s) + k * sp.cos(k * (L - s)) / sp.sin(k * (L - s))
print('S+ closed form check:', sp.simplify(Sp - k * sp.sinh(k * L) / (sp.sinh(k * s) * sp.sinh(k * (L - s)))) == 0)

# 3./4. volume. v1 = L. V = pi L^2 int_0^L ds (S+ S-)^(-1/2)
integrand = 1 / sp.sqrt(Sp * Sm)
ser = sp.series(integrand.subs(k, eps * k), eps, 0, 6).removeO().subs(eps, 1)
ser = sp.expand(sp.simplify(ser))
I = sp.integrate(ser, (s, 0, L))
V = sp.pi * L ** 2 * I
Vflat = sp.pi * tau ** 4 / 24
ratio = sp.expand(sp.simplify(V.subs(L, tau / sp.sqrt(2)) / Vflat))
print('V/V_flat through k^4 =', ratio)
coef = ratio.coeff(k, 4).coeff(tau, 4)
print('flat term:', ratio.subs(k, 0), '  k^2 term:', ratio.coeff(k, 2), '  coefficient of kappa^2 tau^4:', coef,
      '  => kappa^2 l^4 coefficient:', coef * 16)
ok = ok and ratio.subs(k, 0) == 1 and ratio.coeff(k, 2) == 0 and coef == sp.Rational(1, 1008)
print('corrected formula: (17/630 E^2 + 1/210 B^2) l^4 with E^2=B^2=kappa^2/2, l=tau/2 ->',
      (sp.Rational(17, 630) + sp.Rational(1, 210)) / 2 / 16, ' Wang Eq.79 ->', (sp.Rational(127, 4725) + sp.Rational(1, 105)) / 2 / 16)

# 5. exact integral numerically (no series), kappa small, tau = 1
mp.mp.dps = 40
for kv in ['0.1', '0.01', '0.001']:
    kv = mp.mpf(kv)
    kk = mp.sqrt(kv)
    Lv = 1 / mp.sqrt(2)
    fS = lambda sv: (kk * mp.sinh(kk * Lv) / (mp.sinh(kk * sv) * mp.sinh(kk * (Lv - sv)))
                     * kk * mp.sin(kk * Lv) / (mp.sin(kk * sv) * mp.sin(kk * (Lv - sv))))
    Vn = mp.pi * Lv ** 2 * mp.quad(lambda sv: 1 / mp.sqrt(fS(sv)), [0, Lv])
    rel = (Vn / (mp.pi / 24) - 1) / kv ** 2
    print(f'  kappa={mp.nstr(kv, 3)}: (V/V_flat - 1)/(kappa^2 tau^4) = {mp.nstr(rel, 15)}   (1/1008 = {mp.nstr(mp.mpf(1) / 1008, 15)})')
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
