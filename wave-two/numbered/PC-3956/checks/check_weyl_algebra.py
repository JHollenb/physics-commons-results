"""Algebra of the 4D vacuum Weyl tensor used in the paper (Sec. 2.2 and Sec. 6.1).

For random symmetric traceless E, B (exact rationals) we build C_abcd (acd.weyl_from_EB) and check:
  1. Riemann symmetries, cyclic identity, Ricci-flatness; E and B are recovered.
  2. H^2 = H_ijk H_ijk = 2 B^2 and D^2 = D_ijkl D_ijkl = 4 E^2  (H_ijk = C_0ijk, D_ijkl = C_ijkl).
  3. C_abcd C^abcd = 8 (E^2 - B^2)  (frame independent).
  4. Bel-Robinson tensor T_abcd = C_aecf C_b^e_d^f + *C_aecf *C_b^e_d^f satisfies T(u,u,u,u) = E(u)^2 + B(u)^2
     for the frame vector u and for a boosted unit vector u' (E(u'), B(u') computed in the boosted frame);
     T is totally symmetric and traceless.
  5. The l^8 volume coefficient (17 E^2 + 3 B^2)/630 equals [10 T(u,u,u,u) + (7/8) C_abcd C^abcd]/630.
  6. For P_abcd = 10 T_abcd + (7/8) C.C g_(ab g_cd), the double trace P^a_a^c_c equals 7 C.C (so C.C, and then T,
     are recovered from the quartic form u -> P(u,u,u,u), paper Sec. 7.1).
  7. Its recovered data give (C.*C)^2 = 4 T.T - (C.C)^2, in the original and boosted frames.
  8. A 35-point timelike simplex grid determines the quartic and hence recovers that invariant.
"""
import os
import random
import sys
import time
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

from acd import EB_invariants, check_riemann, random_traceless, weyl_from_EB

t0 = time.time()
rng = random.Random(5)
N = range(4)
eta = [-1, 1, 1, 1]
ok = True


def lorentz(v, nvec):
    gm = 1 / sp.sqrt(1 - v ** 2)
    L = [[sp.Integer(0)] * 4 for _ in N]
    L[0][0] = gm
    for i in range(3):
        L[0][i + 1] = L[i + 1][0] = gm * v * nvec[i]
        for j in range(3):
            L[i + 1][j + 1] = (1 if i == j else 0) + (gm - 1) * nvec[i] * nvec[j]
    return L


def transform(C, L):
    """Components in the new frame e'_A = L[A][B] e_B."""
    cur = {idx: C[idx[0]][idx[1]][idx[2]][idx[3]] for idx in product(N, repeat=4)}
    for k in range(4):
        new = {}
        for idx in product(N, repeat=4):
            new[idx] = sum(L[idx[k]][B] * cur[idx[:k] + (B,) + idx[k + 1:]] for B in N if L[idx[k]][B] != 0)
        cur = new
    return [[[[sp.sympify(cur[(a, b, c, d)]) for d in N] for c in N] for b in N] for a in N]


def full_contraction(left, right):
    return sum(eta[a] * eta[b] * eta[c] * eta[d] * left[a, b, c, d] * right[a, b, c, d]
               for a, b, c, d in product(N, repeat=4))


simplex = [(i, j, k) for i, j, k in product(range(5), repeat=3) if i + j + k <= 4]
sampling = sp.Matrix([[i ** a * j ** b * k ** c for a, b, c in simplex] for i, j, k in simplex])
sampling_inverse = sampling.inv()


for trial in range(2):
    E = random_traceless(rng)
    B = random_traceless(rng)
    C = weyl_from_EB(E, B)
    check_riemann(C)  # symmetries, cyclic identity, Ricci-flat (asserts)
    E2, B2, EB = EB_invariants(C)
    E2in = sum(E[i][j] ** 2 for i in range(3) for j in range(3))
    B2in = sum(B[i][j] ** 2 for i in range(3) for j in range(3))
    I3 = range(3)
    H2 = sum(C[0][i + 1][j + 1][k + 1] ** 2 for i in I3 for j in I3 for k in I3)
    D2 = sum(C[i + 1][j + 1][k + 1][l + 1] ** 2 for i in I3 for j in I3 for k in I3 for l in I3)
    CC = sum(eta[a] * eta[b] * eta[c] * eta[d] * C[a][b][c][d] ** 2 for a, b, c, d in product(N, repeat=4))
    # dual *C_abcd = (1/2) eps_abef C^ef_cd with eps_0123 = 1
    eps = lambda a, b, c, d: sp.LeviCivita(a, b, c, d)
    Cd = [[[[sp.Rational(1, 2) * sum(eps(a, b, e, f) * eta[e] * eta[f] * C[e][f][c][d] for e in N for f in N)
             for d in N] for c in N] for b in N] for a in N]
    T = {}
    for a, b, c, d in product(N, repeat=4):
        T[a, b, c, d] = sum(eta[e] * eta[f] * (C[a][e][c][f] * C[b][e][d][f] + Cd[a][e][c][f] * Cd[b][e][d][f])
                            for e in N for f in N)
    components = list(product(N, repeat=4))
    weyl = {(a, b, c, d): C[a][b][c][d] for a, b, c, d in components}
    dual = {(a, b, c, d): Cd[a][b][c][d] for a, b, c, d in components}
    J = full_contraction(weyl, dual)
    TT = full_contraction(T, T)
    # Work at unnormalized timelike vectors (10, i, j, k) by homogeneity.
    values = []
    for position in simplex:
        u = (10, *position)
        norm_squared = sum(eta[a] * u[a] ** 2 for a in N)
        superenergy = sum(T[a, b, c, d] * u[a] * u[b] * u[c] * u[d] for a, b, c, d in components)
        values.append(10 * superenergy + sp.Rational(7, 8) * CC * norm_squared ** 2)
    coefficients = dict(zip(simplex, sampling_inverse * sp.Matrix(values)))
    P = {}
    for indices in components:
        monomial = tuple(indices.count(a) for a in N)
        multiplicity = sp.factorial(4) / sp.prod(sp.factorial(count) for count in monomial)
        P[indices] = coefficients[monomial[1:]] / (multiplicity * 10 ** monomial[0])
    recovered_I = sum(eta[a] * eta[b] * P[a, a, b, b] for a, b in product(N, repeat=2)) / 7
    recovered_T = {}
    for a, b, c, d in components:
        pairings = (int(a == b and c == d) * eta[a] * eta[c]
                    + int(a == c and b == d) * eta[a] * eta[b]
                    + int(a == d and b == c) * eta[a] * eta[b])
        metric_product = sp.Rational(pairings, 3)
        recovered_T[a, b, c, d] = (P[a, b, c, d] - sp.Rational(7, 8) * recovered_I * metric_product) / 10
    sym = all(T[a, b, c, d] == T[p] for a, b, c, d in product(N, repeat=4)
              for p in [(b, a, c, d), (c, b, a, d), (a, b, d, c), (d, b, c, a)])
    trace = all(sum(eta[a] * T[a, a, c, d] for a in N) == 0 for c, d in product(N, repeat=2))
    W0 = T[0, 0, 0, 0]
    # boosted frame
    nv = [sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(2, 3)]
    L = lorentz(sp.Rational(3, 5), nv)
    Cb = transform(C, L)
    check_riemann(Cb)
    E2b, B2b, EBb = EB_invariants(Cb)
    ub = L[0]  # components of the boosted frame's time vector in the original frame
    Wb = sum(T[a, b, c, d] * ub[a] * ub[b] * ub[c] * ub[d] for a, b, c, d in product(N, repeat=4))
    CCb = sum(eta[a] * eta[b] * eta[c] * eta[d] * Cb[a][b][c][d] ** 2 for a, b, c, d in product(N, repeat=4))
    res = {
        'E,B recovered': (E2 == E2in and B2 == B2in),
        'H^2 = 2B^2': H2 == 2 * B2,
        'D^2 = 4E^2': D2 == 4 * E2,
        'C.C = 8(E^2-B^2)': CC == 8 * (E2 - B2),
        'C.C frame independent': CCb == CC,
        '|C.*C| = 16 |E.B|': J ** 2 == 256 * EB ** 2,
        '4 T.T = (C.C)^2 + (C.*C)^2': 4 * TT == CC ** 2 + J ** 2,
        '4 T.T - (C.C)^2 = 256 (E.B)^2 in boosted frame': sp.simplify(4 * TT - CCb ** 2 - 256 * EBb ** 2) == 0,
        '35 volumes recover I, T and J squared': (recovered_I == CC and recovered_T == T
                                                and 4 * full_contraction(recovered_T, recovered_T) - recovered_I ** 2 == J ** 2),
        'T totally symmetric': sym,
        'T traceless': trace,
        'T(u,u,u,u) = E^2+B^2': W0 == E2 + B2,
        "T(u',u',u',u') = E'^2+B'^2 (boost v=3/5)": sp.simplify(Wb - (E2b + B2b)) == 0,
        'E^2-B^2 boost invariant': sp.simplify((E2b - B2b) - (E2 - B2)) == 0,
        '(17E^2+3B^2) = 10 T(uuuu) + (7/8) C.C': sp.simplify(17 * E2 + 3 * B2 - 10 * W0 - sp.Rational(7, 8) * CC) == 0,
        "same in boosted frame": sp.simplify(17 * E2b + 3 * B2b - 10 * Wb - sp.Rational(7, 8) * CC) == 0,
        'P = 10T + (7/8)C.C g_(ab g_cd): double trace / 7 = C.C': sp.simplify(sum(
            eta[a] * eta[c] * (10 * T[a, a, c, c] + sp.Rational(7, 8) * CC * ((1 if a == c else 0) * 2 * eta[a] * eta[c] + eta[a] * eta[c]) / 3)
            for a in N for c in N) / 7 - CC) == 0,
    }
    print(f'trial {trial}: E^2={E2} B^2={B2} boosted E^2={E2b} B^2={B2b}')
    for k, v in res.items():
        print(f'   {k}: {v}')
        ok = ok and bool(v)
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
if not ok:
    raise SystemExit(1)
