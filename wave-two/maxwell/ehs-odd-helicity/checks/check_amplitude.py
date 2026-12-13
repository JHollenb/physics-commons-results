"""Six-photon low-energy reducible amplitude: exact tree exchange vs local constant-field term.

Vertex: generic quartic Lagrangian L4 = c1 (F.F)^2 + c2 (F.*F)^2 (any one-loop EH/Weisskopf
weak-field term has this form).  H(F) = dL4/dF_{mu nu} (cubic).  For a split S|S^c of the six
photons, H_S = multilinear part of H on the photons in S, q = sum_{i in S} k_i.
  exact reducible amplitude   A_ex  = 4 sum_{splits} q_mu H_S^{mu a} H_{S^c}^{nu}_a q_nu / q^2
  local isotropic term (1/2) H.H   -> A_iso = sum_{splits} H_S . H_{S^c}
  local un-halved term   H.H       -> 2 A_iso
Photon field strengths are on-shell plane-wave tensors F_i = k_i ^ eps_i projected to self-dual
(*F = iF) or anti-self-dual (*F = -iF) type; K = number of self-dual photons.
Claims checked:
  (a) K even: A_ex = A_iso exactly (local; isotropic prescription forced; un-halved off by 2).
  (b) K odd:  A_iso = 0 and every local F^6 term gives 0, but A_ex != 0.
  (c) K odd:  A_ex has a pole: at complex kinematics with q_{123}^2 = 0 the channel numerator is
      nonzero; for K even it vanishes there.  So A_ex is not a polynomial in the momenta.
  (d) identities: SD x SD symmetric product is pure trace; SD x ASD product is symmetric traceless.
"""
import itertools
import numpy as np

OK = True
def check(c, m):
    global OK
    print(("PASS " if c else "FAIL ") + m); OK &= bool(c)

rng = np.random.default_rng(7)
g = np.diag([-1.0, 1, 1, 1])
eps = np.zeros((4,) * 4)
for perm in itertools.permutations(range(4)):
    eps[perm] = np.linalg.det(np.eye(4)[list(perm)])  # eps^{0123} = +1

def low(T): return g @ T @ g
def dual(Fu): return 0.5 * np.einsum('mnrs,rs->mn', eps, low(Fu))       # *F^{mu nu}
def dot(A, B): return np.sum(low(A) * B)                                  # A_{mn} B^{mn}
def sd(Fu, s): return 0.5 * (Fu - 1j * s * dual(Fu))                      # s=+1: *F = iF

def mdot(a, b): return a @ g @ b
def rand_null(cplx=True):
    v = rng.normal(size=3) + (1j * rng.normal(size=3) if cplx else 0)
    return np.concatenate([[np.sqrt(v @ v)], v])

def split_null(P, cplx=True):
    """P = k_a + k_b with k_a, k_b null."""
    n = rand_null(cplx)
    al = mdot(P, P) / (2 * mdot(P, n))
    return al * n, P - al * n

def field(k, s):
    e = rng.normal(size=4) + 1j * rng.normal(size=4)
    r = rng.normal(size=4)
    e = e - mdot(e, k) / mdot(r, k) * r                                 # k.eps = 0
    F = np.outer(k, e) - np.outer(e, k)
    return sd(F, s)

c1, c2 = 0.37, -1.21
def Hcub(F):     # dL4/dF_{mu nu} with upper indices: 4 c1 (F.F) F + 4 c2 (F.*F) *F
    return 4 * c1 * dot(F, F) * F + 4 * c2 * dot(F, dual(F)) * dual(F)

def multilinear(fun, Fs, deg):
    """coefficient of t_1...t_n in fun(sum t_i F_i), fun homogeneous of degree deg = n."""
    n = len(Fs); assert n == deg
    tot = 0
    for r in range(1, n + 1):
        for T in itertools.combinations(range(n), r):
            tot = tot + (-1) ** (n - r) * fun(sum(Fs[i] for i in T))
    return tot

def amplitudes(ks, Fs):
    Aex = 0; Aiso = 0; chan = {}
    for S in itertools.combinations(range(6), 3):
        if 0 not in S: continue                    # unordered splits: 10
        Sc = tuple(i for i in range(6) if i not in S)
        HS = multilinear(Hcub, [Fs[i] for i in S], 3)
        HC = multilinear(Hcub, [Fs[i] for i in Sc], 3)
        q = sum(ks[i] for i in S)
        ql = g @ q
        num = 4 * (ql @ HS) @ g @ (ql @ HC)        # 4 q_mu H_S^{mu a} g_{ab} q_nu H_C^{nu b}
        chan[S] = (num, mdot(q, q), dot(HS, HC))
        Aex += num / mdot(q, q); Aiso += dot(HS, HC)
    return Aex, Aiso, chan

def kin_generic(cplx=False):
    """six null momenta summing to zero (all incoming); real if cplx False."""
    while True:
        k1, k2, k3, k4 = (rand_null(cplx) for _ in range(4))
        signs = [1, 1, -1, -1]
        ks = [s * k for s, k in zip(signs, (k1, k2, k3, k4))]
        P = -sum(ks)
        if cplx or mdot(P, P) < 0:
            a, b = split_null(P, cplx)
            return ks + [a, b]

# (d) identities
A, B = sd(rng.normal(size=(4, 4)) - 0j, 1), sd(rng.normal(size=(4, 4)) - 0j, 1)
A = A - A.T; B = B - B.T; A, B = sd(A, 1), sd(B, 1)
C = sd((lambda X: X - X.T)(rng.normal(size=(4, 4))) + 0j, -1)
def prod(X, Y): return low(X) @ g @ low(Y).T   # X_{mu a} Y_nu^a
symAB = prod(A, B) + prod(B, A)
check(np.allclose(symAB, 0.5 * dot(A, B) * g), "SD x SD: X_{mu a}Y_nu^a + (X<->Y) = (1/2) g_{mu nu} X.Y")
PAC = prod(A, C)
check(np.allclose(PAC, PAC.T) and abs(np.trace(np.linalg.inv(g) @ PAC)) < 1e-12 and abs(dot(A, C)) < 1e-12,
      "SD x ASD: X_{mu a}Y_nu^a symmetric, traceless, and X.Y = 0")

# (a), (b): random real kinematics, all 64 duality assignments
maxdev_even = 0; minratio_odd = np.inf; maxiso_odd = 0; n_even = n_odd = 0
for trial in range(3):
    ks = kin_generic(cplx=False)
    assert np.allclose(sum(ks), 0) and all(abs(mdot(k, k)) < 1e-9 for k in ks)
    for sig in itertools.product([1, -1], repeat=6):
        Fs = [field(k, s) for k, s in zip(ks, sig)]
        Aex, Aiso, _ = amplitudes(ks, Fs)
        K = sig.count(1)
        scale = abs(Aex) + abs(Aiso) + 1e-300
        if K % 2 == 0:
            n_even += 1; maxdev_even = max(maxdev_even, abs(Aex - Aiso) / scale)
        else:
            n_odd += 1; maxiso_odd = max(maxiso_odd, abs(Aiso) / abs(Aex)); minratio_odd = min(minratio_odd, abs(Aex))
check(maxdev_even < 1e-10, f"K even ({n_even} cases): exact exchange = local (1/2)H.H, max rel dev {maxdev_even:.1e}; un-halved H.H would be 2x")
check(maxiso_odd < 1e-10 and minratio_odd > 1e-6, f"K odd ({n_odd} cases): local (1/2)H.H gives 0 (max |A_iso/A_ex| {maxiso_odd:.1e}) but exact exchange != 0 (min |A_ex| {minratio_odd:.2e})")

# (b') no local sextic term built from the invariants gives an odd-K amplitude
d1, d2, d3, d4 = 0.7, -0.4, 1.3, 0.6
def L6(F):   # most general sextic in the two invariants (parity-odd terms included)
    x, y = dot(F, F), dot(F, dual(F))
    return d1 * x**3 + d2 * x * y**2 + d3 * x**2 * y + d4 * y**3
ks = kin_generic(cplx=False)
worst = 0; ref = 0
for sig in itertools.product([1, -1], repeat=6):
    Fs = [field(k, s) for k, s in zip(ks, sig)]
    val = multilinear(L6, Fs, 6)
    if sig.count(1) % 2: worst = max(worst, abs(val))
    else: ref = max(ref, abs(val))
check(worst < 1e-10 * ref, f"generic local sextic L6(F.F, F.*F): odd-K contact amplitudes vanish (max {worst:.1e} vs even-K {ref:.1e})")

# (c) pole: complex kinematics with q_{123}^2 = 0 exactly
def kin_on_pole():
    k1, k2 = rand_null(), rand_null()
    k3, kq = split_null(-(k1 + k2))            # k1+k2+k3+kq = 0, kq null; q = k1+k2+k3 = -kq
    k4 = rand_null()
    k5, k6 = split_null(kq - k4)               # k4+k5+k6 = kq = -q
    return [k1, k2, k3, k4, k5, k6]
ks = kin_on_pole()
q = ks[0] + ks[1] + ks[2]
check(abs(mdot(q, q)) < 1e-10 and np.allclose(sum(ks), 0), f"pole kinematics: sum k = 0, q_123^2 = {abs(mdot(q, q)):.1e}")
res = {}
for sig in [(1, 1, 1, -1, -1, -1), (1, 1, 1, 1, -1, -1), (1, -1, -1, 1, 1, 1), (1, 1, -1, -1, -1, -1), (1, 1, 1, 1, 1, 1),
            (1, 1, -1, 1, -1, -1), (1, -1, -1, -1, -1, -1), (1, -1, 1, 1, 1, 1)]:
    Fs = [field(k, s) for k, s in zip(ks, sig)]
    _, _, chan = amplitudes(ks, Fs)
    num, q2, hh = chan[(0, 1, 2)]
    sizes = [abs(c[0]) for c in chan.values()]
    res[sig] = abs(num) / max(sizes)
    print(f"   duality {sig} (K={sig.count(1)}): |numerator of 123-channel| / max channel numerator = {res[sig]:.2e}")
odd = [v for s, v in res.items() if s.count(1) % 2]
even = [v for s, v in res.items() if s.count(1) % 2 == 0]
check(min(odd) > 1e-3 and max(even) < 1e-10, "on q_123^2 = 0: numerator nonzero for K odd (pole), zero for K even (no pole)")
# (e) duality rule at higher order: for a 5-photon blob of the generic sextic vertex,
#     H_S is self-dual iff S contains an odd number of self-dual photons (else anti-self-dual).
def H5(F):
    x, y = dot(F, F), dot(F, dual(F))
    Lx = 3 * d1 * x**2 + d2 * y**2 + 2 * d3 * x * y
    Ly = 2 * d2 * x * y + d3 * x**2 + 3 * d4 * y**2
    return 2 * Lx * F + 2 * Ly * dual(F)
ks5 = [rand_null(False) for _ in range(5)]
rule_ok = True
for sig in itertools.product([1, -1], repeat=5):
    Hs = multilinear(H5, [field(k, s) for k, s in zip(ks5, sig)], 5)
    expect = 1 if sig.count(1) % 2 else -1
    rule_ok &= np.allclose(dual(Hs), 1j * expect * Hs, atol=1e-9 * np.abs(Hs).max()) and np.abs(Hs).max() > 0
check(rule_ok, "5-photon blob of a generic sextic vertex: H_S self-dual iff odd # self-dual photons (all 32 assignments)")
print("ALL PASS" if OK else "SOME FAIL")
raise SystemExit(0 if OK else 1)
