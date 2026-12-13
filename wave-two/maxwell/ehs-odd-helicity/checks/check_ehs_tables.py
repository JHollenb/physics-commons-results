"""Exact-rational recomputation of the reducible (1PR) columns of
Edwards-Huet-Schubert, arXiv:1807.10697, Tables 1 (spinor) and 2 (scalar).

Two independent routes:
  (A) EHS's own combinatorial formula, Eqs. (tildec), (decomp), with their
      prefactors 1/(2 pi^2) (spinor) and -1/(4 pi^2) (scalar).
  (B) Direct route: weak-field expansion of the one-loop proper-time integrals
      in the invariants F = (B^2-E^2)/2, G = -E.B, then the Lorentz contraction
      dL/dF^{mu nu} dL/dF_{mu nu} = F (L_F^2 - L_G^2) + 2 G L_F L_G,
      then projection onto chi_+^{K/2} chi_-^{L/2}.
Checks: (A) = printed table, (B) with the un-halved contraction = (A),
so the printed entries correspond to the un-halved formula; the isotropic
(Gies-Karbstein v4) value is exactly half.  Also: P^4 shift, GK weak-field
Eq. (1PRwf), and extended corrected columns to F^16.
All numbers are reported as c * pi^2 (rational).  m = 1.
"""
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp

OK = True
def check(cond, msg):
    global OK
    print(("PASS " if cond else "FAIL ") + msg)
    OK &= bool(cond)

# ---------- Bernoulli numbers (B_1 irrelevant for N >= 4) ----------
def bernoulli_list(n):
    B = [Fr(0)] * (n + 1); B[0] = Fr(1)
    for m in range(1, n + 1):
        B[m] = -sum(comb(m + 1, k) * B[k] for k in range(m)) / (m + 1)
    return B
BN = bernoulli_list(40)
f = factorial

def c1(K, L, scalar=False):
    """EHS Eqs. (c1spin), (c1scal); K, L are the integer photon numbers (even)."""
    N = K + L; s = Fr(0)
    for k in range(K + 1):
        for l in range(L + 1):
            t = Fr((-1) ** (N - K - l)) * BN[k + l] * BN[N - k - l] / (f(k) * f(l) * f(K - k) * f(L - l))
            if scalar:
                t *= (1 - Fr(2) ** (1 - k - l)) * (1 - Fr(2) ** (1 - N + k + l))
            s += t
    return Fr((-1) ** (N // 2) * f(N - 3)) * s

def ctilde(K, L, scalar=False):
    """EHS Eq. (tildec) times pi^2 (prefactor 1/2 spinor, -1/4 scalar)."""
    s = Fr(0)
    for N1 in range(4, K + L - 2 + 1, 2):
        for k1 in range(max(N1 - L, 0), min(N1, K + 2) + 1):
            if k1 % 2: continue
            s += c1(k1, N1 - k1, scalar) * c1(K + 2 - k1, L - N1 + k1, scalar) * k1 * (K + 2 - k1)
    return s * (Fr(-1, 4) if scalar else Fr(1, 2))

def cred_A(K, L, scalar=False):  # EHS Eq. (decomp), times pi^2
    return ctilde(K, L, scalar) + ctilde(L, K, scalar)

# ---------- printed tables (entries times pi^2), (K/2, L/2): (irr, red, total) ----------
spin = {(5,0):(Fr(317,40320),Fr(467,4233600),Fr(4219,529200)),
        (4,1):(Fr(-8707,1814400),Fr(-12241,38102400),Fr(-12193,2381400)),
        (3,2):(Fr(-3190547,8164800),Fr(14837,2721600),Fr(-786509,2041200)),
        (4,0):(Fr(2221,403200),Fr(1,10080),Fr(323,57600)),
        (3,1):(Fr(-151379,6350400),Fr(1,22680),Fr(-151099,6350400)),
        (2,2):(Fr(-37763,282240),Fr(703,226800),Fr(-1659967,12700800)),
        (3,0):(Fr(7,960),Fr(1,7200),Fr(107,14400)),
        (2,1):(Fr(-5821,129600),Fr(11,12960),Fr(-5711,129600)),
        (2,0):(Fr(5,192),Fr(0),Fr(5,192)),
        (1,1):(Fr(-391,2592),Fr(0),Fr(-391,2592))}
scal = {(5,0):(Fr(611,80640),Fr(-467,8467200),Fr(7961,1058400)),
        (4,1):(Fr(349609,3628800),Fr(-449,762048),Fr(7296889,76204800)),
        (3,2):(Fr(688637,2332800),Fr(-4507,2721600),Fr(4793417,16329600)),
        (4,0):(Fr(67,12800),Fr(-1,20160),Fr(4181,806400)),
        (3,1):(Fr(273619,6350400),Fr(-1,2835),Fr(271379,6350400)),
        (2,2):(Fr(2055163,25401600),Fr(-143,226800),Fr(2039147,25401600)),
        (3,0):(Fr(13,1920),Fr(-1,14400),Fr(193,28800)),
        (2,1):(Fr(8563,259200),Fr(-1,3240),Fr(8483,259200)),
        (2,0):(Fr(3,128),Fr(0),Fr(3,128)),
        (1,1):(Fr(307,5184),Fr(0),Fr(307,5184))}

print("== Route A: EHS formula reproduces the printed reducible columns")
for name, tab, sc in (("spinor", spin, False), ("scalar", scal, True)):
    bad = [(k, cred_A(2*k[0], 2*k[1], sc), v[1]) for k, v in tab.items() if cred_A(2*k[0], 2*k[1], sc) != v[1]]
    check(not bad, f"{name}: all 10 printed red entries = Eq.(tildec)+(decomp) {bad if bad else ''}")
    badt = [k for k, v in tab.items() if v[0] + v[1] != v[2]]
    check(not badt, f"{name}: printed total = irr + red for all rows {badt if badt else ''}")

# ---------- Route B: direct from proper time ----------
Fs, Gs, cp, cm = sp.symbols('F G chip chim')
def oneloop_FG(Nmax, scalar=False):
    """L1 * pi^2 as polynomial in F, G (e = m = 1), terms up to field order Nmax."""
    nmax = Nmax // 2
    if not scalar:   # x coth x = phi(x^2), y cot y = phi(-y^2); u = a^2, v = -b^2
        phi = [Fr(2) ** (2*n) * BN[2*n] / f(2*n) for n in range(nmax + 1)]
        pref = Fr(-1, 8)
    else:            # x/sinh x = psi(x^2), y/sin y = psi(-y^2)
        phi = [-(Fr(2) ** (2*n) - 2) * BN[2*n] / f(2*n) for n in range(nmax + 1)]
        pref = Fr(1, 16)
    u, v = sp.symbols('u v')
    L = 0
    for n in range(2, nmax + 1):
        term = sum(sp.Rational(phi[i] * phi[n - i]) * u**i * v**(n - i) for i in range(n + 1))
        L += sp.Rational(pref * f(2*n - 3)) * term
    # symmetric in u,v: u+v = a^2-b^2 = 2F, u v = -a^2 b^2 = -G^2
    from sympy.polys.polyfuncs import symmetrize
    sym, rem, defs = symmetrize(sp.expand(L), [u, v], formal=True)
    assert rem == 0
    s1, s2 = defs[0][0], defs[1][0]
    return sp.expand(sym.subs({s1: 2*Fs, s2: -Gs**2}))

def HdotH(L):   # dL/dF^{mn} dL/dF_{mn}, GK Eq.(1PR) times 2 (un-halved)
    LF, LG = sp.diff(L, Fs), sp.diff(L, Gs)
    return sp.expand(Fs*(LF**2 - LG**2) + 2*Gs*LF*LG)

def to_chi(expr, sF):
    """substitute F = sF*(chi+ + chi-), G = i (chi+ - chi-)."""
    return sp.expand(expr.subs({Fs: sF*(cp + cm), Gs: sp.I*(cp - cm)}, simultaneous=True))

NMAX = 16
for name, sc, tab in (("spinor", False, spin), ("scalar", True, scal)):
    L1 = oneloop_FG(NMAX, sc)
    pref1 = Fr(1, 16) if sc else Fr(-1, 8)
    # fix the sign convention F <-> chi by matching the one-loop series, Eq. (L1SpinPower)
    good = None
    for sF in (1, -1):
        P = sp.Poly(to_chi(L1, sF), cp, cm)
        ok = all(P.coeff_monomial(cp**(K//2) * cm**((N-K)//2)) ==
                 sp.Rational(pref1 * 2**N * c1(K, N-K, sc))
                 for N in range(4, NMAX + 1, 2) for K in range(0, N + 1, 2))
        if ok: good = sF
    check(good is not None, f"{name}: one-loop proper-time series = EHS c1 coefficients through F^{NMAX} (chi = {good}(F +- iG)/2 convention)")
    # 1PR, un-halved, e^2 = 4 pi alpha.  L1 carries 1/pi^2 each -> HH has 1/pi^4;
    # two-loop normalisation: spinor -(alpha pi/8pi^2)(2e)^N = -(e^2/32 pi^2) 2^N e^N, scalar +(e^2/64 pi^2) 2^N e^N
    # HH at field order N carries e^{N+2}.  So c*pi^2 = coeff(HH*pi^4) / (-(1/32) 2^N)  [spinor]
    HH = sp.Poly(to_chi(HdotH(L1), good), cp, cm)
    norm2 = Fr(1, 64) if sc else Fr(-1, 32)
    def credB(K, L):
        N = K + L
        return Fr(str(HH.coeff_monomial(cp**(K//2) * cm**(L//2)))) / (norm2 * 2**N)
    bad = [k for k in tab if credB(2*k[0], 2*k[1]) != tab[k][1]]
    check(not bad, f"{name}: un-halved contraction dL.dL reproduces all 10 printed red entries {bad if bad else ''}")
    badA = [(K, N-K) for N in range(6, NMAX + 1, 2) for K in range(0, N + 1, 2) if credB(K, N-K) != cred_A(K, N-K, sc)]
    check(not badA, f"{name}: route A = route B for every (K,L) through F^{NMAX}")
    print(f"\n   corrected {name} table (x pi^2), isotropic prescription: red/2 and irr + red/2")
    print(f"   {'(K/2,L/2)':10s} {'EHS red':>22s} {'corrected red':>22s} {'corrected total':>24s}")
    for k, (irr, red, tot) in tab.items():
        print(f"   {str(k):10s} {str(red):>22s} {str(red/2):>22s} {str(irr + red/2):>24s}")
    print(f"   extended corrected reducible coefficients (x pi^2), K >= L, F^12..F^{NMAX}:")
    for N in range(12, NMAX + 1, 2):
        row = ", ".join(f"({K//2},{(N-K)//2}): {credB(K, N-K)/2}" for K in range(N, N//2 - 1, -2))
        print(f"   F^{N}: {row}")
    print()

    if not sc:
        # P^4 at F = 0 (E.B only), relative to one loop:  Delta d_p / d_p in units alpha/pi
        L1G = sp.Poly(sp.expand(L1.subs(Fs, 0)), Gs)
        dp = Fr(str(L1G.coeff_monomial(Gs**4)))
        HH0 = sp.Poly(sp.expand(HdotH(L1).subs(Fs, 0)), Gs)
        c4 = Fr(str(HH0.coeff_monomial(Gs**4)))     # e^10 / pi^4 ; d_p carries e^8 / pi^2
        # ratio = c4 e^2/(pi^2 dp) = c4 * 4 pi alpha/(pi^2 dp) = (4 c4/dp) alpha/pi
        unhalved = 4 * c4 / dp
        check(dp == Fr(19, 945), f"one-loop P^4 coefficient d_p = 19/945 pi^-2 (got {dp})")
        check(unhalved == Fr(-91, 285), f"un-halved (EHS) P^4 shift = -91/285 alpha/pi (got {unhalved})")
        check(unhalved / 2 == Fr(-91, 570), f"isotropic (GK v4) P^4 shift = -91/570 alpha/pi")
        # irreducible P^4 ratio from the EHS/MSV irreducible column (F^8 rows), chi_pm = -(F +- iG)/2 at F = 0
        g_ = sp.symbols('g_')
        irr8 = {(4, 0): spin[(4, 0)][0], (3, 1): spin[(3, 1)][0], (2, 2): spin[(2, 2)][0], (1, 3): spin[(3, 1)][0], (0, 4): spin[(4, 0)][0]}
        expr = sum(sp.Rational(v) * (-sp.I * g_ / 2) ** a * (sp.I * g_ / 2) ** b for (a, b), v in irr8.items())
        cG4 = Fr(str(sp.expand(expr).coeff(g_, 4)))          # times pi^-2
        # L2 = -(e^2/32 pi^2) 2^8 e^8 cG4 G^4/pi^2 ; ratio to dp e^8/pi^2 = -(4 pi alpha/32 pi^2) 256 cG4/dp = -(32 cG4/dp) alpha/pi
        irrP4 = -32 * cG4 / dp
        # normalisation check of the irreducible column against Ritus (as quoted in GK Eq. L2loopweakfield):
        # G^2 coefficient ratio two-loop/one-loop = (1315/36)/7 = 1315/252 alpha/pi
        irr4 = {(2, 0): spin[(2, 0)][0], (1, 1): spin[(1, 1)][0], (0, 2): spin[(2, 0)][0]}
        e4 = sum(sp.Rational(v) * (-sp.I * g_ / 2) ** a * (sp.I * g_ / 2) ** b for (a, b), v in irr4.items())
        cG2 = Fr(str(sp.expand(e4).coeff(g_, 2)))
        dG2 = Fr(str(L1G.coeff_monomial(Gs**2)))
        # L2 = -(e^2/32pi^2)(2e)^4 cG2 G^2/pi^2 -> ratio -(4 pi alpha/32 pi^2) 16 cG2/dG2 = -2 (cG2/dG2) alpha/pi
        check(-2 * cG2 / dG2 == Fr(1315, 252),
              f"irreducible G^2 ratio from EHS irr column = Ritus 1315/252 alpha/pi (got {-2 * cG2 / dG2})")
        check(irrP4 == Fr(119237, 15960), f"irreducible P^4 two-loop/one-loop from EHS irr column = {irrP4} alpha/pi")
        tot = irrP4 + unhalved / 2
        check(tot == Fr(116689, 15960), f"corrected total P^4 two-loop/one-loop = {tot} alpha/pi = {float(tot)*0.0072973525643/3.141592653589793*100:.4f}%")
        print(f"     (for reference) EHS-implied total = {irrP4 + unhalved} alpha/pi")
        # GK v4 Eq.(1PRwf): L1PR/m^4 = (alpha/pi)(1/4pi^2)(1/180)[F(32/45 F^2 + 14/45 G^2)], tilde F = e^2 F
        half6 = sp.Poly(sp.expand(sp.Rational(1, 2) * HdotH(L1)), Fs, Gs)
        # term F^3: coeff*e^8/pi^4 ; GK: (e^2/(4 pi^2)) (1/(4pi^2)) (1/180)(32/45) e^6  -> coeff = (1/16)(1/180)(32/45)
        check(Fr(str(half6.coeff_monomial(Fs**3))) == Fr(1, 16) * Fr(1, 180) * Fr(32, 45) and
              Fr(str(half6.coeff_monomial(Fs*Gs**2))) == Fr(1, 16) * Fr(1, 180) * Fr(14, 45),
              "halved contraction reproduces Gies-Karbstein v4 Eq.(1PRwf) F^6 coefficients 32/45, 14/45")

print("ALL PASS" if OK else "SOME FAIL")
raise SystemExit(0 if OK else 1)
