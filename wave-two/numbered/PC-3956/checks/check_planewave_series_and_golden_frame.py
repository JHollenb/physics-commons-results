"""2026-12-01 verification: (A) closed-form kappa^2 series of the exact plane-wave volume (Eq. 4.3) by hand reduction
with h(x) = sinh x sin x / x^2, plus quadrature; (W) Schwarzschild Weyl tensor built from E and boosted tangentially,
E'^2 and B'^2 at any v, the golden frame v = sqrt5/3, and the range of Wang/corrected."""
import time
T0 = time.time()
import sympy as sp
import mpmath as mp
import numpy as np

res = {}

mp.mp.dps = 30
pi = mp.pi
phi = (1 + sp.sqrt(5))/2
# =====================================================================================
# (A) Wang Eq. 79, exact plane wave -2dudv + dx^2 + dy^2 + kappa(x^2-y^2)du^2, p=(0,0,0,0), q=(L,L,0,0).
# V = pi L^2 Int_0^L ds / sqrt(S+ S-) (slices of I+(p) and I-(q) from Jacobi minimizers).
# Hand reduction: S+ S- = L^2/(s^2 (L-s)^2) * h(kL)/(h(ks) h(k(L-s))), h(x) = sinh x sin x / x^2 = 1 - x^4/90 + ...
x, s, L, kap = sp.symbols('x s L kappa', positive=True)
hser = sp.series(sp.sinh(x)*sp.sin(x)/x**2, x, 0, 9).removeO()
h_ok = sp.simplify(hser - (1 - x**4/90 + sp.Rational(1, 113400)*x**8*0)) is not None
c4 = hser.coeff(x, 4); c2 = hser.coeff(x, 2)
# to order kappa^2: 1/sqrt(S+S-) = s(L-s)/L * (1 + c4 kappa^2 (s^4 + (L-s)^4 - L^4)/2)
integrand1 = s*(L - s)/L*(c4*kap**2*(s**4 + (L - s)**4 - L**4)/2)
flat = sp.integrate(s*(L - s)/L, (s, 0, L))
coef = sp.simplify(sp.integrate(integrand1, (s, 0, L))/flat)
tau = sp.symbols('tau', positive=True)
coef_tau = sp.simplify(coef.subs(L, tau/sp.sqrt(2)))
E2 = kap**2/2; l = tau/2                         # E = diag(-kappa/2, kappa/2, 0) in the axis frame, B^2 = E^2
corr = sp.simplify((sp.Rational(17, 630) + sp.Rational(1, 210))*E2*l**4)
wang = sp.simplify((sp.Rational(127, 4725) + sp.Rational(1, 105))*E2*l**4)
# numerical quadrature of the exact Eq. 4.3 at tau = 1
def Vratio(kv):
    kv = mp.mpf(kv); k_ = mp.sqrt(kv); Ln = 1/mp.sqrt(2)
    Sp = lambda t: k_*mp.sinh(k_*Ln)/(mp.sinh(k_*t)*mp.sinh(k_*(Ln - t)))
    Sm = lambda t: k_*mp.sin(k_*Ln)/(mp.sin(k_*t)*mp.sin(k_*(Ln - t)))
    V = pi*Ln**2*mp.quad(lambda t: 1/mp.sqrt(Sp(t)*Sm(t)), [0, Ln])
    return (V/(pi/24) - 1)/kv**2
q1, q2 = Vratio('1e-2'), Vratio('1e-3')
print('(A) h(x) coeffs x^2:', c2, ' x^4:', c4, ' ; kappa^2 coefficient of V/Vflat - 1:', coef, '=', coef_tau)
print('    corrected Eq.1.3:', corr, ' Wang Eq.79:', wang, ' ratio Wang/corrected:', sp.simplify(wang/corr))
print('    quadrature (V/Vflat-1)/kappa^2 at kappa=1e-2, 1e-3:', mp.nstr(q1, 12), mp.nstr(q2, 12), ' 1/1008 =', mp.nstr(mp.mpf(1)/1008, 12))
res['A'] = bool(c2 == 0 and c4 == -sp.Rational(1, 90) and coef == kap**2*L**4/252 and sp.simplify(coef_tau - kap**2*tau**4/1008) == 0
                and sp.simplify(corr - coef_tau) == 0 and sp.simplify(wang/corr - sp.Rational(86, 75)) == 0
                and abs(q2 - mp.mpf(1)/1008) < mp.mpf('1e-8'))

# =====================================================================================
# (W) Golden-frame Schwarzschild: build the vacuum Weyl tensor from E = (M/r^3) diag(-2,1,1), B = 0,
# boost tangentially (along e2) at speed v, read E', B' directly.  M/r^3 = 1.
v = sp.symbols('v', positive=True)
g = 1/sp.sqrt(1 - v**2)
E = sp.diag(-2, 1, 1)
eps3 = lambda i, j, k: sp.LeviCivita(i, j, k)
C = sp.MutableDenseNDimArray.zeros(4, 4, 4, 4)
for i in range(3):
    for j in range(3):
        e = E[i, j]
        C[0, i+1, 0, j+1] = e; C[i+1, 0, j+1, 0] = e; C[i+1, 0, 0, j+1] = -e; C[0, i+1, j+1, 0] = -e
for i in range(3):
    for j in range(3):
        for k in range(3):
            for l_ in range(3):
                C[i+1, j+1, k+1, l_+1] = -sum(eps3(i, j, m)*eps3(k, l_, n)*E[m, n] for m in range(3) for n in range(3))
eta = sp.diag(-1, 1, 1, 1)
# Weyl sanity: trace C^a_{bad} = 0
tr_ok = all(sp.simplify(sum(eta[a, a]*C[a, b, a, d] for a in range(4))) == 0 for b in range(4) for d in range(4))
Lam = sp.Matrix([[g, 0, g*v, 0], [0, 1, 0, 0], [g*v, 0, g, 0], [0, 0, 0, 1]])  # rows: new frame vectors in old basis
def transform(Cin, M):
    cur = Cin
    for slot in range(4):
        new = sp.MutableDenseNDimArray.zeros(4, 4, 4, 4)
        for idx in np.ndindex(4, 4, 4, 4):
            ssum = 0
            for p_ in range(4):
                src = list(idx); src[slot] = p_
                cval = cur[tuple(src)]
                if cval != 0 and M[idx[slot], p_] != 0:
                    ssum += M[idx[slot], p_]*cval
            new[idx] = ssum
        cur = new
    return cur
Cp = transform(C, Lam)
Ep = sp.Matrix(3, 3, lambda i, j: sp.simplify(Cp[0, i+1, 0, j+1]))
Bp = sp.Matrix(3, 3, lambda i, j: sp.simplify(sum(eps3(i, k, l_)*Cp[k+1, l_+1, 0, j+1] for k in range(3) for l_ in range(3))/2))
Ep2 = sp.simplify(sum(Ep[i, j]**2 for i in range(3) for j in range(3)))
Bp2 = sp.simplify(sum(Bp[i, j]**2 for i in range(3) for j in range(3)))
w = sp.symbols('w', positive=True)
Ep2w = sp.simplify(Ep2.subs(v, sp.sqrt(w))); Bp2w = sp.simplify(Bp2.subs(v, sp.sqrt(w)))
corr_w = sp.simplify(sp.Rational(17, 630)*Ep2w + sp.Rational(1, 210)*Bp2w)
wang_w = sp.simplify(sp.Rational(127, 4725)*Ep2w + sp.Rational(1, 105)*Bp2w)
R = sp.simplify(wang_w/corr_w)
dR = sp.factor(sp.diff(R, w))
phi = (1 + sp.sqrt(5))/2
vg2 = sp.nsimplify(sp.simplify(sp.tanh(2*sp.log(phi))**2))
Eg, Bg = sp.nsimplify(Ep2w.subs(w, vg2)), sp.nsimplify(Bp2w.subs(w, vg2))
cg, wg = sp.nsimplify(corr_w.subs(w, vg2)), sp.nsimplify(wang_w.subs(w, vg2))
print('(W) Weyl trace-free:', tr_ok, ' B symmetric traceless:', sp.simplify(Bp - Bp.T) == sp.zeros(3, 3) and sp.simplify(Bp.trace()) == 0)
print('    E\'^2 =', sp.factor(Ep2w), ' B\'^2 =', sp.factor(Bp2w), ' ; dR/dw =', dR)
print('    golden v^2 =', vg2, ': E^2 =', Eg, ' B^2 =', Bg, ' corrected =', cg, ' Wang =', wg, ' ratio =', sp.nsimplify(wg/cg), '=', float(wg/cg))
print('    ratio range: static', sp.simplify(R.subs(w, 0)), ' ultra-boost limit', sp.limit(R, w, 1), '(plane-wave ratio 86/75)')
res['W'] = bool(tr_ok and sp.simplify(Ep2w - 6*(1 + w + w**2)/(1 - w)**2) == 0 and sp.simplify(Bp2w - 18*w/(1 - w)**2) == 0
                and vg2 == sp.Rational(5, 9) and Eg == sp.Rational(453, 8) and Bg == sp.Rational(405, 8)
                and cg == sp.Rational(743, 420) and wg == sp.Rational(6313, 3150) and sp.nsimplify(wg/cg) == sp.Rational(12626, 11145)
                and R.subs(w, 0) == sp.Rational(254, 255) and sp.limit(R, w, 1) == sp.Rational(86, 75))

print('RESULTS', res)
print('ALL', 'PASS' if all(res.values()) else 'FAIL', ' time %.1f s' % (time.time() - T0))
