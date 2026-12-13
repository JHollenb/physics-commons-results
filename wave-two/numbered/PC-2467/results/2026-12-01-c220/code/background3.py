"""Exact O(eps) frame-dragging correction g1_tph = sum_l u_l(r) S_l(th), S_l = sin(th) dP_l(cos th)/dth (M = 1).
Inputs (both CHECKED): sqrt(g) J^(1)[u S_l] = (l(l+1)/2) r^2 sin(th) P_l(cos th) (96 u/r^6 - 48 u'/r^5)  [stationary.py
symbolic for l = 1, jet engine for l = 1, 3, 5]; Einstein part -2 int S_l [sqrt(g) G^tph]^(1) =
-(2l(l+1)/(2l+1)) (u'' - (l(l+1) r - 4) u/(r^2 (r - 2)))  [stationary.py, l = 1, 3].
EL equation: Ein_l[u] + b0 - b1' = 0 with b0 = (l(l+1)/2) 96 r^-4 Theta(r) mom, b1 = -(l(l+1)/2) 48 r^-3 Theta mom,
mom = int_{-1}^{1} x^p P_l(x) dx for theta = Theta(r) cos(th)^p.  Solution: decaying Laurent polynomial, no 1/r term."""
import json, sys
import sympy as sp
r, xx = sp.symbols('r xx')
u = sp.Function('u')(r)
THETA = {'J2': (2*288/r**7, 1), 'J4': (4*288**3/r**21, 3)}
out = {}
for name, (Th, p) in THETA.items():
    out[name] = {}
    for l in (1, 3):
        L = l*(l + 1)
        mom = sp.integrate(xx**p*sp.legendre(l, xx), (xx, -1, 1))
        b0 = sp.Rational(L, 2)*96*Th*mom/r**4
        b1 = -sp.Rational(L, 2)*48*Th*mom/r**3
        Q = sp.simplify(b0 - sp.diff(b1, r))
        Ein = -sp.Rational(2*L, 2*l + 1)*(sp.diff(u, r, 2) - (L*r - 4)*u/(r**2*(r - 2)))
        if Q == 0:
            out[name][l] = '0'; print(name, l, 'no source'); continue
        ode = Ein + Q
        N = 34
        cs = sp.symbols(f'c0:{N}')
        ans = sum(cs[k]*r**(-k) for k in range(2, N))
        eq = sp.expand(sp.numer(sp.together(ode.subs(u, ans).doit())))
        sols = sp.solve(sp.Poly(eq, r).coeffs(), cs[2:], dict=True)
        assert sols, 'no Laurent solution'
        us = sp.expand(ans.subs(sols[0]).subs({c: 0 for c in cs}))
        assert sp.simplify(ode.subs(u, us).doit()) == 0
        assert us.subs(r, 2) == 0 or l == 1
        print(name, 'l =', l, 'mom', mom, 'Q =', sp.factor(Q), '\n   u =', us, ' u(2) =', us.subs(r, 2), flush=True)
        out[name][l] = str(us)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
