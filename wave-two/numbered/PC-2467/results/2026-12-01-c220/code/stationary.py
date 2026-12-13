"""Stationary pieces of the prescribed-theta Chern-Simons problem on Schwarzschild (M = 1), from the action.

J := (1/(2 sqrt(-g))) [rho sig al be] R_{mu nu rho sig} R^{mu nu}_{al be} with [t r th ph] = +1 (one fixed orientation).
1. J of slow Kerr at O(a) in this convention (sign s_J of 288 a cos(th)/r^7).
2. First variation of int sqrt(g) theta J along k_tph = u(r) S_l(th), S_l = sin(th) d/dth P_l(cos th),
   as a radial functional a0 u + a1 u' + a2 u'' for theta = r^-n cos(th)^p.
3. Einstein part: -2 int dth S_l [sqrt(g) G^{tph}]^(1)[u S_l].
Run: python3 stationary.py  (laptop, a few seconds)."""
import itertools, json, sys
import sympy as sp

t, r, th, ph = sp.symbols('t r theta phi')
X = (t, r, th, ph)
eps = sp.Symbol('eps')
f = 1 - 2/r
g0 = sp.diag(-f, 1/f, r**2, r**2*sp.sin(th)**2)


def perm_sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        for j in range(i+1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


LC = {p: perm_sign(p) for p in itertools.permutations(range(4))}


def trunc(e, n=1):
    e = sp.expand(e)
    return sum(e.coeff(eps, k)*eps**k for k in range(n+1))


def curvature(g, order=1):
    ginv = g0.inv()
    d = g - g0
    # inverse to first order in eps
    gi = ginv - ginv*d*ginv
    gi = gi.applyfunc(lambda e: trunc(sp.simplify(e) if False else e, order))
    Gam = [[[trunc(sum(gi[a, dd]*(sp.diff(g[dd, b], X[c]) + sp.diff(g[dd, c], X[b]) - sp.diff(g[b, c], X[dd]))
                       for dd in range(4))/2, order) for c in range(4)] for b in range(4)] for a in range(4)]
    R = {}  # R^a_{bcd}
    for a, b, c, d_ in itertools.product(range(4), repeat=4):
        if c >= d_:
            continue
        e = sp.diff(Gam[a][d_][b], X[c]) - sp.diff(Gam[a][c][b], X[d_])
        e += sum(Gam[a][c][k]*Gam[k][d_][b] - Gam[a][d_][k]*Gam[k][c][b] for k in range(4))
        e = trunc(e, order)
        R[(a, b, c, d_)] = e
        R[(a, b, d_, c)] = -e
    for a, b, c in itertools.product(range(4), repeat=3):
        R[(a, b, c, c)] = 0
    Rl = {}
    for a, b, c, d_ in itertools.product(range(4), repeat=4):
        Rl[(a, b, c, d_)] = trunc(sum(g[a, k]*R[(k, b, c, d_)] for k in range(4)), order)
    return gi, Gam, R, Rl


def sqrtgJ(g, gi, Rl, order=1):
    # R^{mu nu}_{al be}
    Rud = {}
    for m, n, a, b in itertools.product(range(4), repeat=4):
        if a >= b:
            continue
        e = sum(gi[m, k]*gi[n, l]*Rl[(k, l, a, b)] for k in range(4) for l in range(4))
        e = trunc(e, order)
        Rud[(m, n, a, b)] = e; Rud[(m, n, b, a)] = -e
    tot = 0
    for (rho, sig, al, be), s in LC.items():
        tot += s*sum(Rl[(m, n, rho, sig)]*Rud[(m, n, al, be)] for m in range(4) for n in range(4))
    return trunc(tot/2, order)


def main():
    out = {}
    # 1. slow Kerr J at O(a)
    a = sp.Symbol('a')
    gK = g0.copy(); gK[0, 3] = gK[3, 0] = -2*eps*sp.sin(th)**2/r
    gi, Gam, R, Rl = curvature(gK)
    sJ = sqrtgJ(gK, gi, Rl)
    J1 = sp.simplify(sJ.coeff(eps, 1)/(r**2*sp.sin(th)))  # sqrt(-g0) = r^2 sin th
    ratio = sp.simplify(J1/(sp.cos(th)/r**7))
    out['J_K_order_a_over_cos_r^-7'] = str(ratio)
    print('J_K (per a) =', ratio, '* cos(th)/r^7', flush=True)

    # 2./3. generic stationary axial k_tph = u(r) S_l(th)
    u = sp.Function('u')(r)
    x = sp.Symbol('x')
    res = {}
    for l in (1, 3):
        Pl = sp.legendre(l, sp.cos(th))
        S = sp.simplify(sp.sin(th)*sp.diff(Pl, th))
        g = g0.copy(); g[0, 3] = g[3, 0] = eps*u*S
        gi, Gam, R, Rl = curvature(g)
        sJ1 = sp.expand(sqrtgJ(g, gi, Rl).coeff(eps, 1))
        # Einstein tensor first order, contravariant density, tph component
        Ric = {(b, d_): trunc(sum(R[(k, b, k, d_)] for k in range(4))) for b in range(4) for d_ in range(4)}
        Rs = trunc(sum(gi[b, d_]*Ric[(b, d_)] for b in range(4) for d_ in range(4)))
        G_tph = trunc(Ric[(0, 3)] - g[0, 3]*Rs/2)
        Gup = trunc(gi[0, 0]*gi[3, 3]*G_tph + gi[0, 3]*gi[3, 0]*G_tph)  # background G = 0, so only g0 raising matters
        Gup1 = sp.expand(Gup.coeff(eps, 1)*r**2*sp.sin(th))
        Ein = sp.simplify(sp.integrate(sp.expand(-2*S*Gup1), (th, 0, sp.pi)))
        res[l] = {'S': S, 'sJ1': sJ1, 'Ein': Ein}
        print('l =', l, ' Einstein radial operator:', sp.factor(Ein), flush=True)
    return out, res


if __name__ == '__main__':
    out, res = main()
    import pickle
    with open(sys.argv[1] if len(sys.argv) > 1 else 'stationary.pkl', 'wb') as fh:
        pickle.dump({'out': out, 'res': {l: {k: sp.srepr(v) for k, v in d.items()} for l, d in res.items()}}, fh)
