"""First-order shift of the polar (mirror-even) Schwarzschild (2,m,0) pole under a prescribed-theta Chern-Simons term
and the O(eps) frame-dragging correction it sources, from the second variation of the action (M = 1).

  S = (1/16 pi) int sqrt(-g) (R + theta J),  J = C.*C  (sign convention of jet.py / stationary.py: J_Kerr = +288 a cos/r^7)
  B(h~, h) = B_EH + B_CS,   B_EH = -int h~_{mu nu} delta_h[sqrt(g) G^{mu nu}]  (field form; action form as a check),
                            B_CS = d_{s1} d_{s2} int theta sqrt(g) J[g0 + s1 h~ + s2 h]
  delta omega = -(B1_EH + B_CS) / d_omega B0_EH,   h~ = (t, phi)-reflected mode (left null vector of the symmetric form).
Radial integrals use the keyhole + steepest-ray regularization of modes.py; angular integrals Gauss-Legendre in cos(th).
Cases (coupling-free coefficients; multiply by the coupling and spin power):
  rigid : g1_tph = r^2 sin^2 (pure gauge, exact answer -m)
  kerr1 : g1_tph = -2 sin^2/r (GR O(a) Kerr; answer = d(M omega)/d chi at chi = 0)
  J2    : lambda_2 J^2 at O(lambda_2 a): theta = 2 J_K = 576 cos/r^7, g1 from background3.py
  J4    : lambda J^4 at O(lambda a^3):  theta = 4 J_K^3 = 4 288^3 cos^3/r^21, g1 from background3.py
  J4k1, J4k3: the P_1 and P_3 parts of J4 (cos^3 = (3 P_1 + 2 P_3)/5) with their own g1 (Wigner-Eckart check)
Usage: python3 c220.py --out result.json [--nth 24 --nloop 24 --nray 24 --m 2 1 --cases rigid kerr1 J2 J4 --gauge]"""
import argparse, json, time, hashlib, os, sys
import numpy as np
import sympy as sp
import modes, fields
from fields import r as R_, th as TH_
from jet import Geometry

E = frozenset()


def S_l(l):
    return sp.simplify(sp.sin(TH_)*sp.diff(sp.legendre(l, sp.cos(TH_)), TH_))


def load_backgrounds(path):
    bg = json.load(open(path))
    out = {}
    for name, d in bg.items():
        expr = 0
        for l, us in d.items():
            if us != '0':
                expr += sp.sympify(us, locals={'r': R_})*S_l(int(l))
        out[name] = expr
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--bg', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bg.json'))
    ap.add_argument('--nth', type=int, default=24)
    ap.add_argument('--nloop', type=int, default=24)
    ap.add_argument('--nray', type=int, default=24)
    ap.add_argument('--loop-panels', type=int, default=6)
    ap.add_argument('--rho-c', type=float, default=0.5)
    ap.add_argument('--m', type=int, nargs='+', default=[2, 1])
    ap.add_argument('--cases', nargs='+', default=['rigid', 'kerr1', 'J2', 'J4'])
    ap.add_argument('--gauge', action='store_true')
    ap.add_argument('--action-check', action='store_true')
    ap.add_argument('--chunk', type=int, default=1500)
    a = ap.parse_args()
    t0 = time.time()
    w = modes.leaver_rw()
    con = modes.Contour(w, kind='zerilli', rho_c=a.rho_c, n_loop=a.nloop, n_ray=a.nray, loop_panels=a.loop_panels)
    rr, Z, dZ, wr = con.nodes()
    x, wx = np.polynomial.legendre.leggauss(a.nth)
    thv = np.arccos(x); wth = wx/np.sin(thv)
    Rg = np.repeat(rr, a.nth); Tg = np.tile(thv, len(rr)); Zg = np.repeat(Z, a.nth); dZg = np.repeat(dZ, a.nth)
    Wg = np.repeat(wr, a.nth)*np.tile(wth, len(rr))
    Npt = len(Rg)
    bgs = load_backgrounds(a.bg)
    bgj = json.load(open(a.bg))['J4']
    g1expr = {'rigid': R_**2*sp.sin(TH_)**2, 'kerr1': -2*sp.sin(TH_)**2/R_, 'J2': bgs['J2'], 'J4': bgs['J4'],
              'J4k1': sp.sympify(bgj['1'], locals={'r': R_})*S_l(1), 'J4k3': sp.sympify(bgj['3'], locals={'r': R_})*S_l(3)}
    theta_expr = {'J2': 576*sp.cos(TH_)/R_**7, 'J4': 4*288**3*sp.cos(TH_)**3/R_**21,
                  'J4k1': 4*288**3*sp.Rational(3, 5)*sp.cos(TH_)/R_**21,
                  'J4k3': 4*288**3*sp.Rational(2, 5)*sp.legendre(3, sp.cos(TH_))/R_**21}
    jet_g0 = fields.jets(fields.schwarzschild())
    jet_g1 = {c: fields.jets(fields.tphi(g1expr[c])) for c in a.cases}
    theta_f = {c: sp.lambdify((R_, TH_), theta_expr[c], 'numpy') for c in a.cases if c in theta_expr}
    out = {'omega0': [w.real, w.imag], 'monodromy_rel_err': abs(con.monodromy[0]/con.monodromy_expected - 1),
           'mu': [con.mu.real, con.mu.imag], 'nodes': {'nth': a.nth, 'nloop': a.nloop, 'nray': a.nray,
           'loop_panels': a.loop_panels, 'rho_c': a.rho_c, 'Npt': Npt}, 'results': {}}
    for m in a.m:
        Fh, _ = fields.rw_polar(m); Fht, _ = fields.rw_polar(m, reflect=True)
        jet_h, jet_ht = fields.jets(Fh), fields.jets(Fht)
        jet_gauge = fields.jets(fields.gauge_polar(m, -fields.w, fields.m)) if a.gauge else None
        acc = {}

        def add(key, val):
            acc[key] = acc.get(key, 0) + val
        for s0 in range(0, Npt, a.chunk):
            sl = slice(s0, min(Npt, s0 + a.chunk))
            rv, tv, z0, z1, W = Rg[sl], Tg[sl], Zg[sl], dZg[sl], Wg[sl]
            g0 = jet_g0(rv, tv, z0, z1, w, m, 0, 0)
            SG = rv**2*np.sin(tv)
            h = jet_h(rv, tv, z0, z1, w, m, -w, m)
            ht = jet_ht(rv, tv, z0, z1, w, m, w, -m)
            hv = ht[0]
            # GR residual and its scale
            geo = Geometry({'': g0, 'b': h}, ['b'], need=('G',), sqrtg0=SG)
            Gb = geo.sqrtgGup[frozenset('b')]
            add('gr_residual_abs', np.sum(np.abs(Gb).sum(axis=(1, 2))*np.abs(W)))
            hoff = tuple(x.copy() for x in h)
            for x_ in hoff:
                x_[..., 0, 0] *= 1.1
            Goff = Geometry({'': g0, 'b': hoff}, ['b'], need=('G',), sqrtg0=SG).sqrtgGup[frozenset('b')]
            add('gr_scale_abs', np.sum(np.abs(Goff).sum(axis=(1, 2))*np.abs(W)))
            # denominator: d/d omega at fixed radial functions (exact central difference, G quadratic in omega)
            dlt = 1e-3
            Gp = Geometry({'': g0, 'b': jet_h(rv, tv, z0, z1, w, m, -(w + dlt), m)}, ['b'], need=('G',), sqrtg0=SG).sqrtgGup[frozenset('b')]
            Gm = Geometry({'': g0, 'b': jet_h(rv, tv, z0, z1, w, m, -(w - dlt), m)}, ['b'], need=('G',), sqrtg0=SG).sqrtgGup[frozenset('b')]
            add('D', -np.sum(W*np.einsum('nmv,nmv->n', hv, (Gp - Gm)/(2*dlt))))
            if a.action_check:
                geoA = Geometry({'': g0, 'a': ht, 'b': h}, ['a', 'b'], need=('R',), sqrtg0=SG)
                add('B0_action', np.sum(W*geoA.sqrtgR[frozenset('ab')]))
                add('B0_action_abs', np.sum(np.abs(W*geoA.sqrtgR[frozenset('ab')])))
                Ap = Geometry({'': g0, 'a': jet_ht(rv, tv, z0, z1, w, m, w + dlt, -m), 'b': jet_h(rv, tv, z0, z1, w, m, -(w + dlt), m)},
                              ['a', 'b'], need=('R',), sqrtg0=SG).sqrtgR[frozenset('ab')]
                Am = Geometry({'': g0, 'a': jet_ht(rv, tv, z0, z1, w, m, w - dlt, -m), 'b': jet_h(rv, tv, z0, z1, w, m, -(w - dlt), m)},
                              ['a', 'b'], need=('R',), sqrtg0=SG).sqrtgR[frozenset('ab')]
                add('D_action', np.sum(W*(Ap - Am)/(2*dlt)))
            targets = [('h', h)]
            if a.gauge:
                targets.append(('gauge', jet_gauge(rv, tv, z0, z1, w, m, -w, m)))
            for c in a.cases:
                g1 = jet_g1[c](rv, tv, z0, z1, w, m, 0, 0)
                for tname, hh in targets:
                    geo = Geometry({'': g0, 'e': g1, 'b': hh}, ['e', 'b'], need=('G',), sqrtg0=SG)
                    add(f'{c}:{tname}:EH', -np.sum(W*np.einsum('nmv,nmv->n', hv, geo.sqrtgGup[frozenset('eb')])))
                    if a.action_check and tname == 'h':
                        geoA = Geometry({'': g0, 'e': g1, 'a': ht, 'b': hh}, ['e', 'a', 'b'], need=('R',), sqrtg0=SG)
                        add(f'{c}:{tname}:EH_action', np.sum(W*geoA.sqrtgR[frozenset('eab')]))
                    if c in theta_f:
                        geo = Geometry({'': g0, 'a': ht, 'b': hh}, ['a', 'b'], need=('J',), sqrtg0=SG)
                        th_ = theta_f[c](rv, tv)
                        add(f'{c}:{tname}:CS', np.sum(W*th_*geo.sqrtgJ[frozenset('ab')]))
        D = acc['D']
        res = {'D': [D.real, D.imag], 'gr_residual_rel': float(acc['gr_residual_abs']/acc['gr_scale_abs'])}
        if a.action_check:
            res['D_action'] = [acc['D_action'].real, acc['D_action'].imag]
            res['B0_action_rel'] = float(abs(acc['B0_action'])/acc['B0_action_abs'])
        for c in a.cases:
            eh = acc[f'{c}:h:EH']; cs = acc.get(f'{c}:h:CS', 0)
            dw = -(eh + cs)/D
            rc = {'domega': [dw.real, dw.imag], 'EH_part': [(-eh/D).real, (-eh/D).imag],
                  'CS_part': [(-cs/D).real, (-cs/D).imag] if c in theta_f else None}
            if a.action_check:
                ea = acc[f'{c}:h:EH_action']; rc['EH_action_vs_field_rel'] = float(abs(ea - eh)/abs(eh))
            if a.gauge:
                gt = acc[f'{c}:gauge:EH'] + acc.get(f'{c}:gauge:CS', 0)
                rc['gauge_total_over_h_total'] = float(abs(gt)/abs(eh + cs))
                rc['gauge_EH_over_h'] = float(abs(acc[f'{c}:gauge:EH'])/abs(eh + cs))
            res[c] = rc
        out['results'][f'm={m}'] = res
        print(json.dumps({f'm={m}': res}, indent=1), flush=True)
    src = open(__file__, 'rb').read()
    out['custody'] = {'argv': sys.argv, 'sha256': {fn: hashlib.sha256(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), fn), 'rb').read()).hexdigest()
                                                   for fn in ('c220.py', 'modes.py', 'fields.py', 'jet.py', 'bg.json')},
                      'numpy': np.__version__, 'sympy': sp.__version__, 'wall_s': time.time() - t0}
    json.dump(out, open(a.out, 'w'), indent=1)


if __name__ == '__main__':
    main()
