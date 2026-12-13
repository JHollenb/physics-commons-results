#!/usr/bin/env python3
"""Arb (python-flint) certificate for the isotropy lemma of the chordal one-link constant (2026-12-01).

Claim certified: for every kappa in [0, KMAX] and every x in the closed unit ball B of R^4,
    |Y(x)|^2 <= T1(kappa),
where Y = e^{-kappa x1} grad Phi, Phi solves Lap Phi = -e^{kappa x1} in B, d_r Phi = -(A/kappa) e^{kappa x1} on S^3,
A = I2/I1, and T1 = 2(Vperp - Vpar)/(kappa A) = S2/S1 - S3/S2 with S_m(y) = sum_j y^j/(j!(j+m)!), y = kappa^2/4.
Then E_B|Y|^2 <= T1, i.e. q >= 0, and the isotropy lemma F(theta,v) <= A/kappa follows (proof in the write-up).

Explicit solution (zonal, t = x1/r, U_n Chebyshev of the second kind = Gegenbauer C^1_n):
    d_r Phi       = sum_{n>=0} U_n(t) R'_n(r),   (1/r) d_t Phi = sum_{n>=1} U'_n(t) R_n(r)/r,
    R'_0(r)  = -r Tt_0(z)/4,  z = y r^2,
    R'_n(r)  = (n+1)(kappa/2)^n [D_n r^{n-1} - r^{n+1} Tt_n(z)/4],
    R_n(r)/r = (n+1)(kappa/2)^n [D_n r^{n-1}/n - r^{n+1} T_n(z)/4],
    D_n = Tt_n(y)/4 - a S_{n+1}(y),  a = A/kappa = S2/(2 S1),
    T_n(z) = sum_i z^i/((i+1)!(i+n+2)!),  Tt_n(z) = sum_i (n+2+2i) z^i/((i+1)!(i+n+2)!),
    |Y|^2 = e^{-2 kappa r t} [ (d_r Phi)^2 + (1-t^2) ((1/r) d_t Phi)^2 ].
Rigour: ball arithmetic (Arb) over boxes kappa-cell x r-cell x t-cell covering [0,KMAX] x [0,1] x [-1,1];
power-series remainders bounded by c_J zup^J/(1 - zup/2) (term ratio <= z/2 for all three families);
ball radii inflated by 1e-15 so float cell seams are covered;
Gegenbauer tail n > N bounded with |U_n| <= n+1, |U'_n| <= n(n+1)(n+2)/3 on [-1,1].
"""
import argparse, hashlib, json, math, os, socket, sys, time
from flint import arb, fmpq, ctx

SRC_SHA = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()
ctx.prec = 80
EPS = 1e-15


def fac(n):
    return math.factorial(n)


def coeffs_S(m, J):
    return [arb(fmpq(1, fac(i) * fac(i + m))) for i in range(J + 1)]


def coeffs_T(n, J):
    return [arb(fmpq(1, fac(i + 1) * fac(i + n + 2))) for i in range(J + 1)]


def coeffs_Tt(n, J):
    return [arb(fmpq(n + 2 + 2 * i, fac(i + 1) * fac(i + n + 2))) for i in range(J + 1)]


def ser(c, z, zup):
    """sum_i c_i z^i for z a nonnegative ball with upper bound zup <= 1; c has J+1 entries, last used for the remainder."""
    J = len(c) - 1
    s = c[J - 1]
    for i in range(J - 2, -1, -1):
        s = s * z + c[i]
    # consecutive-term ratio <= z/2 for the S, T and Tt families, so the remainder is <= c_J zup^J / (1 - zup/2)
    rem = c[J] * zup ** J / (1 - zup / 2)
    return s + arb(0, rem.upper())


def cell_bound(k0, k1, nr, nt, N, J, CS, CT, CTt, maxdep=6):
    kap = arb((k0 + k1) / 2, (k1 - k0) / 2 + EPS)     # EPS covers float rounding at cell seams
    kup = arb(k1) + EPS
    y = kap * kap / 4
    yup = kup * kup / 4
    S = {m: ser(CS[m], y, yup) for m in range(1, N + 3)}
    a = S[2] / (2 * S[1])
    T1 = S[2] / S[1] - S[3] / S[2]
    D = {n: ser(CTt[n], y, yup) / 4 - a * S[n + 1] for n in range(1, N + 1)}
    pref = {n: (n + 1) * (kap / 2) ** n for n in range(1, N + 1)}
    # Gegenbauer tail n > N: |R'_n|, |R_n/r| <= (K/2)^n e^Y (3+4Y)/(4 n!)  (Y = yup; a <= 1/4)
    eY = float(yup.upper())
    tail_r = tail_t = 0.0
    for n in range(N + 1, N + 80):
        b = ((k1 + 1e-12) / 2) ** n * math.exp(eY) * (3 + 4 * eY) / (4 * math.factorial(n))
        tail_r += (n + 1) * b
        tail_t += n * (n + 1) * (n + 2) / 3 * b
    tail_r *= 1.01; tail_t *= 1.01          # covers float rounding and the (geometric, ratio < 1/2) remainder beyond N+80
    T1lo = float(T1.lower()) * (1 - 1e-15)

    rcache, tcache = {}, {}

    def radial(r0, r1):
        if (r0, r1) not in rcache:
            r = arb((r0 + r1) / 2, (r1 - r0) / 2 + EPS)
            z = y * r * r
            zup = yup * (arb(r1) + EPS) ** 2
            rp = [r ** p for p in range(N + 2)]
            Rp = [-r * ser(CTt[0], z, zup) / 4]
            Rr = [None]
            for n in range(1, N + 1):
                Rp.append(pref[n] * (D[n] * rp[n - 1] - rp[n + 1] * ser(CTt[n], z, zup) / 4))
                Rr.append(pref[n] * (D[n] * rp[n - 1] / n - rp[n + 1] * ser(CT[n], z, zup) / 4))
            rcache[(r0, r1)] = (r, Rp, Rr)
        return rcache[(r0, r1)]

    def angular(t0, t1):
        if (t0, t1) not in tcache:
            t = arb((t0 + t1) / 2, (t1 - t0) / 2 + EPS)
            U = [arb(1), 2 * t]
            dU = [arb(0), arb(2)]
            for n in range(1, N):
                U.append(2 * t * U[n] - U[n - 1])
                dU.append(2 * U[n] + 2 * t * dU[n] - dU[n - 1])
            tcache[(t0, t1)] = (t, U, dU)
        return tcache[(t0, t1)]

    def box(r0, r1, t0, t1):
        r, Rp, Rr = radial(r0, r1)
        t, U, dU = angular(t0, t1)
        dr = arb(0)
        dt = arb(0)
        for n in range(0, N + 1):
            dr += U[n] * Rp[n]
        for n in range(1, N + 1):
            dt += dU[n] * Rr[n]
        dr += arb(0, tail_r)
        dt += arb(0, tail_t)
        omt = 1 - t * t
        omt_up = min(1.0, float(omt.upper()))
        ex = (-2 * kap * r * t).exp().upper()
        dru = dr.abs_upper(); dtu = dt.abs_upper()
        val = (ex * (dru * dru + arb(omt_up) * dtu * dtu)).upper()
        return float(val) * (1 + 1e-15)

    # adaptive bisection: a box passes when its enclosure is <= T1lo; failing boxes are split (depth cap)
    worst = 0.0
    worst_box = None
    nboxes = 0
    ok = True
    stack = [(i / nr, (i + 1) / nr, -1 + 2 * j / nt, -1 + 2 * (j + 1) / nt, 0) for i in range(nr) for j in range(nt)]
    while stack:
        r0, r1, t0, t1, dep = stack.pop()
        v = box(r0, r1, t0, t1)
        nboxes += 1
        if v <= T1lo:
            if v > worst:
                worst, worst_box = v, [r0, r1, t0, t1]
            continue
        if dep >= maxdep:
            ok = False
            worst, worst_box = max(worst, v), [r0, r1, t0, t1]
            continue
        rm, tm = (r0 + r1) / 2, (t0 + t1) / 2
        stack += [(r0, rm, t0, tm, dep + 1), (rm, r1, t0, tm, dep + 1), (r0, rm, tm, t1, dep + 1), (rm, r1, tm, t1, dep + 1)]
    return {'cell': [k0, k1], 'sup_Y2_upper': worst, 'worst_box': worst_box, 'T1_lower': T1lo,
            'T1_upper': float(T1.upper()), 'pass': ok and worst <= T1lo, 'margin': T1lo - worst, 'boxes': nboxes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--kmax', type=float, default=1.4)
    ap.add_argument('--dk', type=float, default=0.05)
    ap.add_argument('--nr', type=int, default=10)
    ap.add_argument('--nt', type=int, default=20)
    ap.add_argument('--N', type=int, default=14)
    ap.add_argument('--J', type=int, default=10)
    ap.add_argument('--k0', type=float, default=0.0)
    ap.add_argument('--out', type=str, default='iso_cert.json')
    args = ap.parse_args()
    t_start = time.time()
    assert args.kmax ** 2 / 4 <= 1.5, 'series remainder bound needs z < 2'
    N, J = args.N, args.J
    CS = {m: coeffs_S(m, J) for m in range(1, N + 3)}
    CT = {n: coeffs_T(n, J) for n in range(0, N + 1)}
    CTt = {n: coeffs_Tt(n, J) for n in range(0, N + 1)}
    cells = []
    todo = []
    ncell = max(1, math.ceil((args.kmax - args.k0) / args.dk - 1e-9))
    edges = [args.k0 + (args.kmax - args.k0) * i / ncell for i in range(ncell)] + [args.kmax]
    for e0, e1 in zip(edges, edges[1:]):
        todo.append((e0, e1, 0))
    todo.reverse()
    while todo:                      # kappa-cells that fail are bisected (depth cap 4); seams are shared floats
        a0, a1, dep = todo.pop()
        c = cell_bound(a0, a1, args.nr, args.nt, N, J, CS, CT, CTt)
        if c['pass'] or dep >= 4:
            cells.append(c)
        else:
            am = (a0 + a1) / 2
            todo += [(am, a1, dep + 1), (a0, am, dep + 1)]
    cells.sort(key=lambda c: c['cell'][0])
    for c0, c1 in zip(cells, cells[1:]):
        assert c0['cell'][1] == c1['cell'][0]
    assert cells[0]['cell'][0] == args.k0 and cells[-1]['cell'][1] == args.kmax
    ok = all(c['pass'] for c in cells)
    out = {'claim': 'sup_{x in B} |Y(x)|^2 <= T1(kappa) for all kappa in [k0, kmax]; hence q >= 0 and F(theta,v) <= A/kappa',
           'k0': args.k0, 'kmax': args.kmax, 'dk': args.dk, 'nr': args.nr, 'nt': args.nt, 'N': N, 'J': J, 'prec_bits': ctx.prec,
           'all_pass': ok, 'min_margin': min(c['margin'] for c in cells), 'cells': cells,
           'source_sha256': SRC_SHA, 'seconds': time.time() - t_start, 'host': socket.gethostname(),
           'python': sys.version.split()[0], 'flint': __import__('flint').__version__, 'mrun_job_id': os.environ.get('MRUN_JOB_ID')}
    json.dump(out, open(args.out, 'w'), indent=1)
    print('RESULT', json.dumps({k: out[k] for k in ('k0', 'kmax', 'all_pass', 'min_margin', 'seconds')}))
    for c in cells:
        print(f"{c['cell'][0]:.3f}-{c['cell'][1]:.3f} supY2<={c['sup_Y2_upper']:.5f} T1>={c['T1_lower']:.5f} {'PASS' if c['pass'] else 'FAIL'}")


if __name__ == '__main__':
    main()
