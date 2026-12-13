"""Main result (paper Eq. 1.2): relative volume correction for generic vacuum Weyl curvature.

For random symmetric traceless E, B we compute the four pieces of the order-lam^4 relative volume
correction with acd.acd_volume (l = 1): boundary (cone shift), edge (corner) shift, Jacobian (sqrt(-g)),
and their total. We fit each piece to  alpha E^2 + beta B^2 + gamma E.B  on three samples (one pure E,
one pure B, one generic) and test the fit on three further generic samples (exact residual must be 0).
The O(lam^2) term (V2) must vanish in vacuum.
Expected total: alpha = 17/630, beta = 1/210, gamma = 0.
The nabla-nabla-Riemann term is not included here (it is zero for these constant-curvature inputs by
construction); its contribution is measured separately in check_schwarzschild.py.
"""
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

from acd import EB_invariants, acd_volume, check_riemann, random_traceless, weyl_from_EB

t0 = time.time()
rng = random.Random(1)
Z = [[0] * 3 for _ in range(3)]
rows = []
for k in range(6):
    E = random_traceless(rng)
    B = random_traceless(rng)
    if k == 0:
        B = Z
    if k == 1:
        E = Z
    C = weyl_from_EB(E, B)
    check_riemann(C)
    E2, B2, EB = EB_invariants(C)
    o = acd_volume(C)
    assert o['V2'] == 0
    rows.append((E2, B2, EB, o))
    print(f'sample {k}: E^2={E2} B^2={B2} E.B={EB}  pieces={ {kk: o[kk] for kk in ("boundary", "corner", "jacobian", "total4")} }',
          flush=True)
al, be, ga = sp.symbols('alpha beta gamma')
ok = True
fits = {}
for key in ['boundary', 'corner', 'jacobian', 'total4']:
    eqs = [al * E2 + be * B2 + ga * EB - o[key] for E2, B2, EB, o in rows[:3]]
    sol = sp.solve(eqs, [al, be, ga])
    resid = [sp.simplify(sol[al] * E2 + sol[be] * B2 + sol[ga] * EB - o[key]) for E2, B2, EB, o in rows[3:]]
    fits[key] = sol
    print(f'{key:9s}: alpha(E^2) = {sol[al]},  beta(B^2) = {sol[be]},  gamma(E.B) = {sol[ga]},  '
          f'residuals on 3 held-out samples = {resid}')
    ok = ok and all(r == 0 for r in resid)
tot = fits['total4']
ok = ok and tot[al] == sp.Rational(17, 630) and tot[be] == sp.Rational(1, 210) and tot[ga] == 0
print('V/V_flat = 1 + l^4 (17 E^2/630 + B^2/210):', 'PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
