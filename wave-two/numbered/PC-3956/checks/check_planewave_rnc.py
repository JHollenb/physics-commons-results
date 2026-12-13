"""Plane wave through the perturbative machinery (paper Sec. 4.1).

A vacuum type-N field with E = a diag(1,-1,0), B = a [[0,1,0],[1,0,0],[0,0,0]] (so E^2 = B^2 = 2a^2).
With a = 1/2 (E^2 = B^2 = 1/2, which is kappa = 1 in check_planewave_exact.py) the corrected formula
gives (17/630 + 3/630)/2 = 1/63. Wang's Eq. 79 gives (127/4725 + 1/105)/2 = 86/4725.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

from acd import EB_invariants, acd_volume, check_riemann, weyl_from_EB

t0 = time.time()
a = sp.Rational(1, 2)
E = [[a, 0, 0], [0, -a, 0], [0, 0, 0]]
B = [[0, a, 0], [a, 0, 0], [0, 0, 0]]
C = weyl_from_EB(E, B)
check_riemann(C)
E2, B2, EB = EB_invariants(C)
o = acd_volume(C)
print('E^2 =', E2, ' B^2 =', B2, ' E.B =', EB)
print('pieces:', o)
print('total (l=1):', o['total4'], '  corrected formula 17E^2/630 + B^2/210 =', sp.Rational(17, 630) * E2 + B2 / 210,
      '  Wang Eq.79 =', sp.Rational(127, 4725) * E2 + sp.Rational(1, 105) * B2)
ok = o['total4'] == sp.Rational(1, 63) and o['boundary'] == sp.Rational(29, 1800) and o['jacobian'] == sp.Rational(-1, 4200)
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
