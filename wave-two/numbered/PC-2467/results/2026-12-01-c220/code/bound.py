"""GW250114 lambda^{1/14} bound from the measured conditional map and the computed (2,2,0) coefficient (laptop, < 1 s).

Map (MEASURED, results/2026-12-01-finite-spin): M delta omega_220 = e^{i phi} L, L = |c| lambda/M_src^14,
lambda^{1/14} <= (G M_src/c^2) (L90(phi)/|c|)^{1/14}, G M_src/c^2 = 92.58 km, 12 phases x starts 6M (+Kerr 221), 12M, 17M.
c(chi) = c3 chi^3 F(chi): c3 computed here (O(lambda chi^3), polar mirror-even (2,2,0), m = 2); F = finite-spin factor.
Also: the published J^2 analog of F, horizon and J_K-saturation factors, and the base-109 mixed read of the sign of c3.
Usage: python3 bound.py c220_dense.json FINITE_SPIN_DIR out.json"""
import json, sys
from fractions import Fraction
import numpy as np

dense = json.load(open(sys.argv[1]))
fs = sys.argv[2]
chi, chi_lo, chi_hi = 0.676, 0.665, 0.686
GM = 92.58
c3 = complex(*dense['results']['m=2']['J4']['domega'])
c3m1 = complex(*dense['results']['m=1']['J4']['domega'])
phc = np.angle(c3)
L90 = {}
for fn, lab in (('main_t12.json', '12M'), ('var_t17.json', '17M'), ('var_t6_221.json', '6M+221')):
    d = json.load(open(f'{fs}/{fn}'))
    rows = d['cond220']['rows']
    L90[lab] = (np.array([r['phi'] for r in rows]), np.array([r['stats']['abs_upper90'] for r in rows]))
out = {'c3_m2': [c3.real, c3.imag], 'abs_c3': abs(c3), 'arg_c3_deg': float(np.degrees(phc)),
       'c3_m1': [c3m1.real, c3m1.imag]}


def lam14(Lv, cabs):
    return GM*(Lv/cabs)**(1/14)


# worst case over phases and starts, and at the phase of c3 (linear interpolation on the 30-degree grid; the line is
# symmetric under phi -> phi + pi because L is signed)
worst = max(L.max() for _, L in L90.values())
atph = {}
for lab, (ph, L) in L90.items():
    p = np.mod(phc, np.pi)
    atph[lab] = float(np.interp(p, np.concatenate([ph[ph < np.pi], [np.pi]]), np.concatenate([L[ph < np.pi], [L[0]]])))
out['L90_worst'] = float(worst)
out['L90_at_arg_c3'] = atph
X_worst = GM*worst**(1/14)
out['map_km_unit_c_worst'] = X_worst
lead = abs(c3)*chi**3
out['abs_c_leading_0.676'] = lead
out['abs_c_leading_range_chi_5_95'] = [abs(c3)*chi_lo**3, abs(c3)*chi_hi**3]
out['bound_leading_worst_km'] = lam14(worst, lead)
out['bound_leading_at_phase_km'] = {k: lam14(v, lead) for k, v in atph.items()}
out['bound_leading_chi_range_km'] = [lam14(worst, abs(c3)*chi_hi**3), lam14(worst, abs(c3)*chi_lo**3)]
# finite-spin factor: published J^2 analog and heuristic factors (ASSERTED use)
cq = np.loadtxt(f'{fs}/lit/quartic_2_plus_l2_m2_n0.txt')
poly = lambda x: sum((a + 1j*b)*x**int(k) for k, a, b in cq)
c1 = complex(cq[1, 1], cq[1, 2])
F2 = poly(chi)/(c1*chi)
rp = 1 + np.sqrt(1 - chi**2)
th = np.linspace(1e-6, np.pi - 1e-6, 20001)
xx = chi*np.cos(th)/rp
sat = np.imag((1 - 1j*xx)**-6)/(6*xx)
w2 = np.sin(th)**5; w4 = np.sin(th)**5*np.cos(th)**2
out['finite_spin'] = {
    'F_J2_published_0.676': [F2.real, F2.imag, abs(F2), float(np.degrees(np.angle(F2)))],
    'horizon_factor_p10': (2/rp)**10, 'horizon_factor_p24': (2/rp)**24,
    'JK_saturation_pole_cubed': float(sat[0]**3), 'JK_saturation_mean_J2': float(np.trapezoid(w2*sat, th)/np.trapezoid(w2, th)),
    'JK_saturation_mean_J4': float(np.trapezoid(w4*sat**3, th)/np.trapezoid(w4, th))}
fsd = out['finite_spin']
fsd['heuristic_J2'] = fsd['horizon_factor_p10']*fsd['JK_saturation_mean_J2']
fsd['heuristic_J4'] = fsd['horizon_factor_p24']*fsd['JK_saturation_mean_J4']
fsd['J2_calibration_ratio'] = abs(F2)/fsd['heuristic_J2']
bracket = (1.0, 60.0)
out['bracket_F'] = bracket
out['bound_over_bracket_km'] = [lam14(worst, lead*bracket[1]), lam14(worst, lead*bracket[0])]
out['bound_if_F_0.1_km'] = lam14(worst, lead*0.1)
Fc = fsd['heuristic_J4']*fsd['J2_calibration_ratio']
out['heuristic_central_F'] = Fc
out['bound_heuristic_central_km'] = lam14(worst, lead*Fc)
# base-109 mixed read (Proposition 4): F(x) = (R + x)^2 with R the depth-6 integer encoding of Re c3, Im c3
p = 109
for part, v in (('Re', c3.real), ('Im', c3.imag)):
    R = round(v*p**3)
    h = Fraction(p**2, p**3)
    F = lambda x: (R + x)**2
    B = F(h) - F(0) - h*h
    out[f'mixed_read_sign_{part}'] = {'B_h': str(B), 'sign_read': int(np.sign(float(B))), 'sign_direct': int(np.sign(v)),
                                      'B_equals_2hR': B == 2*h*R}
# golden magnitude scoring
phi_g = (1 + 5**0.5)/2
out['golden'] = {'abs_c3_in_[1/phi,phi]': 1/phi_g <= abs(c3) <= phi_g, 'abs_c3_in_[17/23,23/17]': 17/23 <= abs(c3) <= 23/17}
print(json.dumps(out, indent=1))
json.dump(out, open(sys.argv[3], 'w'), indent=1)
