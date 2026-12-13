"""Convention map: corpus J^2 axial pole shift vs Cano et al. quartic_2 (eps2 C~^2) at chi=0, and the
published J^2 analog evaluated at finite spin. Laptop, < 1 s."""
import numpy as np, json, sys
bkq = sys.argv[1]
# corpus pipeline: delta V = -8*144*lam2*M^2*K*f/r^10 for lam2*J^2, K=L(L-2)=24 at l=2
K = 24
alpha10_coef = -8*144*K * 4/2**10     # alpha_10 * M^6/lam2 with r_H=2M: -1152*K*M^2*r_H^2/r_H^10
assert abs(alpha10_coef + 108) < 1e-12
rHe10 = complex(0.003685314, 0.006524445)   # corpus independent power-10 response (j4 note, line 50)
ours = alpha10_coef*rHe10/2                  # M*delta omega per (lam2/M^6)
# J^4 slow-spin check of the same pipeline, |m|=1: alpha_24 = -D*<cos^2>*K/2^22 per Lambda
D = 48*(288*12)**2
rHe24 = complex(-0.00256389076, 0.00189196642)
z1 = -D*(3/7)*K/2**22*rHe24/2
def poly(fn, x):
    c = np.loadtxt(f'{bkq}/{fn}')
    return complex(sum((a + 1j*b)*x**int(k) for k, a, b in c))
out = {'ours_J2_axial_l2_static': [ours.real, ours.imag],
       'cano_quartic2_minus_l2m2n0_c0': [poly('quartic_2_minus_l2_m2_n0.txt', 0).real, poly('quartic_2_minus_l2_m2_n0.txt', 0).imag],
       'cano_quartic2_minus_l2m1n0_c0': [poly('quartic_2_minus_l2_m1_n0.txt', 0).real, poly('quartic_2_minus_l2_m1_n0.txt', 0).imag],
       'Z1_recomputed': [z1.real, z1.imag]}
out['rel_diff_static'] = abs(ours - poly('quartic_2_minus_l2_m2_n0.txt', 0))/abs(ours)
for chi in (0.28, 0.68, 0.70):
    for fn in ('quartic_2_minus_l2_m1_n0.txt', 'quartic_2_plus_l2_m1_n0.txt', 'quartic_2_minus_l2_m2_n0.txt',
               'quartic_2_plus_l2_m2_n0.txt', 'quartic_2_minus_l2_m2_n1.txt', 'quartic_2_plus_l2_m2_n1.txt'):
        v = poly(fn, chi)
        out[f'{fn[:-4]}@{chi}'] = [round(v.real, 4), round(v.imag, 4), round(abs(v), 4)]
# m-linearity of the O(chi) coefficients
c = {fn: np.loadtxt(f'{bkq}/{fn}') for fn in ('quartic_2_plus_l2_m1_n0.txt', 'quartic_2_plus_l2_m2_n0.txt',
                                               'quartic_2_minus_l2_m1_n0.txt', 'quartic_2_minus_l2_m2_n0.txt')}
for pol in ('plus', 'minus'):
    a1 = c[f'quartic_2_{pol}_l2_m1_n0.txt'][1, 1:] ; a2 = c[f'quartic_2_{pol}_l2_m2_n0.txt'][1, 1:]
    out[f'c1_ratio_m2_over_m1_{pol}'] = [float(a2[0]/a1[0]), float(a2[1]/a1[1])]
# Cano 2307.07431 Table V chi=0.7, O(chi^14) column, quartic eps2 (2,2,0), for comparison with the repo fit
out['cano2023_tableV_chi0.7'] = {'d2plus': [-1.697, -0.118], 'd2minus': [-1.908, -0.957]}
r = lambda chi: 1 + np.sqrt(1 - chi**2)
out['horizon_factor_(2M/r+)^p'] = {f'p={p},chi={x}': round((2/r(x))**p, 3) for p in (10, 24) for x in (0.28, 0.68)}
print(json.dumps(out, indent=1))
