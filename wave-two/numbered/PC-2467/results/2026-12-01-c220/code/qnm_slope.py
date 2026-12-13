"""GR check: d(M omega_220)/d chi at chi = 0 from the qnm package (Stein 2019), for comparison with the jet-engine
Kerr O(a) frame-dragging result. The package takes a >= 0, so the a < 0 value uses the azimuthal reflection
phi -> -phi, which maps Kerr(a) to Kerr(-a) and m to -m at the same frequency: omega_{l,m}(-a) = omega_{l,-m}(a)
on the same (Re omega > 0) branch. A one-sided Richardson estimate is a cross-check."""
import json, sys
import qnm
pos = qnm.modes_cache(s=-2, l=2, m=2, n=0)
neg = qnm.modes_cache(s=-2, l=2, m=-2, n=0)
out = {'qnm_version': qnm.__version__}
w0, _, _ = pos(a=0.0)
out['omega_chi0'] = [w0.real, w0.imag]
for h in (1e-3, 2e-3):
    wp, _, _ = pos(a=h)
    wm = neg(a=h)[0]
    d = (wp - wm)/(2*h)
    out[f'slope_central_h{h}'] = [d.real, d.imag]
w1, w2 = pos(a=1e-3)[0], pos(a=2e-3)[0]
d = (4*w1 - w2 - 3*w0)/(2e-3)
out['slope_richardson_h1e-3'] = [d.real, d.imag]
w676, _, _ = pos(a=0.676)
out['omega_chi0.676'] = [w676.real, w676.imag]
print(json.dumps(out, indent=1))
json.dump(out, open(sys.argv[1], 'w'), indent=1)
