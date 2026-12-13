"""Hanford, Livingston, Virgo, KAGRA (LALSuite nominal geometry): blind axes of HLV, the HLVK criterion and bound, sky scan."""

import json

import numpy as np

from common import (ARMS, VERTEX, C, antenna, fibonacci_sphere, kernel, lonlat, null_axis, pencil_zeros, refine_min,
                    sky_smin, smin, tensors)

out = {}
# Unit-vector sanity for the copied constants.
for k, (a, b) in ARMS.items():
    a, b = np.array(a), np.array(b)
    assert abs(np.linalg.norm(a) - 1) < 1e-6 and abs(np.linalg.norm(b) - 1) < 1e-6
    out.setdefault("arm_dot_products", {})[k] = float(a @ b)

pts = fibonacci_sphere(40000)

# Three detectors.
hlv = tensors(["H1", "L1", "V1"])
ker, s3, rank3 = kernel(hlv)
assert rank3 == 3 and len(ker) == 2
roots, _ = pencil_zeros(ker[0], ker[1])
axes = []
for t in roots:
    n, w = null_axis(np.cos(t) * ker[0] + np.sin(t) * ker[1])
    lon, lat = lonlat(n)
    axes.append({"lon_deg": round(lon, 3), "lat_deg": round(lat, 3), "hlv_smin": float(smin(hlv, n)),
                 "hlvk_smin": float(smin(tensors(["H1", "L1", "V1", "K1"]), n))})
    assert smin(hlv, n) < 1e-12
out["hlv_singular_values"] = s3.tolist()
out["hlv_blind_axes"] = axes
v3 = sky_smin(hlv, pts)
out["hlv_grid_min_smin"] = float(v3.min())
out["hlv_sky_fraction_smin_below_0.05"] = float((v3 < 0.05).mean())
out["hlv_sky_fraction_smin_below_0.1"] = float((v3 < 0.1).mean())

# Four detectors.
net = tensors(["H1", "L1", "V1", "K1"])
ker4, s4, rank4 = kernel(net)
assert rank4 == 4 and len(ker4) == 1
K = ker4[0] / np.linalg.norm(ker4[0])
lam = np.linalg.eigvalsh(K)
if lam[1] < 0:
    lam = -lam[::-1]
bound = s4[3] * np.sqrt(1.5) * abs(lam[1])
v4 = sky_smin(net, pts)
m, nm = refine_min(net, pts[np.argmin(v4)])
m = min(m, float(v4.min()))
assert m >= bound - 1e-12
out.update({
    "hlvk_singular_values": s4.tolist(), "hlvk_kernel_eigenvalues": lam.tolist(), "hlvk_det_K": float(np.prod(lam)),
    "hlvk_bound": float(bound), "hlvk_grid_min_smin": float(v4.min()), "hlvk_refined_min_smin": float(m),
    "hlvk_argmin_lonlat_deg": lonlat(nm), "hlvk_min_over_bound": float(m / bound),
})

# Delays: in the frequency domain each detector gets a unit-modulus phase, which leaves singular values unchanged.
n = pts[123]
phase = np.exp(-2j * np.pi * 100.0 * np.array([n @ np.array(VERTEX[k]) for k in ["H1", "L1", "V1", "K1"]]) / C)
assert np.allclose(np.linalg.svd(phase[:, None] * antenna(net, n), compute_uv=False), np.linalg.svd(antenna(net, n), compute_uv=False))
out["delay_phases_preserve_singular_values"] = True

# Compare with the values quoted in the document (Section 'Worked example').
doc_axes = [(-142.21, 49.20), (57.23, 57.91), (134.82, 0.057)]
match = all(any(abs(a["lon_deg"] - lo) < 0.02 and abs(a["lat_deg"] - la) < 0.02 for a in axes) for lo, la in doc_axes)
assert match
assert bool(np.allclose(lam, [-0.77374, 0.16104, 0.61270], atol=2e-5))
assert abs(bound - 0.03492) < 5e-6
out["document_values_match"] = True

print(json.dumps(out, indent=2))
print("check_real_network: PASS")
