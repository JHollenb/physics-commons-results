"""Degenerate and ideal networks: co-aligned detectors, a network blind on a whole great circle, a rank-3 four-detector network, and the ideal four-detector example."""

import json

import numpy as np

from common import (ARMS, detector_tensor, fibonacci_sphere, kernel, null_axis, pencil_zeros, refine_min, sky_smin, smin,
                    tensors)

out = {}
e = np.eye(3)
s2 = np.sqrt(2)

# 1. Two identical detectors plus Virgo: rank 2, kernel 3-dim; any 2-plane in it still gives a blind axis.
ts = np.vstack([tensors(["H1", "H1", "V1"])])
ker, s, rank = kernel(ts)
assert rank == 2 and len(ker) == 3
roots, _ = pencil_zeros(ker[0], ker[1])
n, _ = null_axis(np.cos(roots[0]) * ker[0] + np.sin(roots[0]) * ker[1])
assert smin(ts, n) < 1e-12
out["coaligned_rank"] = rank
out["coaligned_blind_smin"] = float(smin(ts, n))

# 2. Kernel plane made only of singular tensors: blind along an entire great circle (count of blind axes is not always 1 or 3).
ts = np.array([detector_tensor(e[0], e[1]), detector_tensor(e[0], e[2]), detector_tensor((e[1] + e[2]) / s2, (e[1] - e[2]) / s2)])
ker, s, rank = kernel(ts)
assert rank == 3
assert pencil_zeros(ker[0], ker[1]) is None          # det vanishes identically on the kernel
circle = [np.array([0, np.cos(t), np.sin(t)]) for t in np.linspace(0, np.pi, 50)]
out["great_circle_max_smin"] = float(max(smin(ts, n) for n in circle))
assert out["great_circle_max_smin"] < 1e-12

# 3. Four detectors but only rank 3 (a duplicate): kernel 2-dim, so blind somewhere by Theorem B (rank at most 3).
ts = tensors(["H1", "L1", "V1", "V1"])
ker, s, rank = kernel(ts)
assert rank == 3 and len(ker) == 2
roots, _ = pencil_zeros(ker[0], ker[1])
n, _ = null_axis(np.cos(roots[0]) * ker[0] + np.sin(roots[0]) * ker[1])
out["rank3_four_detector_blind_smin"] = float(smin(ts, n))
assert smin(ts, n) < 1e-12

# 4. Ideal example: three off-diagonal responses plus diag(1,-1,0); kernel diag(1,1,-2), bound = s4/2.
ts = np.array([detector_tensor((e[i] + e[j]) / s2, (e[i] - e[j]) / s2) for i, j in [(0, 1), (0, 2), (1, 2)]] +
              [detector_tensor(e[0], e[1])])
ker, s, rank = kernel(ts)
K = ker[0] / np.linalg.norm(ker[0])
assert np.allclose(np.abs(K), np.abs(np.diag([1, 1, -2]) / np.sqrt(6)), atol=1e-12)
lam = np.linalg.eigvalsh(K)
bound = s[3] * np.sqrt(1.5) * abs(lam[1])
pts = fibonacci_sphere(20000)
v = sky_smin(ts, pts)
m, nm = refine_min(ts, pts[np.argmin(v)])
m = min(m, float(v.min()))
assert np.isclose(bound, s[3] / 2) and m >= bound - 1e-12
out.update({"ideal_singular_values": s.tolist(), "ideal_bound": float(bound), "ideal_min_smin": float(m), "ideal_argmin": nm.tolist()})

print(json.dumps(out, indent=2))
print("check_edge_cases: PASS")
