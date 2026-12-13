"""Random tests of each proof step (Lemma 1, Theorems A-C of the document), for random 3- and 4-detector networks of ideal L-shaped interferometers."""

import json
import sys

import numpy as np

from common import (BASIS, design, from_coords, kernel, null_axis, pencil_zeros, random_L_detector, random_rotation,
                    refine_min, fibonacci_sphere, sky_smin, smin, tt_basis, detector_tensor)

rng = np.random.default_rng(20261126)
out = {}

# Lemma 1: a nonzero STF tensor with det 0 lies in the TT space of its null axis, and conversely.
worst = 0.0
for _ in range(2000):
    A, B = (from_coords(rng.normal(size=5)) for _ in range(2))
    roots, _ = pencil_zeros(A, B, grid=400)
    assert len(roots) >= 1, "odd cubic must vanish somewhere"
    K = np.cos(roots[0]) * A + np.sin(roots[0]) * B
    K /= np.linalg.norm(K)
    n, w = null_axis(K)
    E = tt_basis(n)
    proj = np.einsum("aij,ij->a", E, K)
    worst = max(worst, np.linalg.norm(K @ n), np.linalg.norm(K - np.einsum("a,aij->ij", proj, E)))
    H = np.einsum("a,aij->ij", rng.normal(size=2), E)
    assert abs(np.linalg.det(H)) < 1e-12 and abs(np.trace(H)) < 1e-12
assert worst < 1e-9
out["lemma1_max_residual_K_minus_TT_projection"] = worst

# Parity used in Theorem A: det(-K) = -det(K).
K = from_coords(rng.normal(size=5))
assert np.isclose(np.linalg.det(-K), -np.linalg.det(K))

# Lemma 2: max overlap of K with unit TT tensors is (lmax - lmin)/sqrt2, and 1 - that^2 = (3/2) lmid^2 for unit trace-free K.
gap = 0.0
for _ in range(300):
    K = from_coords(rng.normal(size=5)); K /= np.linalg.norm(K)
    lam = np.linalg.eigvalsh(K)
    pred = (lam[2] - lam[0]) / np.sqrt(2)
    best = -1
    for _ in range(400):
        R = random_rotation(rng)
        H = R @ np.diag([1, 0, -1]) @ R.T / np.sqrt(2)
        best = max(best, np.sum(H * K))
        assert np.sum(H * K) <= pred + 1e-12
    _, V = np.linalg.eigh(K)
    Hal = (np.outer(V[:, 2], V[:, 2]) - np.outer(V[:, 0], V[:, 0])) / np.sqrt(2)
    assert np.isclose(np.sum(Hal * K), pred)
    assert np.isclose(1 - pred ** 2, 1.5 * lam[1] ** 2)
    gap = max(gap, pred - best)
out["lemma2_random_search_gap_to_vonNeumann_max"] = gap

# Theorem A on random 3-detector networks.
counts = {}
worst_blind = 0.0
for _ in range(300):
    ts = np.array([random_L_detector(rng) for _ in range(3)])
    ker, s, rank = kernel(ts)
    assert len(ker) >= 2
    roots, _ = pencil_zeros(ker[0], ker[1], grid=2000)
    counts[len(roots)] = counts.get(len(roots), 0) + 1
    for t in roots:
        n, _ = null_axis(np.cos(t) * ker[0] + np.sin(t) * ker[1])
        worst_blind = max(worst_blind, smin(ts, n))
assert set(counts) <= {1, 3}
assert worst_blind < 1e-9
out["random_3det_blind_axis_counts"] = {str(k): v for k, v in sorted(counts.items())}
out["random_3det_max_smin_at_predicted_blind_axes"] = worst_blind

# Theorems B and C on random 4-detector networks: invertible kernel generator => positive all-sky minimum, bound of Theorem C holds.
pts = fibonacci_sphere(3000)
ratios = []
for _ in range(40):
    ts = np.array([random_L_detector(rng) for _ in range(4)])
    ker, s, rank = kernel(ts)
    assert rank == 4 and len(ker) == 1
    K = ker[0] / np.linalg.norm(ker[0])
    lam = np.linalg.eigvalsh(K)
    bound = s[3] * np.sqrt(1.5) * abs(lam[1])
    vals = sky_smin(ts, pts)
    m, _ = refine_min(ts, pts[np.argmin(vals)])
    m = min(m, vals.min())
    assert m >= bound - 1e-12, (m, bound)
    ratios.append(m / bound)
out["random_4det_min_over_bound_ratio_range"] = [float(min(ratios)), float(max(ratios))]

# Theorem B converse: force a singular kernel generator, then the network is exactly blind on its null axis.
worst = 0.0
for _ in range(100):
    ts3 = np.array([random_L_detector(rng) for _ in range(3)])
    ker, _, _ = kernel(ts3)
    t = pencil_zeros(ker[0], ker[1], grid=2000)[0][0]
    K0 = np.cos(t) * ker[0] + np.sin(t) * ker[1]
    w, V = np.linalg.eigh(K0)          # eigenvalues (-l, 0, l) up to rounding
    D4 = detector_tensor((V[:, 0] + V[:, 2]) / np.sqrt(2), V[:, 1])
    assert abs(np.sum(D4 * K0)) < 1e-12
    ts = np.vstack([ts3, D4[None]])
    ker4, s4, rank4 = kernel(ts)
    assert rank4 == 4
    assert abs(np.linalg.det(ker4[0])) < 1e-10
    worst = max(worst, smin(ts, V[:, 1]))
assert worst < 1e-9
out["forced_singular_4det_max_smin_on_null_axis"] = worst

# Positive per-detector weights (noise whitening) leave the kernel, hence the blind axes, unchanged.
ts = np.array([random_L_detector(rng) for _ in range(3)])
ker, _, _ = kernel(ts)
wts = rng.uniform(0.1, 10, size=3)
kerw, _, _ = kernel(ts * wts[:, None, None])
P = lambda ks: sum(np.outer(k.ravel(), k.ravel()) for k in ks)
assert np.allclose(P(ker), P(kerw), atol=1e-10)
out["weights_preserve_kernel"] = True

print(json.dumps(out, indent=2))
print("check_lemmas: PASS")
