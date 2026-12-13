"""Shared geometry: detector tensors, the STF basis, antenna matrices, kernels, blind axes."""

import numpy as np
from scipy.optimize import brentq, minimize

# Earth-fixed unit arm vectors and vertex positions (m), copied from LALSuite lal/lib/tools/LALDetectors.h.
ARMS = {
    "H1": ((-0.22389266154, 0.79983062746, 0.55690487831), (-0.91397818574, 0.02609403989, -0.40492342125)),
    "L1": ((-0.95457412153, -0.14158077340, -0.26218911324), (0.29774156894, -0.48791033647, -0.82054461286)),
    "V1": ((-0.70045821479, 0.20848948619, 0.68256166277), (-0.05379255368, -0.96908180549, 0.24080451708)),
    "K1": ((-0.3759040, -0.8361583, 0.3994189), (0.7164378, 0.01114076, 0.6975620)),
}
VERTEX = {
    "H1": (-2.16141492636e6, -3.83469517889e6, 4.60035022664e6),
    "L1": (-7.42760447238e4, -5.49628371971e6, 3.22425701744e6),
    "V1": (4.54637409900e6, 8.42989697626e5, 4.37857696241e6),
    "K1": (-3777336.024, 3484898.411, 3765313.697),
}
C = 299792458.0


def detector_tensor(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return (np.outer(a, a) - np.outer(b, b)) / 2


def tensors(names):
    return np.array([detector_tensor(*ARMS[k]) for k in names])


def stf_basis():
    """Orthonormal (Frobenius) basis of the 5-dim space of symmetric trace-free 3x3 matrices."""
    e = np.eye(3)
    sym = lambda i, j: (np.outer(e[i], e[j]) + np.outer(e[j], e[i])) / np.sqrt(2)
    return np.array([sym(0, 1), sym(0, 2), sym(1, 2),
                     np.diag([1, -1, 0]) / np.sqrt(2), np.diag([1, 1, -2]) / np.sqrt(6)])


BASIS = stf_basis()


def design(ts):
    """Network map from STF coordinates to detector readings: row i = <D_i, basis_k>."""
    return np.einsum("dij,kij->dk", ts, BASIS)


def from_coords(v):
    return np.einsum("k,kij->ij", v, BASIS)


def kernel(ts, tol=1e-10):
    m = design(ts)
    _, s, vt = np.linalg.svd(m, full_matrices=True)
    rank = int((s > tol * max(1.0, s[0])).sum())
    return [from_coords(v) for v in vt[rank:]], s, rank


def tt_basis(n):
    """Orthonormal plus/cross basis (unit Frobenius) of the transverse trace-free space of direction n."""
    n = np.asarray(n, float) / np.linalg.norm(n)
    p = np.cross(n, [0.0, 0.0, 1.0] if abs(n[2]) < 0.9 else [1.0, 0.0, 0.0])
    p /= np.linalg.norm(p)
    q = np.cross(n, p)
    return np.array([(np.outer(p, p) - np.outer(q, q)) / np.sqrt(2), (np.outer(p, q) + np.outer(q, p)) / np.sqrt(2)])


def antenna(ts, n):
    return np.einsum("dij,aij->da", ts, tt_basis(n))


def smin(ts, n):
    return np.linalg.svd(antenna(ts, n), compute_uv=False)[-1]


def fibonacci_sphere(m):
    i = np.arange(m) + 0.5
    z = 1 - 2 * i / m
    phi = np.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=1)


def sky_smin(ts, pts):
    """Vectorised smallest singular value of the N x 2 antenna matrix over many directions."""
    out = np.empty(len(pts))
    for j, n in enumerate(pts):
        out[j] = smin(ts, n)
    return out


def refine_min(ts, n0):
    to_n = lambda x: np.array([np.cos(x[1]) * np.cos(x[0]), np.cos(x[1]) * np.sin(x[0]), np.sin(x[1])])
    x0 = [np.arctan2(n0[1], n0[0]), np.arcsin(np.clip(n0[2], -1, 1))]
    r = minimize(lambda x: smin(ts, to_n(x)), x0, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-15, "maxiter": 4000})
    return r.fun, to_n(r.x)


def pencil_zeros(A, B, grid=20000):
    """Angles t in [0, pi) with det(cos t A + sin t B) = 0 (sign changes, refined). Returns None if det vanishes identically."""
    f = lambda t: np.linalg.det(np.cos(t) * A + np.sin(t) * B)
    ts = np.linspace(0, np.pi, grid + 1)
    vals = np.array([f(t) for t in ts])
    scale = max(np.abs(vals).max(), 1e-300)
    if np.abs(vals).max() < 1e-12:
        return None
    roots = []
    for i in range(grid):
        if vals[i] == 0:
            roots.append(ts[i])
        elif vals[i] * vals[i + 1] < 0:
            roots.append(brentq(f, ts[i], ts[i + 1], xtol=1e-14))
    return roots, scale


def null_axis(K):
    w, v = np.linalg.eigh(K)
    k = int(np.argmin(np.abs(w)))
    return v[:, k], w


def lonlat(n):
    n = n if n[2] >= 0 else -n
    return float(np.degrees(np.arctan2(n[1], n[0]))), float(np.degrees(np.arcsin(n[2])))


def random_rotation(rng):
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q @ np.diag(np.sign(np.diag(r)))
    return q * np.linalg.det(q)


def random_L_detector(rng):
    R = random_rotation(rng)
    return detector_tensor(R[:, 0], R[:, 1])
