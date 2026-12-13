"""Certify the time-step row defect of the frozen BTZ collector rows (exact projected generator).

Model: the archived chiral collar on the frozen loaded BTZ path (compactness 0.02), Neumann meter
(65 modes), midpoint field lattice h = 25/6 to bandwidth 6400 (1536 nodes), 2048 exponential-midpoint
steps, three active 4800-mixer ports and the compact field witness. The certificate bounds the
difference between the stepped rows and the exact continuous-time rows of the SAME projected generator
(field band 6400, 65 meter modes). The hard-band and meter tails are measured (forcing norms, Born
amplitude) but not certified: no useful infinite-dimensional propagator bound is available here.

Stages: cert (rows, a-posteriori residual, tails, image sum), prop (stepped propagator norm with
rigorous Gershgorin checkpoints), knot (knot-aligned stepping and signed scores; needs the archive's
replay modules on sys.path), smoke (tiny version of cert).

Labels used in the output: PROVED (inequality argued in the write-up), CHECKED (rigorous computation
under the stated floating-point model), MEASURED (floating-point evidence, not a bound).
"""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, pi
from pathlib import Path
import platform
import socket
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ORDER = 3                      # Taylor order kept exactly per cell
U = 2.0 ** -53                 # unit roundoff, binary64
LIBM_ULPS = 4.0                # assumed relative error of libm sin/cos/exp/sqrt (glibc: <= 1 ulp)
STATION_CENTER = -np.log(0.40 - 0.24)
OSCILLATOR_GAP = 419.0 * (0.40 - 0.24)
METER_HALF_LENGTH = 0.008
METER_WAVE_SPEED = 0.10
APERTURE = 0.045


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def gamma_n(n):
    return n * U / (1 - n * U)


# ----------------------------------------------------------------------------- archive and path

def load_archive(results):
    path = json.loads((results / "btz-quantum-absorbing-ring.json").read_text(), parse_float=Fraction)
    design = json.loads((results / "btz-affine-oscillator-design/job-5def8201dd70/report.json").read_text(),
                        parse_float=Fraction)
    archive = json.loads((results / "btz-outgoing-field-recovery.json").read_text())
    chosen = design["fixed_receiver_design"]["chosen"]
    return path, chosen, archive


def hermite_pieces(path, chosen):
    """Exact rational cubic Hermite pieces of the archived clock path (as support_hull does)."""
    compactness = Fraction(1, 50)
    panel = next(r for r in reversed(path["panels"]) if r["compactness"] == compactness and r["arm"] == "coupled")
    clock = path["native_oscillator_on_frozen_paths"]
    rate = clock["selected_clock"]["clock_rate"]
    origin = next(r["clock_origin"] for r in clock["panels"]
                  if r["compactness"] == compactness and r["arm"] == "coupled")
    offset = chosen["options"]["offset"]
    center_shift = Fraction(STATION_CENTER) + offset     # float STATION_CENTER as exact rational
    nodes = [(center_shift + rate * (row["proper_clock"] - origin), row["z"],
              1 / (rate * row["proper_clock_per_label"])) for row in panel["samples"]]
    pieces = []
    for (t0, x0, s0), (t1, x1, s1) in zip(nodes[:-1], nodes[1:]):
        hstep = t1 - t0
        assert hstep > 0
        # x(t) = x0 + s0 u + c2 u^2 + c3 u^3, u = t - t0 (standard Hermite)
        c2 = (3 * (x1 - x0) - (2 * s0 + s1) * hstep) / hstep**2
        c3 = (-2 * (x1 - x0) + (s0 + s1) * hstep) / hstep**3
        pieces.append((t0, t1, (x0, s0, c2, c3)))
    return pieces


def piece_at(pieces, t):
    for t0, t1, coef in pieces:
        if t0 <= t <= t1:
            return t0, t1, coef
    raise ValueError("time outside the archived clock map")


def piece_taylor(coef, t0, c):
    """Taylor coefficients of x, s = x', s' = x'' at the (rational) time c for one cubic piece."""
    x0, s0, c2, c3 = coef
    u = c - t0
    x = (x0 + s0 * u + c2 * u**2 + c3 * u**3, s0 + 2 * c2 * u + 3 * c3 * u**2, c2 + 3 * c3 * u, c3)
    return [float(v) for v in x]      # x, x', x''/2, x'''/6  (Taylor coefficients of x about c)


# ----------------------------------------------------------------------------- truncated power series

def tps_mul(a, b):
    out = np.zeros(np.broadcast_shapes(a.shape, b.shape), dtype=np.result_type(a, b))
    for k in range(ORDER + 1):
        for j in range(k + 1):
            out[k] = out[k] + a[j] * b[k - j]
    return out


def tps_exp(a):
    out = np.zeros_like(a, dtype=complex)
    out[0] = np.exp(a[0])
    for k in range(1, ORDER + 1):
        acc = 0
        for j in range(1, k + 1):
            acc = acc + j * a[j] * out[k - j]
        out[k] = acc / k
    return out


def tps_recip(a):
    out = np.zeros_like(a)
    out[0] = 1 / a[0]
    for k in range(1, ORDER + 1):
        acc = 0
        for j in range(1, k + 1):
            acc = acc + a[j] * out[k - j]
        out[k] = -acc * out[0]
    return out


def tps_const(value, shape):
    out = np.zeros((ORDER + 1,) + shape, dtype=np.result_type(value))
    out[0] = value
    return out


def tps_sinc(y):
    """sinc(y) = sin(y)/y as a series, with a Taylor branch where y0 is small."""
    small = np.abs(y[0]) < 1e-2
    expo = tps_exp(1j * y)
    s = expo.imag
    safe = y.copy()
    safe[0] = np.where(small, 1.0, y[0])
    main = tps_mul(s, tps_recip(safe))
    # polynomial branch: 1 - y^2/6 + y^4/120 - y^6/5040
    y2 = tps_mul(y, y)
    y4 = tps_mul(y2, y2)
    y6 = tps_mul(y4, y2)
    poly = tps_const(1.0, y.shape[1:]) - y2 / 6 + y4 / 120 - y6 / 5040
    return np.where(small[None], poly, main)


def tps_pow6(a):
    a2 = tps_mul(a, a)
    a3 = tps_mul(a2, a)
    return tps_mul(a3, a3)


# ----------------------------------------------------------------------------- model

class Model:
    def __init__(self, chosen, modes=1536, bandwidth=6400, count=65, steps=2048,
                 ext_field_factor=3, ext_meter=128):
        o = chosen["options"]
        self.g = float(chosen["coupling"])
        self.hw = float(o["halfwidth"])
        self.gap = OSCILLATOR_GAP * float(o["gap_factor"])
        self.center = STATION_CENTER + float(o["offset"])
        self.center_exact = Fraction(STATION_CENTER) + o["offset"]
        self.modes, self.bandwidth, self.count, self.steps = modes, bandwidth, count, steps
        self.dp = bandwidth / modes
        self.p = (np.arange(modes) + 0.5) * self.dp
        self.carrier = np.sqrt(self.dp * self.p / (2 * pi))
        self.p_ext = (np.arange(modes, modes * ext_field_factor) + 0.5) * self.dp
        self.carrier_ext = np.sqrt(self.dp * self.p_ext / (2 * pi))
        n_all = np.arange(count + ext_meter)
        self.n, self.n_ext = n_all[:count], n_all[count:]
        self.k_all = pi * n_all / (2 * METER_HALF_LENGTH)
        self.E_all = np.sqrt(self.gap**2 + (METER_WAVE_SPEED * self.k_all) ** 2)
        self.k, self.E = self.k_all[:count], self.E_all[:count]
        self.norm_all = np.sqrt(self.gap / self.E_all) / np.sqrt(2)
        self.norm_all[0] = 1.0

    # --- bump (switch) as a series in v about the cell midpoint c
    def switch_series(self, c):
        z0 = (c - self.center) / self.hw
        z = np.zeros(ORDER + 1)
        z[0], z[1] = z0, 1 / self.hw
        one_minus = -tps_mul(z, z)
        one_minus[0] += 1
        return tps_exp(1 - tps_recip(one_minus)).real

    def kernel_series(self, xs, sw, nsel, psel, carrier):
        """Series of Z_{np}(v) = switch * speed * carrier * exp(i x p) * mask for meter rows nsel, field psel."""
        x = np.array(xs)                                  # Taylor coefficients of x(v): x0, x1, x2, x3
        s = np.zeros(ORDER + 1)
        s[0], s[1], s[2] = x[1], 2 * x[2], 3 * x[3]       # speed series (x3 term is exact: s3 = 0)
        kappa_p = APERTURE * psel / 6                      # y = kappa * s with kappa = 0.045 q / 6
        kq = self.k_all[nsel]
        nrm = self.norm_all[nsel]
        # phases: exp(i x(v) p): write exp(i x0 p) * exp(i (x1 v + x2 v^2 + x3 v^3) p)
        phase = np.zeros((ORDER + 1, len(psel)), dtype=complex)
        for kk in range(ORDER + 1):
            phase[kk] = 1j * x[kk] * psel
        expo = tps_exp(phase)                              # (K, P)
        acc = 0
        for sign, iphase in ((+1, 1j ** nsel), (-1, (-1j) ** nsel)):
            y = s[:, None, None] * (APERTURE * (psel[None, :] + sign * kq[:, None]) / 6)[None]
            acc = acc + iphase[None, :, None] * tps_pow6(tps_sinc(y))
        mask_c = nrm[None, :, None] * acc
        if nsel[0] == 0:
            y0 = s[:, None, None] * (APERTURE * psel / 6)[None, None, :]
            mask_c[:, 0, :] = tps_pow6(tps_sinc(y0))[:, 0, :]
        amp = tps_mul(sw[:, None], s[:, None]) * carrier[None]        # (K, P) real: switch*speed*carrier
        amp_phase = tps_mul(amp.astype(complex), expo)                 # (K, P)
        Z = tps_mul(1j * amp_phase[:, None, :], mask_c)                # (K, N, P)
        return Z, s

    def kernel_value(self, xs, sw0, nsel, psel, carrier):
        """Order-0 kernel Z_{np} at the midpoint (plain numpy, same formulas as the archive's collar_rows)."""
        s0, x0 = xs[1], xs[0]
        coefficient = APERTURE * s0 / (6 * pi)
        kq = self.k_all[nsel]
        nrm = self.norm_all[nsel]
        mask = nrm[:, None] * ((1j) ** nsel[:, None] * np.sinc(coefficient * (psel[None, :] + kq[:, None])) ** 6
                               + (-1j) ** nsel[:, None] * np.sinc(coefficient * (psel[None, :] - kq[:, None])) ** 6)
        if nsel[0] == 0:
            mask[0] = np.sinc(coefficient * psel) ** 6
        return 1j * (sw0 * s0 * carrier * np.exp(1j * x0 * psel))[None, :] * mask

    def meter_phase_value(self, c, nsel):
        return np.exp(1j * (c - STATION_CENTER) * self.E_all[nsel])

    def meter_phase_series(self, c, nsel):
        E = self.E_all[nsel]
        a = np.zeros((ORDER + 1, len(nsel)), dtype=complex)
        a[0] = 1j * (c - STATION_CENTER) * E
        a[1] = 1j * E
        return tps_exp(a)                                   # exp(i phi_n(v))

    # --- entrywise Cauchy majorant on the complex disc |v| <= R (R entrywise, shape (N,P))
    def cauchy_majorant(self, c, xs, R, nsel, psel, carrier):
        z0 = (c - self.center) / self.hw
        A = 1 - z0**2
        delta = R / self.hw
        eps = 2 * abs(z0) * delta + delta**2
        rho = eps / A
        ok = bool(np.all(rho < 0.5))
        sw_R = np.exp(1 - 1 / (A * (1 + np.minimum(rho, 0.5))))
        x = xs
        s_R = abs(x[1]) + 2 * abs(x[2]) * R + 3 * abs(x[3]) * R**2
        im_x = abs(x[1]) * R + abs(x[2]) * R**2 + abs(x[3]) * R**3
        E = self.E_all[nsel]
        kq = self.k_all[nsel]
        nrm = self.norm_all[nsel]
        ds = 2 * abs(x[2]) * R + 3 * abs(x[3]) * R**2            # |s(v) - s0| on the disc
        total = np.zeros((len(nsel), len(psel)))
        for sign in (+1, -1):
            q = psel[None, :] + sign * kq[:, None]
            kap = APERTURE * np.abs(q) / 6
            y0 = kap * x[1]
            dy = kap * ds
            re_min = np.maximum(y0 - dy, 0.0)
            sinc_b = np.cosh(dy) * np.minimum(1.0, 1 / np.maximum(re_min, 1e-300))
            sinc_b = np.where(re_min <= 1.0, np.cosh(dy), sinc_b)
            total = total + sinc_b**6
        bound = nrm[:, None] * total
        if nsel[0] == 0:
            kap = APERTURE * psel / 6
            y0, dy = kap * x[1], kap * ds[0]
            re_min = np.maximum(y0 - dy, 0.0)
            sb = np.where(re_min <= 1.0, np.cosh(dy), np.cosh(dy) * np.minimum(1.0, 1 / np.maximum(re_min, 1e-300)))
            bound[0] = sb**6
        M = self.g * sw_R * s_R * carrier[None, :] * np.exp(psel[None, :] * im_x) * bound * np.exp(E[:, None] * R)
        return M, ok


# ----------------------------------------------------------------------------- generator actions

def receive_of(f, Z):
    """Im(sum_p conj(f_p) Z_np) = f_q Z_p - f_p Z_q, real (R,N); two real matmuls."""
    return np.ascontiguousarray(f.real) @ Z.imag.T - np.ascontiguousarray(f.imag) @ Z.real.T


def apply_coeff(g, Zk_list, Ek_list, k, m, f):
    """Action of the k-th Taylor coefficient of G on complex rows m (R,N), f (R,P)."""
    df = 0
    dm = 0
    for j in range(k + 1):
        Ej, Zkj = Ek_list[j], Zk_list[k - j]
        send = (np.conj(m) * Ej[None]).imag                    # Im(conj(m) E_n), real (R,N)
        df = df + (send @ Zkj.real) + 1j * (send @ Zkj.imag)    # (R,P)
        dm = dm + receive_of(f, Zkj) * Ej[None]
    return g * dm, g * df


def apply_abs(g, B, am, af):
    """Entrywise-majorant action: B (N,P) nonnegative, |m| (R,N), |f| (R,P)."""
    return g * (af @ B.T), g * (am @ B)


def step_exact(g, Z0, E0, m, f, tau):
    """One exact exponential step exp(tau G0) (nilpotent of order 3)."""
    send = (np.conj(m) * E0[None]).imag
    df1 = g * ((send @ Z0.real) + 1j * (send @ Z0.imag))
    dm1 = g * receive_of(f, Z0) * E0[None]
    dm2 = g * receive_of(df1, Z0) * E0[None]                    # G0^2 w has no field part
    return m + tau * dm1 + tau**2 / 2 * dm2, f + tau * df1


def rows_norm(m, f):
    return np.sqrt((np.abs(m) ** 2).sum(axis=1) + (np.abs(f) ** 2).sum(axis=1))


# ----------------------------------------------------------------------------- rigorous sigma_max of a wide matrix

def rigorous_sigma_max_wide(A):
    """Upper bound on sigma_max(A) for real A with few rows, via Gram + similarity Gershgorin."""
    rows, cols = A.shape
    B = A @ A.T
    Babs = np.abs(A) @ np.abs(A).T
    errB = gamma_n(cols) * Babs
    lam, Q = np.linalg.eigh(B)
    M = Q.T @ B @ Q
    # error of the two 65-dim products plus propagated errB
    Mabs = np.abs(Q).T @ (np.abs(B) + errB) @ np.abs(Q)
    errM = (2 * gamma_n(rows) + 1e-15) * Mabs + np.abs(Q).T @ errB @ np.abs(Q)
    gersh = np.max(np.diag(M) + (np.abs(M) - np.diag(np.diag(M))).sum(axis=1) + errM.sum(axis=1))
    QtQ = Q.T @ Q
    dev = np.abs(QtQ - np.eye(rows)).sum(axis=1).max() + gamma_n(rows) * (np.abs(Q).T @ np.abs(Q)).sum(axis=1).max()
    lam_max = gersh / (1 - dev)
    return float(np.sqrt(max(lam_max, 0.0))), float(np.sqrt(max(lam[-1], 0.0)))


def real_kernel(Z0):
    return np.concatenate([Z0.real, Z0.imag], axis=1)


# ----------------------------------------------------------------------------- templates and ports

def bump(x):
    out = np.zeros_like(x)
    inside = np.abs(x) < 1
    out[inside] = np.exp(1 - 1 / (1 - x[inside] ** 2))
    return out


def current_templates(p, dp, center, halfwidth):
    from scipy.special import roots_legendre
    z, weights = roots_legendre(320)
    orders = np.arange(1, 9)
    angle = pi * z[:, None] * orders
    envelope = bump(z)
    functions = np.column_stack((np.cos(angle), np.sin(angle))) * envelope[:, None]
    argument = p[None, :] * (center + halfwidth * z[:, None])
    carrier = np.sqrt(p * dp / (2 * pi))
    currents = np.empty((len(z), 2 * len(p)))
    currents[:, ::2] = -np.sin(argument) * carrier
    currents[:, 1::2] = np.cos(argument) * carrier
    return halfwidth * (functions.T * weights) @ currents


def commutator(rows):
    return rows[:, ::2] @ rows[:, 1::2].T - rows[:, 1::2] @ rows[:, ::2].T


def active_ports(archive, p, dp, include_witness=True):
    mixer = np.array(next(r for r in archive["fixed_postprocessing_calibrations"] if r["cutoff"] == 4800)["pauli_weights"])
    ports, index = [], 0
    for window in archive["templates"]:
        tests = None
        for cand in window["candidates"]:
            is_witness = include_witness and window["center"] == 0.246 and window["halfwidth"] == 0.023 \
                and cand["strategy"] == "creation penalty 0.3"
            if mixer[index].sum() > 0 or is_witness:
                if tests is None:
                    tests = current_templates(p, dp, window["center"], window["halfwidth"])
                dual, squeeze = np.array(cand["dual"]), np.array(cand["squeeze"])
                bare = dual.T @ tests
                scale = commutator(bare)[0, 1]
                assert scale > 0
                selected = squeeze @ (bare / np.sqrt(scale))
                ports.append(dict(index=index, center=window["center"], halfwidth=window["halfwidth"],
                                  strategy=cand["strategy"], mixer_weight=float(mixer[index].sum()),
                                  role="witness" if (is_witness and mixer[index].sum() == 0) else "active",
                                  rows=selected, scale=float(scale)))
            index += 1
    return ports


# ----------------------------------------------------------------------------- the certificate (stage cert)

def certify(model, pieces, ports, out, knot_aligned=False, steps=None, do_tails=True, do_image=True, log=print,
            cell_range=None, state_in=None, state_out=None):
    steps = steps or model.steps
    g, hw = model.g, model.hw
    lo, hi = model.center_exact - Fraction(hw), model.center_exact + Fraction(hw)
    # cell boundaries (exact rationals)
    if knot_aligned:
        knots = sorted({t0 for t0, t1, _ in pieces if lo < t0 < hi})
        edges = [lo] + knots + [hi]
        total = hi - lo
        bounds = [lo]
        for a, b in zip(edges[:-1], edges[1:]):
            n_sub = max(1, round(float((b - a) / total * steps)))
            bounds += [a + (b - a) * Fraction(j, n_sub) for j in range(1, n_sub + 1)]
    else:
        bounds = [lo + (hi - lo) * Fraction(j, steps) for j in range(steps + 1)]
    ncell = len(bounds) - 1
    log(f"cells {ncell} knot_aligned={knot_aligned}")

    R = len(ports) * 2
    N, P = model.count, model.modes
    # stacked complex rows: meter (R,N), field (R,P)
    m = np.zeros((R, N), dtype=complex)
    f = np.zeros((R, P), dtype=complex)
    for i, port in enumerate(ports):
        sel = port["rows"]            # (2, 2P): q,p interleaved
        f[2 * i] = sel[0, ::2] + 1j * sel[0, 1::2]
        f[2 * i + 1] = sel[1, ::2] + 1j * sel[1, 1::2]
    start_norm = rows_norm(m, f)
    em = np.zeros_like(m)
    ef = np.zeros_like(f)            # accumulated leading local errors, propagated by the stepped flow
    lead_norm = np.zeros((ncell, R))
    lead_abs = np.zeros((ncell, R))
    rem_norm = np.zeros((ncell, R))
    knot_norm = np.zeros((ncell, R))
    Lop = np.zeros(ncell)
    Lop_parts = np.zeros((ncell, 6))  # op_r (poly part), op_T2, op_rho, Qtail, ||a_1||, ||a_2||
    Gnorm = np.zeros(ncell)          # rigorous g*sw*sigma_max(J_real) at midpoints
    Gnorm_sup = np.zeros(ncell)
    Gnorm_float = np.zeros(ncell)
    tau_cells = np.zeros(ncell)
    fail_cells = []
    born_f = np.zeros((R, len(model.p_ext)), dtype=complex)
    born_m = np.zeros((R, len(model.n_ext)), dtype=complex)
    forcing_f = np.zeros((ncell, R))
    forcing_m = np.zeros((ncell, R))
    row_norm_hist = np.zeros((ncell + 1, R))
    row_norm_hist[ncell] = start_norm
    meter_frac_hist = np.zeros((ncell, R))
    t_start = time.time()
    nsel_all = model.n
    i0, i1 = (0, ncell) if cell_range is None else cell_range
    if state_in is not None:
        st = np.load(state_in)
        m, f, em, ef, born_f, born_m = (st[k] for k in ("m", "f", "em", "ef", "born_f", "born_m"))
        log(f"resumed state from {state_in}: cells [{i0},{i1})")
    for i in reversed(range(i0, i1)):
        a_i, b_i = bounds[i], bounds[i + 1]
        tau = float(b_i - a_i)
        c = (a_i + b_i) / 2
        tau_cells[i] = tau
        t0, t1, coef = piece_at(pieces, c)
        xs = piece_taylor(coef, t0, c)
        cf = float(c)
        sw = model.switch_series(cf)
        Z, s_series = model.kernel_series(xs, sw, nsel_all, model.p, model.carrier)      # (K,N,P)
        E = model.meter_phase_series(cf, nsel_all)                                      # (K,N)
        Zk = [Z[k] for k in range(ORDER + 1)]
        Ek = [E[k] for k in range(ORDER + 1)]
        # rigorous norm of G at the midpoint
        J = real_kernel(Zk[0])
        sig_rig, sig_float = rigorous_sigma_max_wide(J)
        Gnorm[i], Gnorm_float[i] = g * sig_rig, g * sig_float
        # --- W0 at the midpoint, W1 = G0 W0, W2 = G0 W1 / 2
        m0, f0 = step_exact(g, Zk[0], Ek[0], m, f, tau / 2)
        m1, f1 = apply_coeff(g, Zk, Ek, 0, m0, f0)
        m2, f2 = apply_coeff(g, Zk, Ek, 0, m1, f1)
        m2, f2 = m2 / 2, f2 / 2
        W = [(m0, f0), (m1, f1), (m2, f2)]
        # --- leading local error from the exact polynomial pieces:
        # r(v) = sum_{k>=1} (-v)^k a_k * (W0 + v W1 + v^2 W2); L = int r dv + int Q(v) r(v) dv
        half = tau / 2

        def mom(n):      # int_{-half}^{half} v^n dv
            return 0.0 if n % 2 else 2 * half ** (n + 1) / (n + 1)

        Pm = {}          # monomial coefficient vectors of r(v): power -> (m,f)
        absP = 0.0
        for k in range(1, ORDER + 1):
            for j in range(3):
                dm, df = apply_coeff(g, Zk, Ek, k, W[j][0], W[j][1])
                sgn = (-1) ** k
                key = k + j
                pm, pf = Pm.get(key, (0, 0))
                Pm[key] = (pm + sgn * dm, pf + sgn * df)
        rm = sum(Pm[q][0] * mom(q) for q in Pm)
        rf = sum(Pm[q][1] * mom(q) for q in Pm)
        # T2 = sum_k (-1)^k/(k+1) a_k [ half^{k+1} int r - int v^{k+1} r ]
        T2m, T2f = 0, 0
        for k in range(ORDER + 1):
            vm = sum(Pm[q][0] * (half ** (k + 1) * mom(q) - mom(q + k + 1)) for q in Pm)
            vf = sum(Pm[q][1] * (half ** (k + 1) * mom(q) - mom(q + k + 1)) for q in Pm)
            dm, df = apply_coeff(g, Zk, Ek, k, vm, vf)
            T2m = T2m + (-1) ** k / (k + 1) * dm
            T2f = T2f + (-1) ** k / (k + 1) * df
        Lm, Lf = rm + T2m, rf + T2f
        lead_norm[i] = rows_norm(Lm, Lf)
        # abs aggregate for the float slack (entrywise |a_k| |W_j| products)
        aW = np.zeros(R)
        for k in range(1, ORDER + 1):
            Bk = sum(np.abs(Ek[j])[:, None] * np.abs(Zk[k - j]) for j in range(k + 1))
            for j in range(3):
                am, af = apply_abs(g, Bk, np.abs(W[j][0]), np.abs(W[j][1]))
                aW += rows_norm(am, af) * mom(k + j) * (1 + tau * Gnorm[i] * 2)
        lead_abs[i] = aW
        # --- remainders. Entrywise Cauchy radius R_np = min(R_edge, 4/theta'), theta' = p s + E_n
        z0 = (cf - model.center) / hw
        A = 1 - z0**2
        R_edge = hw * A / (4 * abs(z0) + 2) * 0.9
        theta = model.p[None, :] * xs[1] + model.E[:, None]
        Rnp = np.minimum(R_edge, 4 / theta)
        Mnp, ok = model.cauchy_majorant(cf, xs, Rnp, nsel_all, model.p, model.carrier)
        ratio = half / Rnp
        if not ok or np.any(ratio >= 0.9):
            # fallback: first-order bound on the whole cell with the entrywise Cauchy majorant at R = tau
            fail_cells.append(i)
            Rf = np.full_like(Rnp, tau)
            Mf, okf = model.cauchy_majorant(cf, xs, Rf, nsel_all, model.p, model.carrier)
            am, af = apply_abs(1.0, Mf * 2, np.abs(m0) + half * np.abs(m1) + half**2 * np.abs(m2),
                               np.abs(f0) + half * np.abs(f1))
            rem_norm[i] = tau * rows_norm(am, af) * 4
            lead_norm[i] = 0.0
            em, ef = step_exact(g, Zk[0], Ek[0], em, ef, tau)
            m, f = step_exact(g, Zk[0], Ek[0], m, f, tau)
            row_norm_hist[i] = rows_norm(m, f)
            Lop[i] = 4 * tau * np.sqrt((Mf**2).sum()) * 2
            Gnorm_sup[i] = Gnorm[i] * 2
            continue
        # entrywise tail bound integrated in v: int_{-half}^{half} M (|v|/R)^4/(1-|v|/R) dv <= 2 M half^5/(5 R^4 (1-half/R))
        tail_int = 2 * Mnp * half**5 / (5 * Rnp**4 * (1 - ratio))                  # int |R_4(v)| dv entrywise
        tail_sup = Mnp * ratio**4 / (1 - ratio)                                     # sup_cell |R_4|
        wm_max = np.abs(m0) + half * np.abs(m1) + half**2 * np.abs(m2)
        wf_max = np.abs(f0) + half * np.abs(f1)
        am, af = apply_abs(1.0, tail_int, wm_max, wf_max)
        rem_r = rows_norm(am, af)                                                   # tail of int r dv
        # |G(v) - a0| entrywise bound integrated: sum_k |a_k| int |v|^k + tail
        Bk_list = [sum(np.abs(Ek[j])[:, None] * np.abs(Zk[k - j]) for j in range(k + 1)) for k in range(ORDER + 1)]
        int_absv = [2 * half ** (k + 1) / (k + 1) for k in range(ORDER + 2)]
        dG_int = sum(Bk_list[k] * int_absv[k] for k in range(1, ORDER + 1)) + tail_int
        am, af = apply_abs(1.0, dG_int, wm_max, wf_max)
        int_r = rows_norm(am, af)                                                   # int ||r|| dv (bound)
        # sup over the cell of ||G||: midpoint rigorous + Frobenius of entrywise variation (sqrt 2 for real form)
        dG_sup = sum(Bk_list[k] * half**k for k in range(1, ORDER + 1)) + tail_sup
        Gsup = Gnorm[i] + g * np.sqrt(2) * np.sqrt((dG_sup**2).sum())
        Gnorm_sup[i] = Gsup
        a_cell = tau * Gsup
        # T2 remainder: Q tail * r  +  Q * r tail  (bounded), rho_i = a^2/2 e^a int||r||
        Qtail = 2 * np.sqrt((tail_int**2).sum())                                     # op bound of int |R_4| dv
        rem_T2 = Qtail * int_r + a_cell * rem_r
        rho = a_cell**2 / 2 * np.exp(a_cell) * int_r
        rem_norm[i] = rem_r + rem_T2 + rho
        # --- knot cell correction: actual piece differs from the continued piece beyond the knot
        knots_in = [t0k for t0k, _, _ in pieces if a_i < t0k < b_i]
        if knots_in:
            tk = knots_in[0]
            left = next(cc for tt0, tt1, cc in pieces if tt1 == tk)
            right = next(cc for tt0, tt1, cc in pieces if tt0 == tk)
            # x'' and x''' of each piece at the knot
            xl = piece_taylor(left, next(tt0 for tt0, tt1, _ in pieces if tt1 == tk), tk)
            xr = piece_taylor(right, tk, tk)
            d2 = abs(2 * xr[2] - 2 * xl[2])
            d3 = abs(6 * xr[3] - 6 * xl[3])
            ds = tau * d2 + tau**2 * d3 / 2
            dx = tau**2 * d2 / 2 + tau**3 * d3 / 6
            # |dZ/ds| <= g sw carrier (|mask| + s |dmask/ds|); |dmask/ds| <= 6 kappa * min(1,1/|y|)^5 * min(1/2, 2/|y|)
            sw0 = sw[0]
            dmask = np.zeros((N, P))
            maskabs = np.zeros((N, P))
            for sign in (+1, -1):
                q = model.p[None, :] + sign * model.k[:, None]
                kap = APERTURE * np.abs(q) / 6
                y = kap * xs[1]
                sb = np.minimum(1.0, 1 / np.maximum(np.abs(y), 1e-300))
                maskabs += model.norm_all[:N, None] * sb**6
                dmask += model.norm_all[:N, None] * 6 * kap * sb**5 * np.minimum(0.5, 2 / np.maximum(np.abs(y), 1e-300))
            dZ_ds = g * sw0 * model.carrier[None, :] * (maskabs + xs[1] * dmask)
            dZ = dZ_ds * ds + np.abs(Zk[0]) * model.p[None, :] * dx
            am, af = apply_abs(1.0, dZ, wm_max, wf_max)
            knot_norm[i] = tau * rows_norm(am, af) * (1 + a_cell)
        # --- operator-level local error bound (unweighted), third order with nilpotency a0^3 = 0
        nk = [g * np.sqrt((Bk**2).sum()) for Bk in Bk_list]          # ||a_k|| <= g ||B_k||_F
        nk[0] = Gnorm[i]
        n0 = nk[0]
        # ||int r^op dv|| <= sum_{k>=1, j<=2, k+j even} ||a_k|| n0^j/j! mom(k+j)  + tail
        op_r = sum(nk[k] * n0**j / (1, 1, 2)[j] * mom(k + j) for k in range(1, ORDER + 1) for j in range(3))
        op_r += Qtail * (1 + a_cell + a_cell**2 / 2)
        # ||T2^op|| <= sum_{k,k'>=1,j} ||a_k|| ||a_k'|| n0^j/j! |int [(half^{k+1}-v^{k+1})/(k+1)] v^{k'+j} dv| + tails
        op_T2 = 0.0
        for k in range(ORDER + 1):
            for kp in range(1, ORDER + 1):
                for j in range(3):
                    val = abs(half ** (k + 1) * mom(kp + j) - mom(kp + j + k + 1)) / (k + 1)
                    op_T2 += nk[k] * nk[kp] * n0**j / (1, 1, 2)[j] * val
        int_dG_op = sum(nk[k] * int_absv[k] for k in range(1, ORDER + 1)) + Qtail
        op_T2 += Qtail * int_dG_op + a_cell * Qtail * (1 + a_cell)
        op_rho = a_cell**2 / 2 * np.exp(a_cell) * int_dG_op * (1 + a_cell)
        Lop[i] = op_r + op_T2 + op_rho
        Lop_parts[i] = (op_r - Qtail * (1 + a_cell + a_cell**2 / 2), op_T2, op_rho, Qtail, nk[1], nk[2])
        # --- tails (measured): forcing into omitted field band and omitted meter modes
        if do_tails:
            Zx = model.kernel_value(xs, sw[0], nsel_all, model.p_ext, model.carrier_ext)
            send = (np.conj(m0) * Ek[0][None]).imag
            ff = g * ((send @ Zx.real) + 1j * (send @ Zx.imag))
            Zm = model.kernel_value(xs, sw[0], model.n_ext, model.p, model.carrier)
            Em = model.meter_phase_value(cf, model.n_ext)
            fm = g * receive_of(f0, Zm) * Em[None]
            forcing_f[i] = np.sqrt((np.abs(ff) ** 2).sum(axis=1))
            forcing_m[i] = np.sqrt((np.abs(fm) ** 2).sum(axis=1))
            born_f += tau * ff
            born_m += tau * fm
        meter_frac_hist[i] = np.sqrt((np.abs(m0) ** 2).sum(axis=1)) / rows_norm(m0, f0)
        # --- advance accumulator and rows
        em, ef = step_exact(g, Zk[0], Ek[0], em, ef, tau)
        em, ef = em + Lm, ef + Lf
        m, f = step_exact(g, Zk[0], Ek[0], m, f, tau)
        row_norm_hist[i] = rows_norm(m, f)
        if i % 256 == 0:
            log(f"  cell {i} t={time.time() - t_start:.0f}s |G|={Gnorm[i]:.2f} lead={lead_norm[i].max():.3e} rem={rem_norm[i].max():.3e}")
    final_rows = np.column_stack([np.stack([m.real, m.imag], axis=2).reshape(R, -1),
                                  np.stack([f.real, f.imag], axis=2).reshape(R, -1)])
    err_vec_norm = rows_norm(em, ef)
    if state_out is not None:
        np.savez_compressed(state_out, m=m, f=f, em=em, ef=ef, born_f=born_f, born_m=born_m)
    sl = slice(i0, i1)
    tau_cells, lead_norm, rem_norm, knot_norm, lead_abs, Lop = (a[sl] for a in (tau_cells, lead_norm, rem_norm, knot_norm, lead_abs, Lop))
    Gnorm, Gnorm_sup, Gnorm_float, forcing_f, forcing_m, meter_frac_hist = (
        a[sl] for a in (Gnorm, Gnorm_sup, Gnorm_float, forcing_f, forcing_m, meter_frac_hist))
    res = dict(
        cells=ncell, cell_range=[i0, i1], knot_aligned=knot_aligned,
        tau_max=float(tau_cells.max()), tau_min=float(tau_cells.min()),
        fallback_cells=len(fail_cells),
        A0_rigorous=float((Gnorm * tau_cells).sum()), A0_sup=float((Gnorm_sup * tau_cells).sum()),
        A0_float=float((Gnorm_float * tau_cells).sum()),
        Gnorm_max=float(Gnorm.max()), Gnorm_max_float=float(Gnorm_float.max()),
        sum_Lop=float(Lop.sum()), Lop_max=float(Lop.max()),
        accumulated_leading_error_norm=err_vec_norm.tolist(),
        sum_leading_norms=lead_norm.sum(axis=0).tolist(),
        sum_remainder_norms=rem_norm.sum(axis=0).tolist(),
        sum_knot_norms=knot_norm.sum(axis=0).tolist(),
        sum_lead_abs=lead_abs.sum(axis=0).tolist(),
        start_row_norm=start_norm.tolist(), final_row_norm=rows_norm(m, f).tolist(),
        max_meter_fraction=meter_frac_hist.max(axis=0).tolist(),
        per_cell=dict(Gnorm=Gnorm.tolist(), Gnorm_sup=Gnorm_sup.tolist(), tau=tau_cells.tolist(),
                      lead_norm_max=lead_norm.max(axis=1).tolist(), rem_norm_max=rem_norm.max(axis=1).tolist(),
                      knot_norm_max=knot_norm.max(axis=1).tolist(), Lop=Lop.tolist(),
                      Lop_parts_sum=Lop_parts[sl].sum(axis=0).tolist(), Lop_parts_max=Lop_parts[sl].max(axis=0).tolist()),
    )
    if do_tails:
        res["tails_measured"] = dict(
            field_band=[float(model.p_ext[0] - model.dp / 2), float(model.p_ext[-1] + model.dp / 2)],
            meter_modes=[int(model.n_ext[0]), int(model.n_ext[-1])],
            integrated_forcing_field=(forcing_f * tau_cells[:, None]).sum(axis=0).tolist(),
            integrated_forcing_meter=(forcing_m * tau_cells[:, None]).sum(axis=0).tolist(),
            born_amplitude_field=np.sqrt((np.abs(born_f) ** 2).sum(axis=1)).tolist(),
            born_amplitude_meter=np.sqrt((np.abs(born_m) ** 2).sum(axis=1)).tolist(),
        )
    rows_out = dict(final_rows=final_rows, error_m=em, error_f=ef, m=m, f=f)
    if do_image and i0 == 0:
        res["image_sum"] = image_sum_alias(model, f, ports, log)
        res["image_sum"]["selftest_bare_template"] = image_sum_selftest(model, log)
    return res, rows_out


# ----------------------------------------------------------------------------- image-sum alias

def dirichlet_eta(s, terms=200000):
    k = np.arange(1, terms + 1, dtype=float)
    partial = ((-1.0) ** (k + 1) / k**s).sum()
    return partial, 1.0 / (terms + 1) ** s          # alternating series: error below next term


def alias_from_moments(Fz, weights, z, zc, L, J=30):
    """Q_h(F) - Q(F) = (1/pi) sum_{j even} (j+1) eta(j+2) L^{-(j+2)} iint F F' (z-z')^j, F supported in |z-zc| <= T/2.

    Uses the alternating Poisson images of the current kernel k(u) = -1/(pi u^2) expanded about u = mL.
    Returns the value, a rigorous truncation bound of the series, int F and ||F||_1."""
    mu = np.array([(weights * Fz * (z - zc) ** a).sum() for a in range(J + 1)])
    total, bound = 0.0, 0.0
    for j in range(0, J + 1, 2):
        mom2 = sum((-1) ** (j - a) * comb(j, a) * mu[a] * mu[j - a] for a in range(j + 1))
        eta, eta_err = dirichlet_eta(j + 2)
        total += (j + 1) * eta / L ** (j + 2) * mom2 / pi
        bound += (j + 1) * eta_err / L ** (j + 2) * abs(mom2) / pi
    F1 = float((weights * np.abs(Fz)).sum())
    T = 2 * float(np.max(np.abs(z - zc)))
    geo = (T / L) ** (J + 2)
    bound += F1**2 / pi * (J + 3) / L**2 * geo / (1 - T / L) ** 2
    return float(total), float(bound), float(mu[0]), F1


def image_sum_alias(model, f, ports, log=print):
    """Alias of the vacuum Gram for the dressed field smears of the pulled-back rows (6400-band reconstruction)."""
    from scipy.special import roots_legendre
    h = model.dp
    L = 2 * pi / h
    out = []
    zz, ww = roots_legendre(1200)
    for i, port in enumerate(ports):
        rec = dict(port=port["index"], role=port["role"])
        for r, lab in ((2 * i, "q"), (2 * i + 1, "p")):
            Fhat = f[r] / (1j * model.carrier)                 # Fhat(p_j) = int F e^{i p z} dz
            Qh = float((h * model.p * np.abs(Fhat) ** 2).sum() / (2 * pi))
            zc, halfT = 0.2445, 0.0275                          # I = [0.217, 0.272] (support hull, CHECKED)
            z = zc + halfT * zz
            weights = ww * halfT
            # F(z) = (h/2pi) 2 Re sum_j Fhat_j e^{-i p_j z} on I (alternating periodization; images >= L-T away)
            Fz = (h / (2 * pi)) * 2 * (Fhat[None, :] * np.exp(-1j * np.outer(z, model.p))).sum(axis=1).real
            total, bound, F0, F1 = alias_from_moments(Fz, weights, z, zc, L)
            rec[lab] = dict(Q_h=Qh, alias=total, relative_alias=total / Qh, series_truncation_error=bound,
                            F_integral=F0, F_L1=F1, support_check_edge=float(abs(Fz[0]) + abs(Fz[-1])),
                            F_max=float(np.abs(Fz).max()))
        out.append(rec)
        log(f"  image sum port {port['index']}: rel alias q={rec['q']['relative_alias']:.3e} p={rec['p']['relative_alias']:.3e}")
    return dict(L=L, eta_bound=float(8 * 0.055**2 / (pi**2 * (L - 0.055) ** 2)), ports=out)


def image_sum_selftest(model, log=print):
    """Check the image-sum identity on a bare template F = bump * cos(3 pi u) (window 0.2475/0.024)."""
    from scipy.special import roots_legendre
    h = model.dp
    L = 2 * pi / h
    zc, hw = 0.2475, 0.024
    zz, ww = roots_legendre(1200)
    z = zc + hw * zz
    weights = ww * hw
    Fz = bump(zz) * np.cos(3 * pi * zz)
    # Gram on the complete midpoint lattice (p_j = (j+1/2) h up to 30000, beyond which Fhat is negligible)
    plat = (np.arange(int(30000 / h)) + 0.5) * h
    Fhat_lat = np.concatenate([(weights * Fz) @ np.exp(1j * np.outer(z, plat[b:b + 4000]))
                               for b in range(0, len(plat), 4000)])
    Qh = float((h * plat * np.abs(Fhat_lat) ** 2).sum() / (2 * pi))
    # continuum Gram by dense quadrature in p (Fhat decays super-polynomially; tail below 1e-30 past p = 30000)
    pgrid = np.linspace(0, 30000, 120001)
    Fhat = np.concatenate([(weights * Fz) @ np.exp(1j * np.outer(z, pgrid[b:b + 4000]))
                           for b in range(0, len(pgrid), 4000)])
    Q = float(np.trapezoid(pgrid * np.abs(Fhat) ** 2, pgrid) / (2 * pi))
    total, bound, F0, F1 = alias_from_moments(Fz, weights, z, zc, L)
    rec = dict(Q_h=Qh, Q=Q, Q_h_minus_Q=Qh - Q, image_sum=total, truncation_bound=bound,
               relative_agreement=float(abs(Qh - Q - total) / abs(Qh - Q)), F_integral=F0, F_L1=F1,
               paper_bound_eta_times_Q=float(8 * (2 * hw) ** 2 / (pi**2 * (L - 2 * hw) ** 2) * Q))
    log(f"  image selftest: Qh-Q={Qh - Q:.6e} image={total:.6e} agreement={rec['relative_agreement']:.2e}")
    return rec


# ----------------------------------------------------------------------------- stage prop

def propagator_norm(model, pieces, out, checkpoints=108, exact_checkpoints=12, log=print):
    """Rigorous bounds on ||Phi~(t_start, a_i)|| for every cell via the symplectic inverse product."""
    g, hw = model.g, model.hw
    lo, hi = model.center_exact - Fraction(hw), model.center_exact + Fraction(hw)
    steps = model.steps
    bounds = [lo + (hi - lo) * Fraction(j, steps) for j in range(steps + 1)]
    N, P = model.count, model.modes
    dim = 2 * N + 2 * P
    # M rows = vectors; start with identity; M <- S_j^{-1} M for j ascending gives Phi~(a_i, t_start)
    Mm = np.zeros((dim, N), dtype=complex)
    Mf = np.zeros((dim, P), dtype=complex)
    Mm[np.arange(N), np.arange(N)] = 1.0
    Mm[N + np.arange(N), np.arange(N)] = 1j
    Mf[2 * N + np.arange(P), np.arange(P)] = 1.0
    Mf[2 * N + P + np.arange(P), np.arange(P)] = 1j
    Gn = np.zeros(steps)
    step_norm_bound = np.zeros(steps)
    ck_bounds, ck_float, ck_index, ck_exact = [], [], [], []
    every = max(1, steps // checkpoints)
    t_start = time.time()

    def gram_bound(exact=False):
        A = np.concatenate([Mm.real, Mm.imag, Mf.real, Mf.imag], axis=1)      # (dim, dim) real
        B = A @ A.T
        absA = np.abs(A)
        err_rows = gamma_n(dim) * absA.sum(axis=1).max() * absA.sum(axis=0).max()   # bounds every row sum of |fl(B)-B|
        absB = np.abs(B)
        # weighted Gershgorin: lambda_max(B) <= lambda_max(|B|) <= max_i (|B| w)_i / w_i for any w > 0
        w = absB.sum(axis=1)
        for _ in range(40):
            w = absB @ w
            w /= w.max()
            w = np.maximum(w, 1e-6)
        lam_w = float(np.max((absB @ w + err_rows * w.sum()) / w))
        lam_up = min(float(np.max(absB.sum(axis=1)) + err_rows), lam_w)
        # cheap float evidence: power iteration for sigma_max
        v = np.random.default_rng(109).standard_normal(dim)
        for _ in range(30):
            v = A.T @ (A @ v)
            v /= np.linalg.norm(v)
        sig = float(np.linalg.norm(A @ v))
        if exact:
            # similarity Gershgorin: lambda_max(B) <= Gershgorin(Q^T B Q) / lambda_min(Q^T Q), Q from a float eigh
            lam, Q = np.linalg.eigh(B)
            M = Q.T @ B @ Q
            absQ = np.abs(Q)
            errM = (2 * gamma_n(dim)) * (absQ.T @ (absB + err_rows) @ absQ) + err_rows * (absQ.T @ absQ)
            gersh = np.max(np.diag(M) + (np.abs(M) - np.diag(np.diag(M))).sum(axis=1) + errM.sum(axis=1))
            dev = np.abs(Q.T @ Q - np.eye(dim)).sum(axis=1).max() + gamma_n(dim) * (absQ.T @ absQ).sum(axis=1).max()
            lam_sim = gersh / (1 - dev)
            lam_up = min(lam_up, float(lam_sim))
        return np.sqrt(lam_up), sig

    for j in range(steps):
        a_j, b_j = bounds[j], bounds[j + 1]
        tau = float(b_j - a_j)
        c = (a_j + b_j) / 2
        t0, t1, coef = piece_at(pieces, c)
        xs = piece_taylor(coef, t0, c)
        cf = float(c)
        sw0 = model.switch_series(cf)[0]
        Z = [model.kernel_value(xs, sw0, model.n, model.p, model.carrier)]
        E = [model.meter_phase_value(cf, model.n)]
        sig_rig, _ = rigorous_sigma_max_wide(real_kernel(Z[0]))
        Gn[j] = g * sig_rig
        step_norm_bound[j] = 1 + tau * Gn[j] + (tau * Gn[j]) ** 2 / 2
        if j % every == 0:
            exact = (len(ck_index) % max(1, checkpoints // exact_checkpoints)) == 0
            up, sig = gram_bound(exact=exact)
            ck_bounds.append(up)
            ck_float.append(sig)
            ck_index.append(j)
            if exact:
                ck_exact.append(j)
            if len(ck_index) % 12 == 1 or exact:
                log(f"  checkpoint j={j} bound={up:.4f} float={sig:.4f} exact={exact} t={time.time() - t_start:.0f}s")
        Mm, Mf = step_exact(g, Z[0], E[0], Mm, Mf, -tau)      # inverse step
    up, sig = gram_bound(exact=True)
    ck_exact.append(steps)
    ck_bounds.append(up)
    ck_float.append(sig)
    ck_index.append(steps)
    # per-cell bound: ||Phi~(t_start, a_i)|| <= bound(ck <= i) * prod_{ck <= j < i} step_norm_bound[j]
    float_inflation = 1 + steps * (gamma_n(dim) * 20)
    per_cell = np.zeros(steps + 1)
    ck_pos = 0
    for i in range(steps + 1):
        while ck_pos + 1 < len(ck_index) and ck_index[ck_pos + 1] <= i:
            ck_pos += 1
        prod = float(np.prod(step_norm_bound[ck_index[ck_pos]:i]))
        per_cell[i] = ck_bounds[ck_pos] * prod * float_inflation
    return dict(checkpoints=len(ck_index), checkpoint_index=ck_index, exact_checkpoint_index=ck_exact,
                checkpoint_gershgorin_bound=ck_bounds,
                checkpoint_float_sigma_max=ck_float, sup_bound=float(per_cell.max()),
                sup_float=float(max(ck_float)), per_cell_bound=per_cell.tolist(),
                Gnorm=Gn.tolist(), A0_rigorous=float((Gn * (0.3 / steps)).sum()),
                float_inflation=float(float_inflation))


# ----------------------------------------------------------------------------- stage knot (signed scores)

def signed_scores(model, pieces, archive, chosen, out, log=print, which=None):
    """Signed score of the frozen 4800 mixture under uniform and knot-aligned stepping, 2048 and ~4096."""
    sys.path.insert(0, str(HERE / "replay_modules"))
    from btz_outgoing_field_recovery import canonical_port, mix_bell, receiver_summary, BELL_BASIS  # noqa
    from btz_bell_rate_radius import audit_channel  # noqa
    from math import log2
    mixer = np.array(next(r for r in archive["fixed_postprocessing_calibrations"] if r["cutoff"] == 4800)["pauli_weights"])
    ports = [p for p in active_ports(archive, model.p, model.dp, include_witness=False)]
    results = {}
    for label, aligned, steps in (("uniform_2048", False, 2048), ("knot_aligned_2048", True, 2048),
                                  ("uniform_4096", False, 4096), ("knot_aligned_4096", True, 4096)):
        if which and label not in which:
            continue
        log(f"signed score {label}")
        res, rows = certify(model, pieces, ports, out, knot_aligned=aligned, steps=steps,
                            do_tails=False, do_image=False, log=lambda *a: None)
        bank = []
        R = rows["final_rows"]
        wave = None
        for j, port in enumerate(ports):
            sel = R[2 * j:2 * j + 2]
            field = sel[:, 2 * model.count:]
            # input packet projection ("mapped") as in collar_rows
            if wave is None:
                from affine_detector import affine_packet
                w = np.sqrt(model.dp) * affine_packet(model.p)
                w /= np.linalg.norm(w)
                input_mode = np.stack((np.column_stack((w.real, -w.imag)), np.column_stack((w.imag, w.real))), axis=1)
            fq, fp = field[:, ::2], field[:, 1::2]
            mapped = np.einsum("rnm,nmk->rk", np.stack([fq, fp], axis=2), input_mode)
            port_channel, _, _, _ = canonical_port(sel, mapped, np.eye(2), np.array([[0, 1.0], [-1.0, 0]]), squeeze=np.eye(2))
            bank.append(port_channel)
        weights = mixer[np.array([p["index"] for p in ports])]
        channel = receiver_summary(mix_bell(bank, weights), np.array([model.center]))
        audit = audit_channel(channel)
        wts = audit["subnormalized_bell_weights"]
        signed = -1 + log2(19 / 5) * wts[0] - log2(15) * sum(wts[1:])
        results[label] = dict(cells=res["cells"], signed_lower_bound_bits=float(signed), receipt=float(sum(wts)),
                              bell_overlap=float(wts[0]), accumulated_leading_error_norm=res["accumulated_leading_error_norm"],
                              sum_knot_norms=res["sum_knot_norms"], sum_leading_norms=res["sum_leading_norms"])
        log(f"  {label}: signed {signed:.12f} receipt {sum(wts):.12f} cells {res['cells']}")
    return results


# ----------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", choices=("smoke", "cert", "prop", "knot"), default="cert")
    ap.add_argument("--results", type=Path, default=HERE / "results")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--checkpoints", type=int, default=108)
    ap.add_argument("--prereg-sha256", default=None)
    ap.add_argument("--steps", type=int, default=2048)
    ap.add_argument("--cells-from", type=int, default=None)
    ap.add_argument("--cells-to", type=int, default=None)
    ap.add_argument("--state-in", type=Path, default=None)
    ap.add_argument("--state-out", type=Path, default=None)
    ap.add_argument("--no-tails", action="store_true")
    ap.add_argument("--which", nargs="*", default=None, help="knot stage: subset of the four score labels")
    args = ap.parse_args()
    t0 = time.time()
    results = args.results
    path, chosen, archive = load_archive(results)
    pieces = hermite_pieces(path, chosen)
    custody = dict(host=socket.gethostname(), platform=platform.platform(), python=sys.version.split()[0],
                   numpy=np.__version__, backend="numpy/OpenBLAS CPU", dtype="float64/complex128",
                   source_sha256=sha(__file__),
                   inputs_sha256={n: sha(results / n) for n in ("btz-quantum-absorbing-ring.json", "btz-outgoing-field-recovery.json")}
                   | {"btz-affine-oscillator-design/job-5def8201dd70/report.json":
                      sha(results / "btz-affine-oscillator-design/job-5def8201dd70/report.json")},
                   prereg_sha256=args.prereg_sha256, started=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
    log = lambda *a: print(*a, flush=True)
    cell_range = None if args.cells_from is None else (args.cells_from, args.cells_to)
    if args.stage == "smoke":
        model = Model(chosen, modes=96, bandwidth=400, count=5, steps=64, ext_field_factor=2, ext_meter=4)
        # consistency: order-0 series coefficient equals the plain kernel
        c = model.center + 0.01
        t0p, _, coef = piece_at(pieces, Fraction(c))
        xs = piece_taylor(coef, t0p, Fraction(c))
        Zs, _ = model.kernel_series(xs, model.switch_series(c), model.n, model.p, model.carrier)
        Zv = model.kernel_value(xs, model.switch_series(c)[0], model.n, model.p, model.carrier)
        kernel_check = float(np.abs(Zs[0] - Zv).max() / np.abs(Zv).max())
        ports = active_ports(archive, model.p, model.dp)
        res, rows = certify(model, pieces, ports, args.out, log=log)
        prop = propagator_norm(model, pieces, args.out, checkpoints=8, log=log)
        payload = dict(stage="smoke", custody=custody, kernel_series_vs_value=kernel_check, certificate=res, propagator=prop)
    elif args.stage == "cert":
        model = Model(chosen, steps=args.steps)
        ports = active_ports(archive, model.p, model.dp)
        res, rows = certify(model, pieces, ports, args.out, log=log, cell_range=cell_range,
                            state_in=args.state_in, state_out=args.state_out, do_tails=not args.no_tails)
        res["ports"] = [{k: v for k, v in p.items() if k != "rows"} for p in ports]
        payload = dict(stage="cert", custody=custody, certificate=res)
    elif args.stage == "prop":
        model = Model(chosen, steps=args.steps)
        prop = propagator_norm(model, pieces, args.out, checkpoints=args.checkpoints, log=log)
        payload = dict(stage="prop", custody=custody, propagator=prop)
    else:
        model = Model(chosen)
        scores = signed_scores(model, pieces, archive, chosen, args.out, log=log, which=args.which)
        payload = dict(stage="knot", custody=custody, signed_scores=scores)
    payload["elapsed_s"] = time.time() - t0
    text = json.dumps(payload, allow_nan=False)
    args.out.write_text(text + "\n")
    log(f"wrote {args.out} in {payload['elapsed_s']:.0f}s")
    log("RESULT_JSON " + text)


if __name__ == "__main__":
    main()
