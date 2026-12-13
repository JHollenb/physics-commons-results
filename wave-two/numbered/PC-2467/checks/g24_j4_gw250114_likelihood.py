"""Fit the signed J^4 coupling to GW250114 with the finite-spin even 220 response."""

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.interpolate import CubicSpline

ARCHIVE = Path(__file__).resolve().parents[1]/'results'/'2026-12-01-finite-spin'/'code'
sys.path.insert(0, str(ARCHIVE))
import rd250114 as event

R = event.R


def coupling_curve(paths):
    rows = []
    for path in paths:
        panel = json.loads(path.read_text())
        rows.append((panel["settings"]["spin"], complex(*panel["parities"]["1"]["J4"]["shift"])))
    rows.sort()
    spins = np.array([row[0] for row in rows])
    if len(spins) < 3 or np.any(np.diff(spins) <= 0):
        raise ValueError("Use at least three distinct and ordered finite-spin panels")
    coefficients = np.array([row[1] for row in rows])
    return spins, coefficients, CubicSpline(spins, coefficients)


def log_evidence_ratio(grid, lp):
    ref = lp[len(grid)//2]
    maximum = lp.max()
    return float(maximum-ref+np.log(np.trapezoid(np.exp(lp-maximum), grid)/(grid[-1]-grid[0])))


def signed_summary(grid, lp, reference_length):
    stats = R.posterior_stats(grid, lp)
    return {
        **stats, "Q90_km": reference_length*stats["abs_upper90"]**(1/14),
        "ln_evidence_ratio_vs_GR": log_evidence_ratio(grid, lp),
        "js_vs_uniform_nats": R.js_vs_uniform(grid, lp),
        "log_likelihood_relative_to_GR": (lp-lp[len(grid)//2]).tolist(),
    }


def run(args):
    import ringdown as rd

    spin_anchors, response_anchors, curve = coupling_curve(args.panels)
    permuted_mass, _, mass_src, summary, original = event.imr(100000, args.seed)
    mass_det = original["final_mass"] if "final_mass" in original else mass_src*(1+original["redshift"])
    spin = original["final_spin"]
    mass_det_ref, mass_src_ref, spin_ref = map(float, (np.median(mass_det), np.median(mass_src), np.median(spin)))
    c_ref = complex(curve(spin_ref).item())
    # Preserve the archived selections at 24 draws, with the matching
    # source-frame masses kept alongside the detector masses.
    order = np.random.default_rng(args.seed).choice(len(mass_det), size=len(permuted_mass), replace=False)
    choice = np.random.default_rng(args.seed+1).choice(len(order), size=args.draws, replace=False)
    indices = order[choice]
    masses, spins = mass_det[indices], spin[indices]
    dimensionless = curve(spins)*(mass_src_ref/mass_src[indices])**14
    length = mass_src_ref*event.G_KM_PER_MSUN
    grid = np.linspace(-args.lmax/abs(c_ref), args.lmax/abs(c_ref), args.n_grid)
    f220, g220 = R.kerr(rd, '220', spins, masses)
    f_ref, g_ref = map(float, R.kerr(rd, '220', spin_ref, mass_det_ref))
    det_time = masses*event.T_MSUN
    max_likelihood = summary["maxL"]
    result = {
        "scope": "First-order mirror-even J4 220; archived GR full-signal remnant and finite time windows.",
        "coupling_grid_lambda_over_median_source_mass_to_14": grid.tolist(),
        "prior_abs_upper90_km": length*(.9*grid[-1])**(1/14),
        "reference": {"spin": spin_ref, "mass_src_msun": mass_src_ref, "mass_det_msun": mass_det_ref,
                      "GM_src_km": length, "c220": [c_ref.real, c_ref.imag]},
        "response_anchors": [[s, c.real, c.imag] for s, c in zip(spin_anchors, response_anchors)],
        "spin_interpolation": "CubicSpline, complex response fitted once and evaluated at every remnant draw",
        "draws": {
            "indices": indices.tolist(), "spin": spins.tolist(),
            "outside_anchor_range": int(np.sum((spins < spin_anchors[0]) | (spins > spin_anchors[-1]))),
            "mass_det_msun": masses.tolist(), "mass_src_msun": mass_src[indices].tolist(),
            "scaled_c220": [[c.real, c.imag] for c in dimensionless],
        },
        "on_source": {},
    }

    for t0_m in args.starts:
        # Match the archived 6M window and its Kerr overtone treatment.
        extra = ['221'] if t0_m == 6 else []
        n_modes = 1+len(extra)
        fit, t0 = event.build_fit(rd, ['220']+extra, args.tpeak, t0_m, args.nsamp, mass_det_ref,
                                  max_likelihood['ra'], max_likelihood['dec'], summary['psi_median'], args.slice)
        wd = R.Whitened(fit)
        agrid = R.agrid_k(args.amax, args.amplitude_points, n_modes)
        observations = [wd.yw]
        observation_norms = np.array([sum(float(y@y) for y in wd.yw)])
        shifts = grid[None, :]*dimensionless[:, None]/det_time[:, None]
        extra_blocks = [R.kerr(rd, mode_name, spins, masses) for mode_name in extra]
        rows = np.empty_like(shifts.real)
        for k, row in enumerate(shifts):
            extras = [wd.block(f[k], g[k]) for f, g in extra_blocks]
            for i, shift in enumerate(row):
                mode = wd.block(f220[k]+shift.real/(2*np.pi), g220[k]-shift.imag)
                rows[k, i] = event.loglik(wd, [mode]+extras, observations, observation_norms, agrid, n_modes)[0]
        lp = R.lse_mean(rows, axis=0)
        result["on_source"][str(t0_m)] = {
            **signed_summary(grid, lp, length), "t0_geocentre": float(t0), "extra_kerr_modes": extra,
        }
        print(f"{t0_m:g}M 90% upper {result['on_source'][str(t0_m)]['Q90_km']:.3f} km", flush=True)

        if t0_m != 12 or not args.noise_windows:
            continue
        data = event.offsource(fit, wd, args.noise_windows, args.nsamp, 3.)
        best_blocks = wd.block(float(f_ref), float(g_ref))
        gram, columns = R.gram([best_blocks])
        quadratures = np.linalg.solve(gram, sum(c.T@y for c, y in zip(columns, wd.yw)))
        time_ref = mass_det_ref*event.T_MSUN

        def injected_stats(coupling):
            delta = coupling*c_ref/time_ref
            injected = wd.block(f_ref+delta.real/(2*np.pi), g_ref-delta.imag)
            windows = [[y+c@quadratures for y, c in zip(row, injected)] for row in data]
            norms = np.array([sum(float(y@y) for y in row) for row in windows])
            likelihood = []
            for shift in grid*c_ref/time_ref:
                block = wd.block(f_ref+shift.real/(2*np.pi), g_ref-shift.imag)
                likelihood.append(event.loglik(wd, [block], windows, norms, agrid, 1))
            fits = [R.posterior_stats(grid, row) for row in np.array(likelihood).T]
            return {"injected_coupling": coupling,
                    "covered": sum(row["q05"] <= coupling <= row["q95"] for row in fits),
                    "excludes_zero": sum(not row["q05"] <= 0 <= row["q95"] for row in fits),
                    "rows": fits}

        result["fixed_remnant_injections_12M"] = {
            "windows": len(data), "zero": injected_stats(0.),
            "positive": injected_stats(.02/abs(c_ref)),
            "negative": injected_stats(-.02/abs(c_ref)),
        }

    result["custody"] = event.custody(args)
    result["custody"]["fit_source_sha256"] = R.sha(__file__)
    result["custody"]["input_replay_sha256"] = {path.name: R.sha(path) for path in args.panels}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", type=Path, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--tpeak", type=float, default=1420878141.236949)
    parser.add_argument("--starts", type=float, nargs="+", default=[6., 12., 17.])
    parser.add_argument("--draws", type=int, default=64)
    parser.add_argument("--n-grid", type=int, default=161)
    parser.add_argument("--nsamp", type=int, default=216)
    parser.add_argument("--lmax", type=float, default=.06)
    parser.add_argument("--amplitude-points", type=int, default=36)
    parser.add_argument("--amax", type=float, default=5.)
    parser.add_argument("--slice", type=float, default=256.)
    parser.add_argument("--seed", type=int, default=109)
    parser.add_argument("--noise-windows", type=int, default=36)
    args = parser.parse_args()
    if args.n_grid % 2 == 0:
        parser.error("--n-grid must be odd so the central sample is pure Kerr")
    args._t0 = time.time()
    result = run(args)
    with args.out.open("x") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
