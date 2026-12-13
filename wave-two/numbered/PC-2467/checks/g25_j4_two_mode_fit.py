"""Compare Kerr-fixed and J^4-shifted GW250114 overtones on identical support."""

import argparse
import json
from pathlib import Path
import time

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

from g24_j4_gw250114_likelihood import R, event, signed_summary


MODE_NAMES = ('220', '221')


def load_calibration(path):
    rows = json.loads(path.read_text())['mirror_even_spin_response']
    spin = np.asarray([row['spin'] for row in rows])
    if len(spin) < 3 or np.any(np.diff(spin) <= 0):
        raise ValueError("The spin response needs at least three ordered anchors")
    curves = [CubicSpline(spin, [complex(*row[name]) for row in rows], extrapolate=False)
              for name in MODE_NAMES]
    return spin, curves


def kerr_poles(rd, spin, mass):
    return np.asarray([R.kerr(rd, name, spin, mass) for name in MODE_NAMES])


def pole_rates(curves, spin, mass, mass_scale):
    frequency_shift = np.asarray([curve(spin) for curve in curves])*mass_scale/(event.T_MSUN*mass)
    return np.stack((frequency_shift.real/(2*np.pi), -frequency_shift.imag), axis=1)


def blocks(wd, poles):
    return [wd.block(f, g) for f, g in poles]


def design_matrix(wd, poles):
    return np.vstack(R.gram(blocks(wd, poles))[1])


def linear_residual(design, data):
    amplitudes = np.linalg.lstsq(design, data, rcond=None)[0]
    return data-design@amplitudes, amplitudes


def pole_spin_tangent(rd, spin, mass):
    step = 1e-4
    return (kerr_poles(rd, spin+step, mass)-kerr_poles(rd, spin-step, mass))/(2*step)


def mass_free_ratio(poles, spin_derivative, curves, mass, spin):
    """Use the common-mass frequency ratio as a two-real-dimensional read."""
    def dimensionless(values):
        return event.T_MSUN*mass*(2*np.pi*values[:, 0]-1j*values[:, 1])

    w0, w1 = dimensionless(poles)
    d0, d1 = dimensionless(spin_derivative)
    c0, c1 = (complex(curve(spin).item()) for curve in curves)
    ratio = w1/w0
    tangent = (d1-d0*ratio)/w0
    coupling = (c1-c0*ratio)/w0
    jacobian = np.array([[tangent.real, coupling.real], [tangent.imag, coupling.imag]])
    determinant = float(np.linalg.det(jacobian))
    return {
        'ratio_221_over_220': [ratio.real, ratio.imag],
        'spin_and_coupling_jacobian': jacobian.tolist(),
        'signed_normal_determinant': determinant,
        'fraction_of_coupling_direction_normal_to_Kerr': float(abs(determinant)/(abs(tangent)*abs(coupling))),
    }


def local_two_pole_read(rd, wd, curves, spin_anchors, reference):
    """Project the coupling direction away from amplitudes and free remnant coordinates."""
    data = np.concatenate(wd.yw)
    mass_ref, spin_ref, source_ref = reference

    def residual_score(params):
        mass = mass_ref*np.exp(params[0])
        residual, _ = linear_residual(design_matrix(wd, kerr_poles(rd, params[1], mass)), data)
        return float(residual@residual)

    kerr_fit = minimize(residual_score, [0., spin_ref], method='L-BFGS-B',
                        bounds=[(np.log(.65), np.log(1.35)), (.35, .90)],
                        options={'ftol': 1e-13, 'gtol': 1e-7})
    best_mass = mass_ref*np.exp(kerr_fit.x[0])
    best_spin = float(kerr_fit.x[1])
    in_range = bool(spin_anchors[0] <= best_spin <= spin_anchors[-1])
    mass, spin = (best_mass, best_spin) if in_range else (mass_ref, spin_ref)
    poles = kerr_poles(rd, spin, mass)
    design = design_matrix(wd, poles)
    residual, amplitudes = linear_residual(design, data)
    rates = pole_rates(curves, spin, mass, (mass_ref/mass)**14)
    delta = 1e-4
    spin_derivative = pole_spin_tangent(rd, spin, mass)
    pole_jacobian = np.column_stack((-poles.ravel(), spin_derivative.ravel(), rates.ravel()))
    derivatives = np.column_stack([
        (design_matrix(wd, poles+delta*shift.reshape(2, 2))
         -design_matrix(wd, poles-delta*shift.reshape(2, 2)))@amplitudes/(2*delta)
        for shift in pole_jacobian.T
    ])
    projected = derivatives-design@np.linalg.lstsq(design, derivatives, rcond=None)[0]
    nuisance = projected[:, :2]
    v = projected[:, 2]
    contrast = v-nuisance@np.linalg.lstsq(nuisance, v, rcond=None)[0]
    information = float(contrast@contrast)
    overtone_signal = design[:, 4:]@amplitudes[4:]
    pole_tangents = pole_jacobian[:, :2]
    pole_coupling = pole_jacobian[:, 2]
    pole_contrast = pole_coupling-pole_tangents@np.linalg.lstsq(pole_tangents, pole_coupling, rcond=None)[0]
    return {
        'free_Kerr_peak': {'mass_det_msun': float(best_mass), 'spin': best_spin,
                           'optimizer_success': bool(kerr_fit.success), 'chi_square': float(kerr_fit.fun)},
        'linearization_at_free_Kerr_peak': in_range,
        'linearization': {'mass_det_msun': float(mass), 'spin': float(spin),
                          'source_mass_reference_msun': float(source_ref)},
        'coupling_normalization': 'Hold the reference redshift fixed and vary the detector-frame mass in x',
        'mass_free_pole_ratio': mass_free_ratio(poles, spin_derivative, curves, mass, spin),
        'pole_jacobian_Hz_and_inverse_s': pole_jacobian.tolist(),
        'pole_rank': int(np.linalg.matrix_rank(pole_jacobian)),
        'fractional_pole_information_after_free_remnant': float((pole_contrast@pole_contrast)/(pole_coupling@pole_coupling)),
        'amplitude_projected_information': (projected.T@projected).tolist(),
        'fractional_waveform_information_after_free_remnant': float(information/(v@v)),
        'local_sigma_x_free_remnant': float(information**-.5),
        'local_linear_x_fit_free_remnant': float(contrast@residual/information),
        'local_signed_score_over_noise': float(contrast@residual/np.sqrt(information)),
        'overtone_amplitude_fit_snr': float(np.linalg.norm(overtone_signal)),
        'overtone_snr_after_220_amplitudes': float(np.linalg.norm(linear_residual(design[:, :4], overtone_signal)[0])),
    }


def profile_remnant(rd, wd, curves, anchors, reference, grid):
    """Profile linear amplitudes and both remnant coordinates without a remnant distribution."""
    data = np.concatenate(wd.yw)
    mass_ref, spin_ref, _ = reference
    lo = np.array([np.log(.65), anchors[0]])
    hi = np.array([np.log(1.35), anchors[-1]])
    rows = []
    for x in grid:
        def objective(params):
            mass = mass_ref*np.exp(params[0])
            spin = params[1]
            kerr = kerr_poles(rd, spin, mass)
            shifted = kerr + x*pole_rates(curves, spin, mass, (mass_ref/mass)**14)
            if np.any(shifted <= 0):
                return float(1e6+np.sum(np.minimum(shifted, 0)**2))
            r, _ = linear_residual(design_matrix(wd, shifted), data)
            return float(r@r)

        starts = ([0., spin_ref], [0., lo[1]+.23*(hi[1]-lo[1])], [0., hi[1]-.23*(hi[1]-lo[1])])
        fits = [minimize(objective, s, method='L-BFGS-B', bounds=list(zip(lo, hi)),
                         options={'ftol': 1e-11, 'gtol': 1e-6}) for s in starts]
        valid = [opt for opt in fits if np.isfinite(opt.fun) and opt.fun < 1e6]
        if not valid:
            rows.append({'x': float(x), 'finite_profile': False})
            continue
        best = min(valid, key=lambda opt: opt.fun)
        margin = min(*(best.x-lo), *(hi-best.x))
        mass = mass_ref*np.exp(best.x[0])
        spin = best.x[1]
        kerr = kerr_poles(rd, spin, mass)
        change = x*pole_rates(curves, spin, mass, (mass_ref/mass)**14)
        rows.append({'x': float(x), 'finite_profile': True, 'chi_square': float(best.fun),
                     'spin': float(spin), 'mass_det_msun': float(mass),
                     'frequencies_Hz': (kerr[:, 0]+change[:, 0]).tolist(),
                     'fractional_decay_shifts': (change[:, 1]/kerr[:, 1]).tolist(),
                     'touches_scan_boundary': bool(margin < 1e-5), 'optimizer_success': bool(best.success)})
    valid_rows = [row for row in rows if row['finite_profile']]
    baseline = next(row for row in rows if row['x'] == 0.)
    best_row = min(valid_rows, key=lambda row: row['chi_square'])
    return {'spin_scan_bounds': anchors[[0, -1]].tolist(),
            'detector_mass_scan_bounds_msun': [mass_ref*.65, mass_ref*1.35],
            'best': best_row, 'GR': baseline,
            'delta_chi_square_at_GR': baseline['chi_square']-best_row['chi_square'],
            'rows': rows}


def restrict_symmetric(grid, fraction):
    center = len(grid)//2
    width = round(center*fraction)
    return slice(center-width, center+width+1)


def likelihood_on_grid(wd, poles, response, grid, amplitudes):
    y = [wd.yw]
    norms = np.array([sum(float(row@row) for row in wd.yw)])
    out = np.empty((len(poles), len(grid)))
    fix_overtone = not np.any(response[:, 1])
    for i, (p, d) in enumerate(zip(poles, response)):
        if fix_overtone:
            overtone = wd.block(*p[1])
        for j, x in enumerate(grid):
            shifted = p+x*d
            modes = [wd.block(*shifted[0]), overtone] if fix_overtone else blocks(wd, shifted)
            out[i, j] = event.loglik(wd, modes, y, norms, amplitudes, 2)[0]
    return R.lse_mean(out, axis=0)


def injection_checks(fit, wd, poles, response, grid, amplitudes, args):
    columns = R.gram(blocks(wd, poles))[1]
    y_flat = np.concatenate(wd.yw)
    qhat = linear_residual(np.vstack(columns), y_flat)[1]
    ctl = event.offsource(fit, wd, args.noise_windows, args.nsamp, 3.)
    x0 = grid[-1]/2
    recorded = {}
    for label, x in [('zero', 0.), ('positive', x0), ('negative', -x0)]:
        injected = R.gram(blocks(wd, poles+x*response))[1]
        windows = [[y+c@qhat for y, c in zip(noise, injected)] for noise in ctl]
        norms = np.array([sum(float(y@y) for y in data) for data in windows])
        likelihood = np.array([event.loglik(wd, blocks(wd, poles+s*response), windows, norms,
                                           amplitudes, 2) for s in grid]).T
        stats = [R.posterior_stats(grid, row) for row in likelihood]
        recorded[label] = {'injected_x': float(x), 'rows': stats,
                           'covered': int(sum(row['q05'] <= x <= row['q95'] for row in stats)),
                           'excludes_zero': sum(not row['q05'] <= 0 <= row['q95'] for row in stats)}
    return {'windows': len(ctl), 'control': recorded}


def build_public_reference_fit(rd, args, start, settings):
    fit = rd.Fit(modes=[R.MODES[k] for k in MODE_NAMES])
    fit.set_strain_scale(event.SCALE)
    fit.load_data(str(event.DATA/event.STRAIN), ifos=event.IFOS, kind='gwosc')
    t0 = float(settings['geocent_time'])+start*0.000337
    fit.set_target(t0, ra=float(settings['ra']), dec=float(settings['dec']),
                   psi=float(settings['psi']), duration=args.nsamp/4096.)
    fit.condition_data(f_min=20., slice_left=args.slice, slice_right=args.slice)
    if fit.n_analyze != args.nsamp or any(not np.all(np.isfinite(d.values)) for d in fit.data.values()):
        raise ValueError("Unexpected sample count or non-finite public reference strain")
    fit.compute_acfs()
    return fit, t0


def run(args):
    import ringdown as rd

    anchors, curves = load_calibration(args.calibration)
    public_settings = (np.genfromtxt(args.public_reference, names=True) if args.public_reference else None)
    permuted_masses, _, source, imr, data = event.imr(100000, args.seed)
    det = data['final_mass']
    spin = data['final_spin']
    mass_ref, spin_ref, source_ref = map(float, (np.median(det), np.median(spin), np.median(source)))
    if args.inspiral_remnants:
        records = json.loads(args.inspiral_remnants.read_text())['remnants']
        det, spin, source = np.asarray([r['mass_det_spin_mass_src'] for r in records]).T
        order = np.arange(len(records))
    else:
        order = np.random.default_rng(args.seed).choice(len(det), len(permuted_masses), replace=False)
    idx = order[np.random.default_rng(args.seed+1).choice(len(order), args.draws, replace=False)]
    if min(spin[idx]) < anchors[0] or max(spin[idx]) > anchors[-1]:
        raise ValueError("Some remnant draws require spin-response anchors outside the calibrated interval")
    poles = kerr_poles(rd, spin[idx], det[idx]).transpose(2, 0, 1)
    response = pole_rates(curves, spin[idx], det[idx], (source_ref/source[idx])**14).transpose(2, 0, 1)
    reference_response = pole_rates(curves, spin_ref, mass_ref, 1)
    reference_poles = kerr_poles(rd, spin_ref, mass_ref)
    length = source_ref*event.G_KM_PER_MSUN
    stable = float(1/np.max(np.abs(response[:, :, 1]/poles[:, :, 1])))
    grid = (1-1e-10)*stable*np.linspace(-1, 1, args.n_grid)
    amplitudes = R.agrid_k(args.amax, args.amplitude_points, 2)
    report = {
        'scope': 'Single first-order J4 correction, mirror even, common signed coupling on 220 and 221',
        'reference': {'spin': spin_ref, 'detector_mass_msun': mass_ref, 'source_mass_msun': source_ref,
                      'source_length_km': length},
        'conditioning': {'timing_reference': 'LVK discovery maxL' if args.public_reference else 'archived template peak',
                         'sample_rate_Hz': 4096 if args.public_reference else 2048,
                         'sample_count_per_detector': args.nsamp},
        'sample_indices': idx.tolist(),
        'remnant_prior': 'pre_-40M GR remnant predictions' if args.inspiral_remnants else 'full-signal GR remnant',
        'spin_range_in_fit': [float(min(spin[idx])), float(max(spin[idx]))],
        'x_stable_symmetric_limit': stable,
        'x_prior_grid': grid.tolist(),
        'reference_damping_fraction_per_x': (reference_response[:, 1]/reference_poles[:, 1]).tolist(),
        'reference_first_order_responses': [[float(curve(spin_ref).real), float(curve(spin_ref).imag)] for curve in curves],
        'reference_mass_free_pole_ratio': mass_free_ratio(reference_poles, pole_spin_tangent(rd, spin_ref, mass_ref),
                                                       curves, mass_ref, spin_ref),
        'mass_free_ratio_at_spin_anchors': [
            {'spin': a, **mass_free_ratio(kerr_poles(rd, a, mass_ref), pole_spin_tangent(rd, a, mass_ref),
                                         curves, mass_ref, a)}
            for a in anchors
        ],
        'windows': {},
    }
    reference = (mass_ref, spin_ref, source_ref)
    fixed = response.copy()
    fixed[:, 1] = 0.
    for start in args.starts:
        if public_settings is None:
            fit, t0 = event.build_fit(rd, list(MODE_NAMES), args.tpeak, start, args.nsamp, mass_ref,
                                      imr['maxL']['ra'], imr['maxL']['dec'], imr['psi_median'], args.slice)
        else:
            fit, t0 = build_public_reference_fit(rd, args, start, public_settings)
        wd = R.Whitened(fit)
        reads = {name: likelihood_on_grid(wd, poles, operator, grid, amplitudes)
                 for name, operator in [('both_shifted', response), ('Kerr_221', fixed)]}
        grid_center = len(grid)//2
        row = {'t0_geocentre': float(t0),
               'requested_start_gps': {ifo: float(t) for ifo, t in fit.start_times.items()},
               'actual_start_gps': {ifo: float(t[0]) for ifo, t in fit.analysis_times.items()},
               'Kerr_log_likelihood_difference_between_models': float(reads['both_shifted'][grid_center]
                                                                      -reads['Kerr_221'][grid_center]),
               'two_pole_read_with_free_remnant': local_two_pole_read(rd, wd, curves, anchors, reference),
               'amplitude_and_remnant_profile': profile_remnant(
                   rd, wd, curves, anchors, reference, grid[restrict_symmetric(grid, .5)][::4]),
               'priors': {}}
        for fraction in (.25, .5, 1.):
            part = restrict_symmetric(grid, fraction)
            half_width = float(grid[part][-1])
            row['priors'][str(fraction)] = {
                'x_half_width': half_width, 'prior_Q90_km': length*(.9*half_width)**(1/14),
                **{name: signed_summary(grid[part], lp[part], length) for name, lp in reads.items()},
            }
        if start == 6 and args.noise_windows:
            row['fixed_remnant_injections'] = injection_checks(fit, wd, reference_poles, reference_response,
                                                               grid[restrict_symmetric(grid, .5)], amplitudes, args)
        report['windows'][str(start)] = row
        half = row['priors']['0.5']
        print(f"{start:g}M common half-support upper limits "
              f"{half['both_shifted']['Q90_km']:.3f} and {half['Kerr_221']['Q90_km']:.3f} km", flush=True)
    report['custody'] = event.custody(args)
    report['custody']['calibration_sha256'] = R.sha(args.calibration)
    report['custody']['fit_source_sha256'] = R.sha(__file__)
    if public_settings is not None:
        report['custody']['public_reference_sha256'] = R.sha(args.public_reference)
    if args.inspiral_remnants:
        report['custody']['inspiral_remnants_sha256'] = R.sha(args.inspiral_remnants)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--calibration', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--starts', type=float, nargs='+', default=[6., 8.])
    parser.add_argument('--tpeak', type=float, default=1420878141.236949)
    parser.add_argument('--public-reference', type=Path,
                        help='Published discovery maxL settings; use their timing and the 4096 Hz strain')
    parser.add_argument('--inspiral-remnants', type=Path,
                        help='Use remnant predictions from time-truncated inspiral samples')
    parser.add_argument('--draws', type=int, default=64)
    parser.add_argument('--n-grid', type=int, default=161)
    parser.add_argument('--amplitude-points', type=int, default=36)
    parser.add_argument('--amax', type=float, default=5.)
    parser.add_argument('--nsamp', type=int)
    parser.add_argument('--slice', type=float, default=256.)
    parser.add_argument('--seed', type=int, default=109)
    parser.add_argument('--noise-windows', type=int, default=24)
    args = parser.parse_args()
    if args.n_grid < 17 or (args.n_grid-1) % 16:
        parser.error("--n-grid must preserve zero on the posterior and profile grids")
    if args.nsamp is None:
        args.nsamp = 432 if args.public_reference else 216
    args._t0 = time.time()
    result = run(args)
    with args.out.open('x') as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
