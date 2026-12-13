"""Measure the local 440 curvature response with a conditional early-strain forecast."""

import argparse
from hashlib import file_digest
from importlib.metadata import version
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares


def orthonormal_basis(columns):
    # Strain amplitudes and dimensionless parameter derivatives use different units.
    norms = np.linalg.norm(columns, axis=0)
    nonzero = norms > 0
    vectors, singular, _ = np.linalg.svd(columns[:, nonzero]/norms[nonzero], full_matrices=False)
    tolerance = np.finfo(float).eps*max(columns.shape)*singular.max(initial=0.)
    return vectors[:, singular > tolerance]


def residual_of(matrix, basis):
    return matrix-basis@(basis.T@matrix)


def sha256(path):
    with path.open('rb') as file:
        return file_digest(file, 'sha256').hexdigest()


def source_components(archive, params, coefficient_table):
    mass, spin, parent_rates, parents, unit_strain, parent_error = archive.qnm_prediction(params, 6.)
    mass_time = mass*archive.MTSUN
    rates = archive.mode_rates(mass, spin, archive.BASELINE)
    daughter = archive.daughter_coefficients(parents, archive.interpolate_ratios(coefficient_table, spin))
    tau = np.arange(400)*mass_time/10
    model = archive.surrogate(*params[:3])
    index = archive.HARMONICS.index((4, 4))
    h44 = model(6*mass_time+tau)[:, index]/unit_strain
    quadratic = -sum(a*np.exp(tau*(archive.exponent(parent_rates[i])+archive.exponent(parent_rates[j])))
                     for (i, j), a in daughter.items())
    linear = np.column_stack([np.exp(tau*archive.exponent(rates[mode])) for mode in ('440', '441')])
    amplitudes44 = np.linalg.lstsq(linear, h44-quadratic, rcond=None)[0]
    residual = h44-quadratic-linear@amplitudes44
    return SimpleNamespace(mass=mass, spin=spin, mass_time=mass_time, anchor=6*mass_time,
                           rates=rates, unit_strain=unit_strain,
                           linear={**parents, **dict(zip(('440', '441'), amplitudes44))}, daughter=daughter,
                           parent_residual=parent_error,
                           h44_residual=float(np.linalg.norm(residual)/np.linalg.norm(h44)))


def waveform_directions(archive, event, windows, params, source, shifts):
    """Hold the fitted complex amplitudes at the common 6M source anchor."""
    _, angular, distance, _ = archive.model_parts(event, params)
    time = source.mass_time

    def render(ell, pulse):
        return archive.mode_columns(windows, params, angular, distance, source.anchor, ell, pulse)[:, 0]

    def exponential(t, mode):
        return np.exp(t*archive.exponent(source.rates[mode]))

    linear = {}
    for mode, amplitude in source.linear.items():
        def pulse(t):
            return source.unit_strain*amplitude*exponential(t, mode)*(-1j*shifts[mode]*t/time)
        linear[mode] = render(int(mode[0]), pulse)

    def quadratic(t):
        return -source.unit_strain*sum(
            a*exponential(t, i)*exponential(t, j)*(-1j*(shifts[i]+shifts[j])*t/time)
            for (i, j), a in source.daughter.items())

    return linear, render(4, quadratic)


def contrast(residual, background, basis, eta, coupling, dose):
    target = residual_of(coupling, basis)
    joint = residual_of(coupling, orthonormal_basis(np.column_stack([basis, eta])))
    reads = {}
    for label, direction in [('isolated_J4', target), ('profiled_J2', joint)]:
        norm = float(np.linalg.norm(direction))
        unit = direction/norm
        score = float(unit@residual)
        draws = background@unit
        threshold = float(np.quantile(np.abs(draws), .95))
        checks = {}
        for name, x in [('null', 0.), ('positive', dose), ('negative', -dose)]:
            injected = draws+x*norm
            checks[name] = {
                'n_over_null_95pct': int(np.count_nonzero(np.abs(injected) > threshold)),
                'above_zero': int(np.count_nonzero(injected > 0)),
            }
        reads[label] = {
            'sigma_lambda_over_M14': 1/norm,
            'signed_score': score,
            'two_sided_offsource_tail': float((1+np.count_nonzero(np.abs(draws) >= abs(score)))/(1+len(draws))),
            'dose_snr': dose*norm,
            'offsource_score_sd': float(np.std(draws, ddof=1)),
            'null_95pct_absolute_score': threshold,
            'shift_controls': checks,
        }
    return reads


def test_440_amplitude(residual, background, baseline, carrier, prediction):
    target = residual_of(carrier, orthonormal_basis(baseline))
    basis, singular, _ = np.linalg.svd(target, full_matrices=False)
    tolerance = np.finfo(float).eps*max(target.shape)*singular[0]
    basis = basis[:, singular > tolerance]
    signal = basis.T@prediction
    statistic = float(np.linalg.norm(basis.T@(residual+prediction)))
    draws = background@basis
    null_norm = np.linalg.norm(draws, axis=1)
    injection_norm = np.linalg.norm(draws+signal, axis=1)
    threshold = np.quantile(null_norm, .95)
    return {'expected_linear_440_snr': float(np.linalg.norm(signal)), 'on_source_norm': statistic,
            'offsource_tail': float((1+np.count_nonzero(null_norm >= statistic))/(1+len(draws))),
            'null_n_above_95pct': int(np.count_nonzero(null_norm > threshold)),
            'injected_n_above_95pct': int(np.count_nonzero(injection_norm > threshold))}


def run_window(archive, event, windows, params, source, calibration, early_jacobian, table, dose, profile_223):
    observed = np.concatenate([w.observed[w.n_early:] for w in windows])
    background = np.concatenate([w.background[:, w.n_early:] for w in windows], axis=1)

    def predict(p):
        return archive.full_prediction(event, windows, p)

    mean = predict(params)
    uncertainty, parameter_factor = archive.posterior_error(SimpleNamespace(jac=early_jacobian, x=params), predict)
    remnant = {'mass': source.mass, 'spin': source.spin}
    qnm = (source.mass, source.spin, source.rates, {k: source.linear[k] for k in archive.PARENTS},
           source.unit_strain, source.parent_residual)
    nominal, detuned, _ = archive.bundles(event, windows, params, table, qnm, 6.)
    amplitudes = archive.linear_modes(event, windows, params, remnant)
    first_440 = 2*archive.BASELINE.index('440')
    carrier_cols = slice(first_440, first_440+2)
    no440 = np.delete(amplitudes, carrier_cols, axis=1)
    _, angular, distance, _ = archive.model_parts(event, params)
    model440 = archive.mode_columns(
        windows, params, angular, distance, source.anchor, 4,
        lambda t: source.unit_strain*source.linear['440']*np.exp(t*archive.exponent(source.rates['440'])),
    )[:, 0]
    directions = {}
    for key in ('J2', 'J4'):
        shifts = {label: complex(*p['parities']['1'][key]['shift'])
                  if label != '223' or not profile_223 else 0j for label, p in calibration['modes'].items()}
        directions[key] = waveform_directions(archive, event, windows, params, source, shifts)

    # Profile the 223 pole through its linear waveform and each daughter containing it.
    high_dirs = []
    if profile_223:
        for step in (1.+0j, 1j):
            shifts = {k: step if k == '223' else 0j for k in archive.BASELINE}
            parts, quadratic = waveform_directions(archive, event, windows, params, source, shifts)
            high_dirs.append((parts['223'], quadratic))

    # Free the shared remnant in a separate arm after propagating the early covariance.
    kerr = {label: complex(*p['omega_Kerr']) for label, p in calibration['modes'].items()}
    step = 1e-4
    dn = archive.mode_rates(source.mass, source.spin-step, archive.BASELINE)
    up = archive.mode_rates(source.mass, source.spin+step, archive.BASELINE)
    dspin = {label: 1j*source.mass_time*(archive.exponent(up[label])-archive.exponent(dn[label]))/(2*step)
             for label in archive.BASELINE}
    remnant_dirs = []
    for shifts in ({k: -z for k, z in kerr.items()}, dspin):
        contributions, quadratic = waveform_directions(archive, event, windows, params, source, shifts)
        remnant_dirs.append((sum(contributions.values()), quadratic))

    rng = np.random.default_rng(109)
    predictive = background+rng.normal(size=(len(background), uncertainty.shape[1]))@uncertainty.T
    scale = cholesky(np.eye(len(mean))+uncertainty@uncertainty.T, lower=True)

    def transform(x):
        return solve_triangular(scale, x, lower=True, check_finite=False)

    prediction_error = transform(predictive.T).T
    residual = transform(observed-mean)
    amplitude_nuisance = np.column_stack([no440, nominal, detuned, *[a+b for a, b in high_dirs]])
    amplitude_result = test_440_amplitude(
        residual, prediction_error, transform(amplitude_nuisance),
        transform(amplitudes[:, carrier_cols]), transform(model440))
    panels = {}
    for model, nuisance, quadratic_driver in [
            ('linear', amplitudes, False),
            ('coherent_and_detuned', np.column_stack([amplitudes, nominal, detuned]), True),
            ('frozen_quadratic_poles', np.column_stack([amplitudes, nominal, detuned]), False)]:
        overtone_columns = [linear+quadratic if quadratic_driver else linear for linear, quadratic in high_dirs]
        nuisance = np.column_stack([nuisance, *overtone_columns])
        cols = {}
        for key, (linear, quadratic) in directions.items():
            pieces = sum(z for label, z in linear.items() if label != '440')
            pieces = pieces+quadratic if quadratic_driver else pieces
            cols[key] = (transform(pieces), transform(pieces+linear['440']))
        tested = {'early_fit_covariance': transform(nuisance)}
        remnant_columns = [linear+quadratic if quadratic_driver else linear
                           for linear, quadratic in remnant_dirs]
        tested['free_remnant_with_early_fit_covariance'] = transform(np.column_stack([nuisance, *remnant_columns]))
        panels[model] = {}
        for label, space in tested.items():
            basis = orthonormal_basis(space)
            rescaled = orthonormal_basis(space*np.geomspace(1e-12, 1e12, space.shape[1]))
            j4_kerr, j4_shifted = cols['J4']
            rescale_error = np.linalg.norm(residual_of(j4_shifted, basis)-residual_of(j4_shifted, rescaled))
            panels[model][label] = {
                'nuisance_column_count': space.shape[1],
                'nuisance_rank': basis.shape[1],
                'nuisance_rescaling_relative_error': float(rescale_error/np.linalg.norm(j4_shifted)),
                '440_Kerr': contrast(residual, prediction_error, basis, cols['J2'][0], j4_kerr, dose),
                '440_shifted': contrast(residual, prediction_error, basis, cols['J2'][1], j4_shifted, dose),
                'direct_440_J4_direction_norm': float(np.linalg.norm(
                    residual_of(j4_shifted-j4_kerr, basis))),
            }

    return {
        'sample_indices_relative_to_gps_second': {site: w.sample_indices for site, w in zip(event.detectors, windows)},
        'old_early_parameter_sd_replay': dict(zip(archive.PARAMETERS, np.linalg.norm(parameter_factor, axis=1).tolist())),
        'predictive_error_covariance_top_eigen_increment': float(np.linalg.svd(uncertainty, compute_uv=False)[0]**2),
        'background_windows': len(background),
        'linear_440_amplitude_check': amplitude_result,
        'panels': panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive-code', type=Path, required=True)
    parser.add_argument('--native-root', type=Path, required=True)
    parser.add_argument('--early-results', type=Path, required=True)
    parser.add_argument('--quadratic-coefficients', type=Path, required=True)
    parser.add_argument('--pole-responses', type=Path, required=True)
    parser.add_argument('--calibrated-223', type=Path, help='Direct 223 panels keyed by early-fit cut')
    parser.add_argument('--centered-early-jacobian', action='store_true',
                        help='Check the forecast using the archive’s wider centered difference steps')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(args.archive_code.resolve()))
    import ringdown_early_prediction as archive

    event = archive.EVENTS['GW250114']
    old = json.loads(args.early_results.read_text())
    coefficients = json.loads(args.quadratic_coefficients.read_text())
    calibration = json.loads(args.pole_responses.read_text())
    profile_223 = args.calibrated_223 is None
    refined = {} if profile_223 else json.loads(args.calibrated_223.read_text())
    result = {'scope': 'Frequency-only local response on the conditional GW250114 strain, with archived GR excitations',
              'profile_223_frequency_and_damping': profile_223,
              'early_jacobian': 'centered_difference' if args.centered_early_jacobian else 'archived_fit_step',
              'windows': {}}
    for row in (r for r in old['results'] if r['event'] == 'GW250114'):
        cutoff = int(row['early_end_Mf'])
        params = np.asarray([row['early_fit_parameters'][key] for key in archive.PARAMETERS])
        source = source_components(archive, params, coefficients)
        cut = f'early_{cutoff}'
        panel = calibration['early_fit_spins'][cut]
        if abs(source.spin-panel['spin']) > 1e-7:
            raise ValueError("The direct pole calibration requires the archived early-fit remnant spin")
        if not profile_223:
            mode223 = refined[cut]
            if abs(mode223['spin']-source.spin) > 1e-7:
                raise ValueError("The refined 223 calibration requires the archived early-fit remnant spin")
            panel = {**panel, 'modes': {**panel['modes'], '223': mode223}}
        frac = []
        for label, mode in panel['modes'].items():
            if label == '223' and profile_223:
                continue
            w = complex(*mode['omega_Kerr'])
            c = complex(*mode['parities']['1']['J4']['shift'])
            frac += [abs(c.real/w.real), abs(c.imag/w.imag)]
        dose = .05/max(frac)

        def scored(start):
            return [archive.prepare_window(args.native_root, event, site, cutoff, start)
                    for site in event.detectors]
        first = scored(6.)
        _, early_residuals = archive.fit_early(event, first, smoke=True)
        if args.centered_early_jacobian:
            jac = archive.numerical_derivative(early_residuals, params)
        else:
            # Evaluate the original optimizer's finite differences at the archived interior solution.
            jac = least_squares(early_residuals, params, diff_step=1e-5, max_nfev=1).jac
        result['windows'][str(cutoff)] = {
            'mass_and_spin': [float(source.mass), float(source.spin)],
            'max_fractional_J4_pole_change_for_calibrated_modes_in_injections': .05,
            'injection_dose_lambda_over_M14': dose,
            'predicted_440_441': {k: [source.linear[k].real, source.linear[k].imag] for k in ('440', '441')},
            'h44_source_fit_residual_fraction': source.h44_residual,
            'starts': {
                str(start): run_window(archive, event, windows, params, source, panel, jac, coefficients, dose,
                                       profile_223)
                for start, windows in [(6, first), (8, scored(8.))]
            },
        }
    paths = [args.early_results, args.quadratic_coefficients, args.pole_responses, Path(__file__),
             Path(archive.__file__), *[args.native_root/f'{ifo}.h5' for ifo in event.detectors]]
    if args.calibrated_223 is not None:
        paths.append(args.calibrated_223)
    result['custody'] = {'sha256': {p.name: sha256(p) for p in paths},
                         'packages': {k: version(k) for k in ('numpy', 'scipy', 'pykerr', 'lalsuite')}}
    with args.out.open('x') as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
