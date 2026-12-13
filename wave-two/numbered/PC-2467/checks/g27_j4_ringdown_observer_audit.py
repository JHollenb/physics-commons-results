"""Check parity, polarization and extra-mode observability on the GW250114 windows."""

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import time

import numpy as np
from scipy.linalg import block_diag

from g25_j4_two_mode_fit import (
    R, build_public_reference_fit, design_matrix, event, kerr_poles,
    linear_residual, load_calibration, pole_rates, pole_spin_tangent,
)


def orthogonal_part(matrix, nuisance):
    return matrix-nuisance@np.linalg.lstsq(nuisance, matrix, rcond=None)[0]


def retained_singular_values(template, after, before):
    baseline = orthogonal_part(template, before)
    u, s, _ = np.linalg.svd(baseline, full_matrices=False)
    keep = s > np.finfo(float).eps*max(baseline.shape)*s[0]
    residual = orthogonal_part(u[:, keep], np.column_stack([before, after]))
    return np.linalg.svd(residual, compute_uv=False).tolist()


def common_polarization(ellipticity):
    return np.array([[1., 0.], [0., 1.], [0., -ellipticity], [ellipticity, 0.]])


def parity_splits(fund_path, over_path):
    fund = json.loads(fund_path.read_text())['final_Euler_integral']
    over = json.loads(over_path.read_text())['overtone_panels']
    result = {}
    for mode, panels in [('220', [fund['event'], fund['golden']]),
                         ('221', [over['median'], over['golden']])]:
        result[mode] = []
        for panel in panels:
            parities = panel['parities']
            split = [complex(*parities['1'][k]['shift'])-complex(*parities['-1'][k]['shift'])
                     for k in ('J2', 'J4')]
            matrix = np.array([[z.real for z in split], [z.imag for z in split]])
            determinant = float(np.linalg.det(matrix))
            result[mode].append({
                'M_delta_omega_response_matrix': matrix.tolist(),
                'determinant': determinant,
                'sine_between_responses': float(abs(determinant)/np.prod(np.linalg.norm(matrix, axis=0))),
            })
    return result


def antenna_geometry(public):
    import lal

    gps = lal.LIGOTimeGPS(float(public['geocent_time']))
    gmst = lal.GreenwichMeanSiderealTime(gps)
    ra, dec, psi, iota = (float(public[k]) for k in ('ra', 'dec', 'psi', 'iota'))
    detectors = [lal.LALDetectorIndexLHODIFF, lal.LALDetectorIndexLLODIFF,
                 lal.LALDetectorIndexVIRGODIFF, lal.LALDetectorIndexKAGRADIFF]
    antenna = np.array([lal.ComputeDetAMResponse(lal.CachedDetectors[i].response, ra, dec, psi, gmst)
                        for i in detectors])
    u, v = (1+np.cos(iota))**2, (1-np.cos(iota))**2
    mixing = np.array([[u+v, u-v], [1j*(u-v), 1j*(u+v)]])
    networks = {}
    for key, n in [('HL', 2), ('HLV', 3), ('HLVK', 4)]:
        response = antenna[:n]@mixing
        even, odd = response.T
        networks[key] = {
            'antenna_singular_values': np.linalg.svd(antenna[:n], compute_uv=False).tolist(),
            'normalized_parity_column_inner_product': float(abs(np.vdot(even, odd))
                                                           / np.prod(np.linalg.norm(response, axis=0))),
            'parity_singular_values': np.linalg.svd(response, compute_uv=False).tolist(),
        }
    return {
        'iota_rad': iota,
        'helicity_weight_ratio': float(v/u),
        'inclination_ellipticity': float((u-v)/(u+v)),
        'antenna_HLVK': antenna.tolist(),
        'mixing_condition_number': float(np.linalg.cond(mixing)),
        'networks': networks,
    }


def two_mode_information(rd, wd, poles, rates, spin, mass, ellipticity):
    design = design_matrix(wd, poles)
    data = np.concatenate(wd.yw)
    pole_tangents = (-poles, pole_spin_tangent(rd, spin, mass), rates)
    step = 1e-4
    design_derivatives = [(design_matrix(wd, poles+step*t)-design_matrix(wd, poles-step*t))/(2*step)
                          for t in pole_tangents]
    tied_mode = common_polarization(ellipticity)
    ratio_mode = np.array([[0., 0.], [0., 0.], [0., -1.], [1., 0.]])
    tied = block_diag(tied_mode, tied_mode)
    ratio_derivative = block_diag(ratio_mode, ratio_mode)
    rotate = np.block([[np.zeros((2, 2)), -2*np.eye(2)], [2*np.eye(2), np.zeros((2, 2))]])
    rotation_derivative = block_diag(rotate, rotate)@tied
    summary = {}
    for name, transform in [('free_quadratures', np.eye(8)), ('common_spherical_polarization', tied)]:
        amplitudes = design@transform
        residual, coefficients = linear_residual(amplitudes, data)
        tangents = np.column_stack([d@transform@coefficients for d in design_derivatives])
        nuisance = np.column_stack([amplitudes, tangents[:, :2]])
        variants = {name: nuisance}
        if name == 'common_spherical_polarization':
            variants['common_polarization_free_q_and_psi'] = np.column_stack([
                nuisance, design@ratio_derivative@coefficients, design@rotation_derivative@coefficients,
            ])
        for key, space in variants.items():
            score = orthogonal_part(tangents[:, 2], space)
            info = float(score@score)
            summary[key] = {'chi_square_at_reference_Kerr': float(residual@residual),
                            'profiled_information_x': info, 'local_sigma_x': float(info**-.5),
                            'projected_score_over_noise': float(score@residual/np.sqrt(info))}
    return summary


def projected_bundle(wd, poles, amplitudes, delta_t, ellipticity, damping_factor=1.):
    bundle = np.zeros((sum(len(t) for t in wd.t), 2))
    polar = common_polarization(ellipticity)
    for (f, g), raw in zip(poles, amplitudes):
        a = complex(*raw)*np.exp(-(g+2j*np.pi*f)*delta_t)
        phase = np.array([[a.real, -a.imag], [a.imag, a.real]])
        bundle += design_matrix(wd, [(f, g/damping_factor)])@polar@phase
    return bundle


def harmonic_visibility(wd, spin, mass, poles, ratio_key, t0, ellipticity, coherent):
    import qnm

    def frequency(l, n):
        return qnm.modes_cache(s=-2, l=l, m=l, n=n)(a=spin)[0]

    def dimensioned(w):
        return (w.real/(2*np.pi*event.T_MSUN*mass), -w.imag/(event.T_MSUN*mass))

    parents = [frequency(2, n) for n in range(4)]
    linear = frequency(4, 0)
    quadratic = [parents[i]+parents[j] for i, j in combinations_with_replacement(range(4), 2)]
    early_pairs = [parents[0]*2, parents[0]+parents[1], parents[1]*2]
    base = design_matrix(wd, poles)
    linear_pole = np.array([dimensioned(linear)])
    linear_template = design_matrix(wd, linear_pole)
    base_with_linear = np.column_stack([base, linear_template])
    frequency_step = .0001*linear_pole*np.array([[1, 0]])
    damping_step = .0001*linear_pole*np.array([[0, 1]])
    tangents = [(design_matrix(wd, linear_pole+s)-design_matrix(wd, linear_pole-s))/.0002
                for s in (frequency_step, damping_step)]
    report = {'dimensionless_Kerr_440': [float(linear.real), float(linear.imag)], 'controls': {}}
    for name, frequencies in [('quadratic_fundamental_only', quadratic[:1]),
                              ('quadratic_through_221', early_pairs),
                              ('quadratic_through_223', quadratic),
                              ('identical_440_control', [linear])]:
        addition = design_matrix(wd, [dimensioned(w) for w in frequencies])
        report['controls'][name] = {
            'retained_440_amplitude_norms': retained_singular_values(linear_template, addition, base),
            'retained_440_frequency_and_damping_tangent_norms':
                retained_singular_values(np.column_stack(tangents), addition, base_with_linear),
            'amplitude_nuisance_rank': int(np.linalg.matrix_rank(np.column_stack([base, addition]))),
        }
    if coherent:
        more_linear = design_matrix(wd, [dimensioned(w) for w in (parents[2], parents[3], frequency(4, 1))])
        expanded = np.column_stack([base, more_linear])
        report['coherent_bundle_controls'] = {}
        for prediction in coherent['predictions']:
            early_rates = prediction['parent_rates_Hz_seconds']
            early_poles = [(early_rates[i][0]+early_rates[j][0], 1/early_rates[i][1]+1/early_rates[j][1])
                           for i, j in prediction['daughter_mode_pairs']]
            same_kerr_poles = [dimensioned(w) for w in quadratic]
            delta_t = t0-prediction['parent_anchor_geocent_gps']
            rows = {}
            for key, rates, columns in [('early_predicted_poles', early_poles, 'early'),
                                        ('same_Kerr_poles_as_free_tones', same_kerr_poles, ratio_key)]:
                args = (wd, rates, prediction['daughter_amplitudes'][columns], delta_t, ellipticity)
                nominal = projected_bundle(*args)
                detuned = projected_bundle(*args, damping_factor=.9)
                rows[key] = {
                    'with_nominal_bundle': retained_singular_values(linear_template, nominal, base),
                    'with_nominal_and_detuned_bundles':
                        retained_singular_values(linear_template, np.column_stack([nominal, detuned]), base),
                    'with_both_bundles_and_more_linear_modes':
                        retained_singular_values(linear_template, np.column_stack([nominal, detuned]), expanded),
                }
            report['coherent_bundle_controls'][str(prediction['early_end_Mf'])] = rows
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--public-reference', type=Path, required=True)
    parser.add_argument('--calibration', type=Path, required=True)
    parser.add_argument('--fundamental', type=Path, required=True)
    parser.add_argument('--archived-fit', type=Path, required=True)
    parser.add_argument('--coherent-predictions', type=Path,
                        help='Frozen quadratic amplitudes from the archived early fits')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.nsamp, args.slice, args._t0 = 432, 256., time.time()
    import ringdown as rd

    public = np.genfromtxt(args.public_reference, names=True)
    geometry = antenna_geometry(public)
    previous = json.loads(args.archived_fit.read_text())['reports']['public_reference']
    coherent = json.loads(args.coherent_predictions.read_text()) if args.coherent_predictions else None
    _, curves = load_calibration(args.calibration)
    source_scale_mass = previous['reference']['detector_mass_msun']
    source_scale_spin = previous['reference']['spin']
    output = {'scope': 'Local projections on the published GW250114 H1/L1 windows near the GR fit',
              'antenna_geometry': geometry, 'parity_response': parity_splits(args.fundamental, args.calibration),
              'windows': {}}
    if coherent:
        output['coherent_predictions'] = coherent
    for label, prior in previous['windows'].items():
        fit, t0 = build_public_reference_fit(rd, args, float(label), public)
        wd = R.Whitened(fit)
        linear = prior['two_pole_read_with_free_remnant']
        ref = linear['linearization']
        mass, spin = ref['mass_det_msun'], ref['spin']
        poles = kerr_poles(rd, spin, mass)
        rates = pole_rates(curves, spin, mass, (source_scale_mass/mass)**14)
        info = two_mode_information(rd, wd, poles, rates, spin, mass, geometry['inclination_ellipticity'])
        output['windows'][label] = {
            'reference': ref, 'archive_sigma_x': linear['local_sigma_x_free_remnant'],
            'polarization_projection': info,
            '440_visibility': harmonic_visibility(wd, spin, mass, poles, 'early', t0,
                                                   geometry['inclination_ellipticity'], coherent),
        }
        if coherent:
            output['windows'][label]['440_visibility_at_full_signal_reference'] = harmonic_visibility(
                wd, source_scale_spin, source_scale_mass, kerr_poles(rd, source_scale_spin, source_scale_mass),
                'full_signal_spin', t0, geometry['inclination_ellipticity'], coherent,
            )
    output['custody'] = event.custody(args)
    output['custody']['audit_file_sha256'] = R.sha(__file__)
    output['custody']['analysis_inputs_sha256'] = {
        x.name: R.sha(x) for x in (args.public_reference, args.calibration, args.fundamental, args.archived_fit)
    }
    if coherent:
        output['custody']['analysis_inputs_sha256'][args.coherent_predictions.name] = R.sha(args.coherent_predictions)
    with args.out.open('x') as f:
        json.dump(output, f, indent=2, allow_nan=False)
        f.write('\n')


if __name__ == '__main__':
    main()
