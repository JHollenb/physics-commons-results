"""Recover the absolute J^4 coefficient from two outgoing wave harmonics."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import dawsn, erf, erfc, roots_legendre

from g10_golden_j4_matching import GoldenHeatTrace, PERIOD, PHI, PRIME, norm_counts


def gaussian_pump_multiplier(y, alpha):
    """Retarded inverse at v-frequency nu, averaged over the Gaussian pump."""
    if alpha == 0:
        return 1/y
    offset = y/alpha
    return (2*dawsn(offset)+1j*np.sqrt(np.pi)*np.exp(-offset**2))/alpha


def time_domain_check():
    results = []
    # Set mu^2 and the Gaussian pump width to one for the time integrals.
    for y, nu in ((2., .4), (2., 2.), (6., 1.2), (8., 4.)):
        frequency = y/(2*nu)

        def correlation(lag):
            return np.exp(-lag**2/4)

        real = quad(correlation, 0, 26, weight='cos', wvar=frequency, epsabs=1e-13)[0]
        imag = quad(correlation, 0, 26, weight='sin', wvar=frequency, epsabs=1e-13)[0]
        retarded = (imag+1j*real)/(2*nu)
        closed = gaussian_pump_multiplier(y, 2*nu)
        assert abs(retarded-closed) < 1e-12
        results.append({'mode_Q':y, 'v_frequency':nu, 'time_integral':[retarded.real,retarded.imag],
                        'difference_from_gaussian_momentum_formula':abs(retarded-closed)})
    return results


class GoldenGaussianSource:
    """Continuous ideal-orbit sum for the normalized source in the scalar completion."""

    def __init__(self, aperture):
        nodes, weights = roots_legendre(PRIME)
        counts = norm_counts(PRIME**2)
        norms = np.nonzero(counts)[0]
        self.eigenvalues = 2*np.cosh(6*(nodes+1))[:, None]*norms
        profile = np.exp(-np.pi*aperture*self.eigenvalues)
        self.weights = (24/PERIOD)*weights[:, None]*counts[norms]*profile
        self.weights /= GoldenHeatTrace(PRIME,14).heat(aperture)
        assert abs(self.weights.sum()-1) < 5e-12

    def exchange(self, alpha, normalization):
        return normalization*np.sum(self.weights*gaussian_pump_multiplier(self.eigenvalues, alpha))


def log_scale_exchange(source, normalization):
    """Recover the static exchange by integrating the measured absorptive sideband."""
    nodes, weights = roots_legendre(PRIME)
    lower = PHI**-2
    exact = source.exchange(0,normalization)
    eigenvalues = source.eigenvalues
    probe, omega = .031, .76
    c = -probe*omega**2/2
    contact = .023
    rows = []
    for upper in (PRIME, PRIME**2, PRIME**3):
        log_low, log_high = np.log([lower, upper])
        width = log_high-log_low
        scales = np.exp(log_low+width*(1+nodes)/2)
        absorptive = []
        for scale in scales:
            harmonics = read_harmonics(probe,omega,1.,contact+exact,
                                      contact+source.exchange(scale,normalization))
            absorptive.append((harmonics[3]/(-6j*omega*c**3)).imag)
        integrated = width/np.pi*(weights@absorptive)
        closed = normalization*np.sum(source.weights/eigenvalues*(
            erf(eigenvalues/lower)-erf(eigenvalues/upper)
        ))
        missing_bound = exact*erfc(2/lower)+2*normalization/(np.sqrt(np.pi)*upper)
        assert abs(integrated-closed) < 1e-12 and 0 < exact-integrated < missing_bound
        rows.append({'scale_band':[float(lower),upper], 'integrated_absorptive_exchange':float(integrated),
                     'absolute_missing_tail':float(exact-integrated), 'tail_bound':float(missing_bound)})
    return rows


def sample_outgoing(probe, omega, averaged_kernel):
    """Apply the retarded kernel to the curvature source and differentiate the output."""
    lattice = np.arange(PRIME)
    labels = np.rint(np.fft.fftfreq(PRIME)*PRIME).astype(int)
    h_second = -probe*omega**2*np.cos(2*np.pi*lattice/PRIME)
    squared_spectrum = np.fft.ifft(h_second**2)
    field = np.fft.fft(squared_spectrum*averaged_kernel)
    outgoing = np.fft.fft(-2j*omega*labels*np.fft.ifft(h_second*field)).real
    return np.fft.ifft(outgoing)


def read_harmonics(probe, omega, pump_norm, static, sideband):
    multipliers = np.zeros(PRIME,complex)
    multipliers[0],multipliers[2],multipliers[-2] = pump_norm*np.array([static,sideband,sideband.conjugate()])
    return sample_outgoing(probe,omega,multipliers)


def remove_golden_scale_offset(source, normalization, mass_squared):
    probe, reference_omega, reference_width = .031, .76, .4
    contact = .023
    static = contact+source.exchange(0,normalization)
    synthetic_baseline = (3+2j)*1e-8
    rows = []
    for length in (1.,PHI**2,PHI**4):
        omega = reference_omega/length
        width = reference_width*length
        pump_norm = np.sqrt(np.pi)*reference_width/length**7
        c = -probe*omega**2/2
        sideband = contact+source.exchange(4*omega/(width*mass_squared),normalization)
        harmonics = read_harmonics(probe,omega,pump_norm,static,sideband)
        rows.append({'length':float(length), 'calibration':-4j*omega*c**3*pump_norm,
                     'contrast':harmonics[1]-harmonics[3]/3+synthetic_baseline})
    first, second, third = rows
    inferred = (first['contrast']-second['contrast'])/(first['calibration']-second['calibration'])
    baseline = first['contrast']-first['calibration']*inferred
    predicted_third = baseline+third['calibration']*inferred
    assert abs(inferred-static) < 2e-13
    assert abs(predicted_third-third['contrast']) < 1e-20
    return {'lengths':[row['length'] for row in rows],
            'fit_static_coefficient':[inferred.real,inferred.imag],
            'fit_common_baseline':[baseline.real,baseline.imag],
            'held_out_third_absolute_error':abs(predicted_third-third['contrast'])}


def finite_bridge_check():
    tower = Path(__file__).resolve().parent
    sys.path.insert(0, str(tower))
    from golden_bridge_solver import (
        GoldenRing, apply_kernel, golden_roots, kernel_ratios, kernel_solve, solve_mod_prime_power,
    )

    digits = 4
    modulus = PRIME**digits
    ring = GoldenRing(modulus)
    roots = golden_roots(PRIME,digits)
    ratios = kernel_ratios(ring,[0,1])
    contact_plus_static = 17
    cases = []
    for sideband_real, sideband_imag in ((-9,7), (26,-12), (0,0)):
        # Common calibrated units give d1=2 lambda_0+sideband and d3=3 sideband.
        harmonic_pair = [((2*contact_plus_static+sideband_real)%modulus,sideband_imag%modulus),
                         ((3*sideband_real)%modulus,(3*sideband_imag)%modulus)]
        mixed = apply_kernel(ring,ratios,harmonic_pair)
        recovered, count = kernel_solve(ring,ratios,mixed,roots)
        assert count == 1 and recovered == harmonic_pair
        extracted = ring.mul(ring.sub(recovered[0],ring.mul(recovered[1],(pow(3,-1,modulus),0))),
                             (pow(2,-1,modulus),0))
        assert extracted == (contact_plus_static,0)
        cases.append({'sideband':[sideband_real,sideband_imag], 'recovered_static_contrast':list(extracted)})
    dilation_rows = []
    for phi in roots:
        dilation = pow(phi,-28,modulus)
        common = 41
        measured = [(common+contact_plus_static*pow(dilation,tick,modulus))%modulus for tick in (0,1,2)]
        decoded = solve_mod_prime_power([[1,1],[1,dilation]],measured[:2],PRIME,digits)
        assert decoded == [common,contact_plus_static]
        assert (decoded[0]+decoded[1]*dilation**2)%modulus == measured[2]
        dilation_rows.append({'phi_mod_109':phi%PRIME, 'scale_multiplier_mod_109':dilation%PRIME,
                              'held_out_third_scale':measured[2]})
    return {'modulus':modulus,'golden_roots':roots,'cases':cases,'scale_offset_rows':dilation_rows}


def run():
    aperture = 1/PRIME
    source = GoldenGaussianSource(aperture)
    heat = GoldenHeatTrace(PRIME,14)
    mass_squared = 5/3
    normalization = 7/13
    static_exchange = source.exchange(0,normalization)
    heat_result = np.pi*normalization*heat.integrated_heat(aperture)/heat.heat(aperture)
    assert abs(static_exchange-heat_result) < 1e-12

    probe, omega = .031, .76
    mode_amplitude = -probe*omega**2/2
    rows = []
    for contact, width, exchange_on in ((.023,6.,False),(.023,6.,True),(.023, .4,True),(-.091,.25,True)):
        pump_norm = np.sqrt(np.pi)*width
        alpha = 4*omega/(width*mass_squared)
        exchange_strength = normalization if exchange_on else 0
        static = contact+source.exchange(0,exchange_strength)
        sideband = contact+source.exchange(alpha,exchange_strength)
        observed = read_harmonics(probe,omega,pump_norm,static,sideband)
        fundamental, third = observed[1],observed[3]
        recovered = (fundamental-third/3)/(-4j*omega*mode_amplitude**3*pump_norm)
        assert abs(recovered-static) < 2e-13
        expected_fundamental = -2j*omega*mode_amplitude**3*pump_norm*(2*static+sideband)
        assert abs(fundamental/expected_fundamental-1) < 2e-13
        rows.append({
            'local_independent_contact':contact, 'pump_width':width, 'golden_exchange_on':exchange_on,
            'static_coefficient':static, 'averaged_nonzero_sideband_per_pump_norm':[sideband.real,sideband.imag],
            'sampled_fundamental':[fundamental.real,fundamental.imag], 'sampled_third':[third.real,third.imag],
            'recovered_static_coefficient':[recovered.real,recovered.imag],
        })
    return {
        'scope':'Leading mixed fourth pump and third probe response on the flat two-pencil reference, with a retarded Gaussian-source scalar tower or a pure local contact.',
        'underlying_physical_coupling_estimate':None,
        'gaussian_source_aperture':aperture,'frozen_mass_scale_squared':mass_squared,'frozen_source_strength':normalization,
        'static_exchange_from_ideal_orbits':static_exchange,'static_exchange_from_heat_ratio':heat_result,
        'time_and_frequency_domain_retarded_checks':time_domain_check(),
        'golden_log_scale_absorption_integral':log_scale_exchange(source, normalization),
        'golden_scale_common_offset_cancellation':remove_golden_scale_offset(source, normalization,mass_squared),
        'periodic_detector_rows':rows, 'exact_base_109_replay':finite_bridge_check(),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    output = run()
    with args.report.open('x') as report:
        json.dump(output,report,indent=2,allow_nan=False)
        report.write('\n')
