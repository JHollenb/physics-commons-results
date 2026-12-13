"""Match the golden theta spectrum to the tree-level J^4 scalar exchange."""

import argparse
import json
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1, k0, roots_legendre


PRIME = 109
DISCRIMINANT_ROOT = np.sqrt(5.0)
PHI = (1+DISCRIMINANT_ROOT)/2
PERIOD = 2*np.log(PHI)
CHARACTER = (0, 1, -1, -1, 1)


class GoldenHeatTrace:
    """Nonzero heat trace averaged over the unit orbit, using Poisson inversion."""

    def __init__(self, angle_nodes, lattice_radius):
        nodes, weights = roots_legendre(angle_nodes)
        angle = nodes*PERIOD/2
        self.weights = weights/2
        axis = range(-lattice_radius, lattice_radius+1)
        labels = np.array([(a,b) for a in axis for b in axis if a or b])
        embeddings = np.array([[1, PHI], [1, -1/PHI]])
        scales = np.column_stack((np.exp(angle), np.exp(-angle)))
        self.primal = np.pi*(scales@((labels@embeddings.T)**2).T)
        self.dual = np.pi*((1/scales)@((labels@np.linalg.inv(embeddings))**2).T)

    def angular_sum(self, values):
        return float(self.weights@values.sum(axis=1))

    def heat(self, aperture):
        if aperture >= 1:
            return self.angular_sum(np.exp(-aperture*self.primal))
        return (1+self.angular_sum(np.exp(-self.dual/aperture)))/(DISCRIMINANT_ROOT*aperture)-1

    def integrated_heat(self, aperture):
        if aperture >= 1:
            return self.angular_sum(np.exp(-aperture*self.primal)/self.primal)
        dual_integral = self.angular_sum(exp1(self.dual)-exp1(self.dual/aperture))
        return (self.integrated_heat(1)-np.log(aperture)/DISCRIMINANT_ROOT
                -(1-aperture)+dual_integral/DISCRIMINANT_ROOT)

    def inverse_square_trace(self):
        # Inverse squared eigenvalues follow from pi^2 times the first heat moment.
        outer = self.angular_sum(np.exp(-self.primal)*(1/self.primal+1/self.primal**2))
        dual = self.angular_sum(np.exp(-self.dual)-self.dual*exp1(self.dual))
        return np.pi**2*(outer+(1+dual)/DISCRIMINANT_ROOT-0.5)


def norm_counts(limit):
    counts = np.zeros(limit+1, dtype=np.int64)
    for divisor in range(1, limit+1):
        counts[divisor::divisor] += CHARACTER[divisor % 5]
    return counts


def unfolded_packet(aperture, counts):
    """Independent ideal-orbit integral. Angles run from zero to twelve after unfolding."""
    norm = np.arange(1, len(counts))
    argument = (2*np.pi*aperture)*norm
    heat = (4/PERIOD)*(counts[1:]@k0(argument))
    nodes, weights = roots_legendre(PRIME)
    eigenvalues = 2*np.cosh(6*(nodes+1))[:, None]*norm[None, :]
    tail_per_mode = np.exp(-np.pi*aperture*eigenvalues)/(np.pi*eigenvalues)
    integrated = (24/PERIOD)*(weights@(tail_per_mode@counts[1:]))
    return float(heat), float(integrated)


def split_prime(counts):
    tower = Path(__file__).resolve().parent
    sys.path.insert(0, str(tower))
    from golden_bridge_solver import GoldenRing, golden_roots

    digits = 3
    modulus = PRIME**digits
    ring = GoldenRing(modulus)
    generators = ((-11,1), (10,1))
    assert ring.mul(*generators) == ring.element((-PRIME,0))
    rows = []
    for root in golden_roots(PRIME, digits):
        values = [(a+b*root) % modulus for a,b in generators]
        valuations = [int(value % PRIME == 0) for value in values]
        assert sum(valuations) == 1 and all(value % PRIME**2 for value in values)
        rows.append({'phi_mod_109_cubed':root, 'generator_values':values, 'valuations':valuations})
    assert counts[PRIME] == 2 and counts[PRIME**2] == 3
    return {'generators_in_basis_1_phi':generators, 'modulus':modulus, 'branches':rows,
            'ideal_counts_at_109_and_109_squared':[int(counts[PRIME]),int(counts[PRIME**2])]}


def first_band_density(q):
    if not 2 < q < 8:
        raise ValueError('This closed density is for the first spectral band')
    return 4/(PERIOD*np.sqrt(q*q-4))


def broadened_absorption(q, width, aperture, strength, heat, counts):
    """Finite imaginary regulator, from the unfolded resolvent rather than its cut."""
    norm = np.arange(2, len(counts))
    multiplicity = counts[2:]

    def lorentzian(y):
        return np.exp(-np.pi*aperture*y)*width/((y-q)**2+width**2)

    higher, higher_error = quad(lambda v: multiplicity@lorentzian(2*norm*np.cosh(v)), 0, 12, epsabs=1e-12)
    span = min(1.,(q-2)/2)
    lower, upper = np.arccosh((q-span)/2), np.arccosh((q+span)/2)
    first_low, low_error = quad(lambda v: lorentzian(2*np.cosh(v)), 0, lower, epsabs=1e-12)
    first_high, high_error = quad(lambda v: lorentzian(2*np.cosh(v)), upper, 12, epsabs=1e-12)

    def at_resonance(angle):
        # y=q+width*tan(angle) absorbs the narrow Cauchy measure exactly.
        y = q+width*np.tan(angle)
        return np.exp(-np.pi*aperture*y)/np.sqrt(y*y-4)

    edge = np.arctan(span/width)
    offsets = span*np.array([-0.8, -0.3, -0.05, -0.005, 0, 0.005, 0.05, 0.3, 0.8])
    first_middle, middle_error = quad(at_resonance, -edge, edge, points=np.arctan(offsets/width), epsabs=1e-12)
    prefactor = 4*strength/(PERIOD*heat)
    return prefactor*(higher+first_low+first_middle+first_high), prefactor*(
        higher_error+low_error+middle_error+high_error
    )


def synthetic_inverse(trace, counts):
    aperture = 1/PRIME
    mass_scale_squared = 5/3
    strength = 7/13
    threshold = 2*mass_scale_squared
    q = np.array([3., 5., 7.])
    absorption = strength*np.pi/trace.heat(aperture)*np.array([
        first_band_density(value)*np.exp(-np.pi*aperture*value) for value in q
    ])
    mass_scale_replay = threshold/2
    q_replay = q*mass_scale_squared/mass_scale_replay
    normalized_first, normalized_second = (
        read/first_band_density(node) for read,node in zip(absorption[:2], q_replay[:2])
    )
    inferred = np.log(normalized_first/normalized_second)/(np.pi*(q_replay[1]-q_replay[0]))
    inferred_strength = normalized_first*trace.heat(inferred)*np.exp(np.pi*inferred*q_replay[0])/np.pi
    predicted_third = (inferred_strength*np.pi/trace.heat(inferred)
                       *first_band_density(q_replay[2])*np.exp(-np.pi*inferred*q_replay[2]))
    assert abs(inferred/aperture-1) < 1e-13 and abs(inferred_strength/strength-1) < 1e-13
    assert abs(predicted_third/absorption[2]-1) < 1e-13
    broadened = []
    for width in (1/PRIME, 1/PRIME**2, 1/PRIME**3):
        value, error = broadened_absorption(q[1], width, aperture, strength, trace.heat(aperture), counts)
        broadened.append({'imaginary_regulator':width, 'value':value, 'quadrature_error_estimate':error,
                          'absolute_error_from_cut':abs(value-absorption[1])})
    assert broadened[-1]['absolute_error_from_cut'] < 1e-6
    return {
        'lowest_mass_squared_threshold':threshold,
        'timelike_momentum_squared':(q*mass_scale_squared).tolist(),
        'synthetic_absorption':absorption.tolist(),
        'recovered_mu_squared':mass_scale_replay,
        'recovered_gaussian_aperture':float(inferred),
        'recovered_gamma_squared_over_2mu_squared':float(inferred_strength),
        'held_out_third_absorption':float(predicted_third),
        'recovered_local_exchange_only':float(np.pi*inferred_strength*trace.integrated_heat(inferred)
                                               /trace.heat(inferred)),
        'finite_regulator_approach_to_middle_read':broadened,
    }


def run():
    trace = GoldenHeatTrace(PRIME, 14)
    coarse = GoldenHeatTrace(54, 11)
    counts = norm_counts(PRIME**2)
    mp.mp.dps = 45
    period = 2*mp.log(mp.phi)
    l_value = period/mp.sqrt(5)
    stieltjes_sum = sum(CHARACTER[a]*mp.stieltjes(1, mp.mpf(a)/5) for a in range(1,5))
    l_derivative = -stieltjes_sum/5-mp.log(5)*l_value
    finite_part = float((l_derivative-mp.log(4*mp.pi)*l_value)/period)
    cutoff_rows = []
    for digits in (1,2,3):
        cutoff = PRIME**(-digits)
        integrated = trace.integrated_heat(cutoff)
        remainder = integrated-np.log(1/cutoff)/DISCRIMINANT_ROOT-cutoff
        assert abs(remainder-finite_part) < 5e-12
        cutoff_rows.append({'heat_cutoff':cutoff, 'integrated_heat_trace':integrated,
                            'log_and_linear_terms_removed':float(remainder)})
    zeta_two = 2*np.pi**4/(75*DISCRIMINANT_ROOT)
    numerical_moment = trace.inverse_square_trace()
    assert abs(numerical_moment*PERIOD/zeta_two-1) < 5e-12

    profiles = []
    for aperture in (PRIME**-2, PRIME**-1, PHI**-2, 1.0):
        heat, integrated = trace.heat(aperture), trace.integrated_heat(aperture)
        exchange = np.pi*integrated/heat
        dual_error = abs(exchange-np.pi*coarse.integrated_heat(aperture)/coarse.heat(aperture))
        assert dual_error < 5e-12 and 0 < exchange < .5
        orbit_error = None
        if aperture >= 1/PRIME:
            orbit_heat, orbit_integrated = unfolded_packet(aperture, counts)
            orbit_error = max(abs(orbit_heat/heat-1),abs(orbit_integrated/integrated-1))
            assert orbit_error < 5e-12
        profiles.append({'heat_aperture':float(aperture), 'heat_trace':heat, 'heat_tail':integrated,
                         'lambda_exchange_per_gamma_squared_over_2mu_squared':float(exchange),
                         'difference_on_independent_angular_grid':float(dual_error),
                         'unfolded_max_relative_error':orbit_error})
    assert np.all(np.diff([row['lambda_exchange_per_gamma_squared_over_2mu_squared'] for row in profiles]) > 0)
    return {
        'scope':'Tree-level exchange of the declared scalar tower, with its independently specified source profile. No astrophysical measurement.',
        'physical_coupling_estimate':None,
        'angle_period':float(PERIOD),
        'flat_source_log_residue_of_averaged_heat_integral':float(1/DISCRIMINANT_ROOT),
        'flat_source_finite_part_exact_formula_value':finite_part,
        'flat_source_heat_cutoff_rows':cutoff_rows,
        'flat_source_minus_dimensionless_euclidean_exchange_slope':float(numerical_moment),
        'flat_source_minus_slope_from_zetaK_2_over_period':float(zeta_two/PERIOD),
        'normalized_gaussian_profiles':profiles,
        'first_band_synthetic_inverse':synthetic_inverse(trace, counts),
        'base_109_prime_split':split_prime(counts),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    result = run()
    with args.report.open('x') as report:
        json.dump(result, report, indent=2, allow_nan=False)
        report.write('\n')
