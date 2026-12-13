"""Remove the Maxwell mode cutoff in a smeared Ricci-focus pointer model."""

import json
from math import cosh, exp, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp


VOLUME = (2 * pi)**3
HALF_WIDTH = pi / 4
CLOCK_LAG = pi / 4
SPATIAL_SIGMA = 1 / 8
CLOCK_SIGMA = 1 / 2
PHOTONS = 16
CUTOFFS = np.array([1, 2, 3, 4, 5, 6, 8, 10, 12])


def modes(cutoff):
    axis = np.arange(-cutoff, cutoff+1)
    n = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
    squared = (n*n).sum(axis=1)
    n = n[(squared > 0) & (squared <= cutoff**2)]
    frequency = np.linalg.norm(n, axis=1)
    direction = n/frequency[:, None]
    transverse = np.array([0.0, 0.0, 1.0])-direction[:, 2, None]*direction
    polar = np.linalg.norm(transverse, axis=1) == 0
    transverse[polar] = [1, 0, 0]
    transverse /= np.linalg.norm(transverse, axis=1)[:, None]
    electric = np.stack([transverse, np.cross(direction, transverse)], axis=1)
    magnetic = np.cross(direction[:, None, :], electric)
    fields = np.concatenate([electric, magnetic], axis=2)*np.sqrt(frequency[:, None, None]/(2*VOLUME))
    return n, frequency, direction, fields.reshape(-1, 6)


def time_transform(omega):
    return np.sinc(CLOCK_LAG*omega/(2*pi))**2 * np.exp(-CLOCK_SIGMA**2*omega**2/2)


def space_transform(k):
    return np.prod(np.sinc(HALF_WIDTH*k/pi), axis=-1)*np.exp(-SPATIAL_SIGMA**2*(k*k).sum(axis=-1)/2)


def stress_blocks(n, omega, fields, columns):
    """Construct the number and pair blocks against selected polarized columns."""
    pol_n = np.repeat(n, 2, axis=0)
    pol_w = np.repeat(omega, 2)
    selected_n, selected_w = pol_n[columns], pol_w[columns]
    weights = fields @ fields[columns].T
    number = weights*space_transform(pol_n[:, None]-selected_n)*time_transform(pol_w[:, None]-selected_w)
    pair = weights*space_transform(pol_n[:, None]+selected_n)*time_transform(pol_w[:, None]+selected_w)
    return number, pair


def pumps(n):
    axes = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]])
    columns = np.array([2*np.flatnonzero(np.all(n == axis, axis=1))[0] for axis in axes])
    # In the tile coordinates the detector center is one quarter wavelength along x.
    amplitude = sqrt(PHOTONS/2)*np.array([[1j, 0], [-1j, 0], [0, 1], [0, 1]])
    return columns, amplitude


def coherent_terms(n, omega, fields, clock=0):
    pump, amplitude = pumps(n)
    amplitude *= np.exp(-1j*clock)  # All occupied modes have unit frequency.
    number, pair = stress_blocks(n, omega, fields, pump)
    linear = number @ amplitude + pair @ amplitude.conj()
    mean = np.sum(amplitude.conj()*linear[pump], axis=0).real
    return mean, linear


def vacuum_sweep(n, omega, direction):
    """Sum polarized vacuum pairs using 2(1 + n_hat.m_hat)^2 for the polarization sum."""
    labels = np.searchsorted(CUTOFFS, omega)
    totals = np.zeros(len(CUTOFFS))
    shifts = np.arange(-2*CUTOFFS[-1], 2*CUTOFFS[-1]+1)
    weight = np.sinc(HALF_WIDTH*shifts/pi)**2*np.exp(-SPATIAL_SIGMA**2*shifts**2)
    for start in range(0, len(n), 128):
        stop = start+128
        selection = slice(start, stop)
        sums = omega[selection, None]+omega
        values = (1+direction[selection] @ direction.T)**2*omega[selection, None]*omega
        values *= time_transform(sums)**2
        for axis in range(3):
            values *= weight[n[selection, axis, None]+n[:, axis]-shifts[0]]
        joint = np.maximum(labels[selection, None], labels)
        totals += np.bincount(joint.ravel(), weights=values.ravel(), minlength=len(totals))
    return totals.cumsum()/(4*VOLUME**2)


def shell_upper(start, beta, shift):
    """Bound sum of |n| exp(-beta*(|n|-shift)^2) from |n| >= start."""
    last = 40
    j = np.arange(start, last+1)
    terms = (2*j+3)**3*(j+1)*np.exp(-beta*(j-shift)**2)
    # Consecutive term ratios decrease for j >= last.
    ratio = (2*last+5)**3*(last+2)/((2*last+3)**3*(last+1))*exp(-beta*(2*last+1-2*shift))
    return float(terms.sum()+terms[-1]*ratio/(1-ratio))


def tail_bounds(cutoff):
    beta = CLOCK_SIGMA**2
    vacuum = 2*exp(-2*beta*cutoff)*shell_upper(cutoff, beta, 0)*shell_upper(1, beta, 0)/VOLUME**2
    sinc_bound = min(1, (2/(CLOCK_LAG*(cutoff-1)))**4) if cutoff > 1 else 1
    coherent = (16*PHOTONS*sinc_bound/VOLUME**2
                * shell_upper(cutoff, beta+SPATIAL_SIGMA**2, 1))
    return vacuum, coherent


def characteristic_function(number, pair, mean, linear, strength):
    """Evaluate a finite quadratic unitary on displaced inputs in Bargmann form."""
    count, preparations = linear.shape
    packed_pair = count*count
    packed_linear = packed_pair+count*preparations

    def rhs(_, state):
        squeeze = state[:packed_pair].reshape(count, count)
        displacement = state[packed_pair:packed_linear].reshape(count, preparations)
        kernel = squeeze @ pair
        left = number @ squeeze
        squeeze_rate = pair+left+left.T+kernel @ squeeze
        displacement_rate = linear+number @ displacement+kernel @ displacement+squeeze @ linear.conj()
        scalar_rate = (mean+np.sum(pair*squeeze)/2
                       +np.sum(displacement*(pair @ displacement), axis=0)/2
                       +np.sum(linear.conj()*displacement, axis=0))
        return -1j*np.r_[squeeze_rate.ravel(), displacement_rate.ravel(), scalar_rate]

    initial = np.zeros(packed_linear+preparations, dtype=complex)
    solution = solve_ivp(rhs, (0, strength), initial, method="DOP853", rtol=2e-10, atol=3e-13, t_eval=[strength])
    if not solution.success:
        raise RuntimeError(solution.message)
    return np.exp(solution.y[-preparations:, -1])


def check_pointer_solver():
    """Compare against exact one-mode number and squeezing characteristic functions."""
    zero = np.zeros((1, 1))
    strength, frequency, photons, squeeze = 0.4, 0.8, 1.3, 0.7
    number = np.array([[frequency]])
    mean = np.array([frequency*photons])
    linear = np.array([[frequency*sqrt(photons)]])
    count_characteristic = characteristic_function(number, zero, mean, linear, strength)[0]
    expected_count = np.exp(photons*(np.exp(-1j*strength*frequency)-1))
    vacuum_characteristic = characteristic_function(zero, np.array([[squeeze]]), np.zeros(1), zero, strength)[0]
    expected_vacuum = 1/sqrt(cosh(strength*squeeze))
    error = max(abs(count_characteristic-expected_count), abs(vacuum_characteristic-expected_vacuum))
    assert error < 2e-10
    return float(error)


def pointer_read(cutoff, strength, analytic_vacuum):
    n, omega, _, fields = modes(cutoff)
    count = len(fields)
    number, pair = stress_blocks(n, omega, fields, np.arange(count))
    mean, linear = coherent_terms(n, omega, fields)
    characteristic = characteristic_function(number, pair, mean, linear, strength)
    direct_vacuum = np.linalg.norm(pair)**2/2
    assert abs(direct_vacuum-analytic_vacuum) < 2e-15
    variance = direct_vacuum+(abs(linear)**2).sum(axis=0)
    quadratic = 1-1j*strength*mean-strength**2*(variance+mean**2)/2
    return {
        "cutoff": cutoff, "polarized_modes": count, "strength": strength,
        "pointer_X": characteristic.real.tolist(), "pointer_Y": characteristic.imag.tolist(),
        "Y_contrast": float(characteristic.imag[0]-characteristic.imag[1]),
        "dephasing_variance_estimate": (-2*np.log(abs(characteristic))/strength**2).tolist(),
        "max_difference_from_second_order": float(np.max(abs(characteristic-quadratic))),
    }


def main():
    n, omega, direction, fields = modes(int(CUTOFFS[-1]))
    vacuum = vacuum_sweep(n, omega, direction)
    mean, displacement = coherent_terms(n, omega, fields)
    attenuation = space_transform(np.array([2, 0, 0]))*time_transform(2)
    expected = PHOTONS/VOLUME*np.array([1-attenuation, 1+attenuation])
    assert np.max(abs(mean-expected)) < 2e-15
    quarter, _ = coherent_terms(n, omega, fields, pi/2)
    quadrature, _ = coherent_terms(n, omega, fields, pi/4)
    assert np.max(abs(quarter-mean[::-1])) < 2e-15
    assert np.max(abs(quadrature-PHOTONS/VOLUME)) < 2e-15
    sweep = []
    for cutoff, vacuum_variance in zip(CUTOFFS, vacuum):
        retained = omega <= cutoff
        linear_variance = np.sum(abs(displacement[np.repeat(retained, 2)])**2, axis=0)
        vacuum_bound, coherent_bound = tail_bounds(int(cutoff))
        variance = vacuum_variance+linear_variance
        sweep.append({
            "cutoff": int(cutoff), "polarized_modes": int(2*retained.sum()),
            "vacuum_variance": float(vacuum_variance),
            "coherent_added_variance": linear_variance.tolist(),
            "stress_variance": variance.tolist(),
            "vacuum_variance_tail_bound": vacuum_bound,
            "added_variance_tail_bound_each": coherent_bound,
            "independent_pair_contrast_over_rms": float(abs(mean[0]-mean[1])/sqrt(variance.sum())),
        })
    pointers = [pointer_read(cutoff, strength, vacuum[cutoff-1])
                for cutoff, strength in ((1, 1.0), (2, 1.0), (3, 1.0), (4, 1.0), (4, 0.1))]
    print(json.dumps({
        "model": "Free Maxwell field on the fixed cubic torus of edge 2*pi; zero mode excluded",
        "units": "hbar=c=k0=1, density unit hbar*c*k0^4",
        "read": {
            "mean_photon_number_each_preparation": PHOTONS,
            "spatial_half_width": HALF_WIDTH, "clock_lag": CLOCK_LAG,
            "additional_spatial_sigma": SPATIAL_SIGMA, "additional_clock_sigma": CLOCK_SIGMA,
            "normalized_point_signal_retained": float(attenuation),
            "stress_means": mean.tolist(), "signed_mean_contrast": float(mean[0]-mean[1]),
            "quarter_period_mean_reversal": quarter.tolist(),
            "quadrature_clock_means": quadrature.tolist(),
        },
        "mode_cutoff_sweep": sweep, "controlled_qubit_reads": pointers,
        "pointer_solver_exact_controls_max_error": check_pointer_solver(),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
