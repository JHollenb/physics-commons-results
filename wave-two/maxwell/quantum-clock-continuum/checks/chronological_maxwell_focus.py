"""Chronological Maxwell stress pointer and its vacuum clock calibration."""

import json
from math import exp, pi

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

from quantum_maxwell_focus import (
    CLOCK_LAG, CLOCK_SIGMA, HALF_WIDTH, PHOTONS, SPATIAL_SIGMA, VOLUME,
    coherent_terms, modes, pumps, space_transform, time_transform,
)


def triangle_rule(order):
    nodes, weights = roots_legendre(order)
    positive = CLOCK_LAG*(nodes+1)/2
    return np.r_[-positive, positive], np.tile(weights*(1-positive/CLOCK_LAG)/2, 2)


def clock_tables(order, freq_step):
    """Compute the sine transforms of the clock autocorrelation and its pump harmonic."""
    clock_nodes, clock_weights = triangle_rule(28)
    difference = (clock_nodes[:, None]-clock_nodes).ravel()
    pair_weight = np.outer(clock_weights, clock_weights).ravel()
    phase = (clock_nodes[:, None]+clock_nodes).ravel()
    harmonic_weight = pair_weight*np.cos(phase)*np.exp(-CLOCK_SIGMA**2)
    nodes, weights = roots_legendre(order)
    u, weights = 4*(nodes+1), 4*weights
    gaussians = np.exp(-(u[:, None]-difference)**2/(4*CLOCK_SIGMA**2))/(2*np.sqrt(pi)*CLOCK_SIGMA)
    integrands = (weights*(gaussians @ pair_weight), weights*(gaussians @ harmonic_weight))
    frequencies = freq_step*np.arange(round(2*128/freq_step)+1)
    transformed = np.empty((len(frequencies), 2))
    for i in range(0, len(frequencies), 256):
        rows = slice(i, i+256)
        transformed[rows] = np.sin(frequencies[rows, None]*u) @ np.array(integrands).T
    autocorrelation_zero = float(
        np.exp(-difference**2/(4*CLOCK_SIGMA**2)) @ pair_weight/(2*np.sqrt(pi)*CLOCK_SIGMA)
    )

    def switch(t):
        gaussian = np.exp(-(t-clock_nodes)**2/(2*CLOCK_SIGMA**2))/(np.sqrt(2*pi)*CLOCK_SIGMA)
        return float(gaussian @ clock_weights)

    return CubicSpline(frequencies, transformed[:, 0]), CubicSpline(
        frequencies, transformed[:, 1]), autocorrelation_zero, switch


def instantaneous_blocks(n, fields, columns):
    pol_n = np.repeat(n, 2, axis=0)
    selected = pol_n[columns]
    weights = fields @ fields[columns].T
    return (weights*space_transform(pol_n[:, None]-selected),
            weights*space_transform(pol_n[:, None]+selected))


def coherent_parts(n, fields):
    occupied, alpha = pumps(n)
    number, pair = instantaneous_blocks(n, fields, occupied)
    return number @ alpha, pair @ alpha.conj()


def coherent_order(b, c, omega, sine0, sine2):
    r = np.repeat(omega, 2)[:, None]
    return (abs(b)**2*sine0(r-1)+abs(c)**2*sine0(r+1)
            +2*(b.conj()*c).real*sine2(r))


def vacuum_cutoffs(n, omega, direction, cutoffs, sine0):
    """Ordered vacuum pair sum, binned by the larger retained radius."""
    labels = np.searchsorted(cutoffs, omega)
    totals = np.zeros(len(cutoffs))
    shift = np.arange(-2*cutoffs[-1], 2*cutoffs[-1]+1)
    weight = np.sinc(HALF_WIDTH*shift/pi)**2*np.exp(-SPATIAL_SIGMA**2*shift**2)
    squared_radii, radial_labels = np.unique(np.sum(n*n, axis=1), return_inverse=True)
    radii = np.sqrt(squared_radii)
    responses = sine0(radii[:, None]+radii)
    for start in range(0, len(n), 128):
        row = slice(start, start+128)
        values = (1+direction[row] @ direction.T)**2*omega[row, None]*omega
        values *= responses[radial_labels[row, None], radial_labels]
        for axis in range(3):
            values *= weight[n[row, axis, None]+n[:, axis]-shift[0]]
        joint = np.maximum(labels[row, None], labels)
        totals += np.bincount(joint.ravel(), weights=values.ravel(), minlength=len(totals))
    return totals.cumsum()/(4*VOLUME**2)


def harmonic_control(sine0, autocorrelation_zero):
    """A nonnegative aperture with only the +/-2x harmonics producing pairs."""
    cutoffs = np.array([4, 8, 16, 32, 64, 128])
    max_cutoff = cutoffs[-1]
    harmonic, coefficient = 2, 1/4
    transverse = np.arange(-max_cutoff, max_cutoff+1)
    transverse_square = transverse[:, None]**2+transverse**2
    totals = np.zeros(len(cutoffs))
    for x in range(-max_cutoff, max_cutoff+1):
        r2 = x*x+transverse_square
        s2 = (harmonic-x)**2+transverse_square
        larger = np.maximum(r2, s2)
        valid = (r2>0) & (s2>0) & (larger<=max_cutoff**2)
        if not valid.any():
            continue
        label = np.searchsorted(cutoffs**2, larger[valid])
        r, s = np.sqrt(r2[valid]), np.sqrt(s2[valid])
        dot = x*(harmonic-x)-transverse_square[valid]
        values = r*s*(1+dot/(r*s))**2*sine0(r+s)
        totals += np.bincount(label, weights=values, minlength=len(totals))
    totals = totals.cumsum()*(2*coefficient**2)/(4*VOLUME**2)
    slope = pi*autocorrelation_zero*2*harmonic**4*coefficient**2/(15*VOLUME**2)
    return {
        "analytic_log_slope": float(slope),
        "rows": [
            {"cutoff": int(k), "bare_vacuum_phase_at_g2": float(value),
             "finite_part_after_log_subtraction": float(value-slope*np.log(k)),
             "previous_octave_slope": None if i==0 else float((value-totals[i-1])/np.log(2))}
            for i, (k, value) in enumerate(zip(cutoffs, totals))
        ],
    }


def continuum_coherent_sweep(sine0, sine2):
    """Project the pumped amplitudes onto transverse planes without choosing polarizations."""
    cutoffs = np.array([8, 12, 16, 24, 32, 40, 48, 56])
    seed, _, _, _ = modes(1)
    occupied, alpha = pumps(seed)
    axes = seed[occupied//2]
    electric = np.array([0.0, 0.0, 1.0])
    magnetic = np.cross(axes, electric)
    maximum = cutoffs[-1]
    transverse = np.arange(-maximum, maximum+1)
    yz = np.stack(np.meshgrid(transverse, transverse, indexing="ij"), axis=-1).reshape(-1, 2)
    transverse_square = (yz*yz).sum(axis=1)
    totals = np.zeros((len(cutoffs), 2))
    for x in range(-maximum, maximum+1):
        squared = x*x+transverse_square
        active = (squared>0) & (squared<=maximum**2)
        f = np.sqrt(squared[active])
        n = np.column_stack([np.full(len(f), x), yz[active]])
        direction = n/f[:, None]
        tangent = electric + np.cross(magnetic[None], direction[:, None])
        b = np.einsum("njx,jp->npx", tangent*space_transform(n[:, None]-axes)[:, :, None], alpha)
        c = np.einsum("njx,jp->npx", tangent*space_transform(n[:, None]+axes)[:, :, None], alpha.conj())
        b -= (b*direction[:, None]).sum(axis=-1)[:, :, None]*direction[:, None]
        c -= (c*direction[:, None]).sum(axis=-1)[:, :, None]*direction[:, None]
        values = f[:, None]/(4*VOLUME**2)*(
            (abs(b)**2).sum(axis=-1)*sine0(f-1)[:, None]
            +(abs(c)**2).sum(axis=-1)*sine0(f+1)[:, None]
            +2*(b.conj()*c).sum(axis=-1).real*sine2(f)[:, None]
        )
        bins = np.searchsorted(cutoffs**2, squared[active])
        for arm in range(2):
            totals[:, arm] += np.bincount(bins, weights=values[:, arm], minlength=len(cutoffs))
    totals = totals.cumsum(axis=0)
    # The polarization-summed |D_j| <= 1/2 bound uses this Gaussian shell envelope.
    last = 128
    shell = np.arange(maximum, last+1)
    envelope = (2*shell+3)**3*(shell+1)*np.exp(-SPATIAL_SIGMA**2*(shell-1)**2)
    ratio = (2*last+5)**3*(last+2)/((2*last+3)**3*(last+1))*exp(-SPATIAL_SIGMA**2*(2*last-1))
    tail = 8*PHOTONS/VOLUME**2*(envelope.sum()+envelope[-1]*ratio/(1-ratio))
    return totals, {
        "last_cutoff_tail_bound_each": float(tail),
        "rows": [{"cutoff": int(k), "coherent_phase_at_g2": q.tolist(),
                  "signed_coherent_difference": float(q[0]-q[1])}
                 for k, q in zip(cutoffs, totals)],
    }


def chronological_pointer(cutoff, gain, switch, vacuum_phase=None, coherent_phase=None, reverse=False):
    """Run the time-dependent conditional quadratic unitary, including its vacuum arm."""
    n, omega, _, fields = modes(cutoff)
    frequency = np.repeat(omega, 2)
    count = len(fields)
    number, pair = instantaneous_blocks(n, fields, np.arange(count))
    b, c = coherent_parts(n, fields)
    b, c = np.column_stack([np.zeros(count), b]), np.column_stack([np.zeros(count), c])
    occupied, alpha = pumps(n)
    alpha = np.column_stack([np.zeros(len(occupied)), alpha])
    packed_pair = count**2
    packed_linear = packed_pair+3*count

    def rhs(t, state):
        if reverse:
            t = -t
        squeeze = state[:packed_pair].reshape(count, count)
        linear = state[packed_pair:packed_linear].reshape(count, 3)
        carrier = np.exp(1j*frequency*t)
        current_number = number*carrier[:, None]*carrier.conj()
        current_pair = pair*carrier[:, None]*carrier
        source = carrier[:, None]*(b*np.exp(-1j*t)+c*np.exp(1j*t))
        mean = np.sum(alpha.conj()*source[occupied], axis=0).real
        intermediate = squeeze @ current_pair.conj()
        left = current_number @ squeeze
        squeeze_rate = current_pair+left+left.T+intermediate @ squeeze
        linear_rate = source+current_number @ linear+intermediate @ linear+squeeze @ source.conj()
        scalar_rate = (mean+np.sum(current_pair.conj()*squeeze)/2
                       +np.sum(linear*(current_pair.conj() @ linear), axis=0)/2
                       +np.sum(source.conj()*linear, axis=0))
        return -1j*gain*switch(t)*np.r_[squeeze_rate.ravel(), linear_rate.ravel(), scalar_rate]

    initial = np.zeros(packed_linear+3, dtype=complex)
    solution = solve_ivp(rhs, (-6, 6), initial, method="DOP853", t_eval=[6], rtol=2e-10, atol=2e-13)
    if not solution.success:
        raise RuntimeError(solution.message)
    logarithm = solution.y[-3:, -1]
    mean, linear = coherent_terms(n, omega, fields)
    variance = (abs(linear)**2).sum(axis=0)
    calibrated = logarithm[1:]-1j*logarithm[0].imag
    row = {
        "cutoff": cutoff, "gain": gain, "polarized_modes": count,
        "ordering": "reversed" if reverse else "chronological",
        "bare_log_pointer_real": logarithm.real.tolist(),
        "bare_log_pointer_imag": logarithm.imag.tolist(),
        "calibrated_phase": calibrated.imag.tolist(),
        "calibrated_log_visibility": calibrated.real.tolist(),
        "phase_coefficient_after_subtracting_mean": ((calibrated.imag+gain*mean)/gain**2).tolist(),
    }
    if vacuum_phase is not None:
        pair_smeared = pair*time_transform(frequency[:, None]+frequency)
        vacuum_variance = float(np.sum(pair_smeared**2)/2)
        expected = np.r_[0., -1j*gain*mean]+gain**2*(
            -np.r_[vacuum_variance, variance+vacuum_variance]/2
            +(-1j if reverse else 1j)*(vacuum_phase+np.r_[0., coherent_phase])
        )
        row["second_order_max_error"] = float(np.max(np.abs(logarithm-expected)))
    return row


def main():
    sine0, sine2, autocorrelation_zero, switch = clock_tables(1400, 0.025)
    check0, check2, check_zero, _ = clock_tables(1550, 0.04)
    probes = np.array([0.0, 1.73, 3.27, 6.42, 11.86, 27.46, 79.63, 143.45, 253.17])
    transform_error = float(max(np.max(abs(sine0(probes)-check0(probes))), np.max(abs(sine2(probes)-check2(probes)))))
    assert abs(autocorrelation_zero-check_zero) < 1e-14 and transform_error < 2e-7

    cutoffs = np.array([1, 2, 3, 4, 6, 8, 10, 12])
    n, omega, direction, fields = modes(int(cutoffs[-1]))
    vacuum = vacuum_cutoffs(n, omega, direction, cutoffs, sine0)
    b, c = coherent_parts(n, fields)
    contributions = coherent_order(b, c, omega, sine0, sine2)
    coherent = np.array([contributions[np.repeat(omega<=k, 2)].sum(axis=0) for k in cutoffs])
    high_coherent, high_report = continuum_coherent_sweep(sine0, sine2)
    assert np.max(abs(high_coherent[:2]-coherent[[5,7]])) < 2e-14
    independent, _ = continuum_coherent_sweep(check0, check2)
    high_report["independent_clock_grid_max_phase_difference"] = float(np.max(abs(independent-high_coherent)))
    shifts = np.arange(-96, 97)
    weight = np.sinc(HALF_WIDTH*shifts/pi)**2*np.exp(-SPATIAL_SIGMA**2*shifts**2)
    s0, s2, s4 = [np.sum(weight*shifts**r) for r in (0,2,4)]
    slope = pi*autocorrelation_zero*(3*s4*s0**2+6*s2**2*s0)/(15*VOLUME**2)
    pointer = [chronological_pointer(2, g, switch, vacuum[1], coherent[1]) for g in (0.2, 0.1, 0.05)]
    assert pointer[-1]["second_order_max_error"] < pointer[0]["second_order_max_error"]/30
    reversed_pointer = chronological_pointer(2, 0.05, switch, vacuum[1], coherent[1], reverse=True)
    assert reversed_pointer["second_order_max_error"] < 1e-8
    refined_pointer = chronological_pointer(3, 0.05, switch, vacuum[2], coherent[2])

    print(json.dumps({
        "model": "Chronological conditional Maxwell lapse on the fixed torus from the continuum gradiometer",
        "clock_autocorrelation_at_zero": autocorrelation_zero,
        "independent_sine_transform_max_difference": transform_error,
        "actual_aperture_log_slope": float(slope),
        "aperture_rows": [{"cutoff": int(k), "bare_vacuum_phase_at_g2": float(v),
                           "coherent_phase_at_g2": q.tolist(), "signed_coherent_difference": float(q[0]-q[1])}
                          for k, v, q in zip(cutoffs, vacuum, coherent)],
        "single_harmonic_control": harmonic_control(sine0, autocorrelation_zero),
        "coherent_continuum_sweep": high_report,
        "chronological_pointer_controls": [*pointer, reversed_pointer, refined_pointer],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
