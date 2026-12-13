"""Check magnetic Heisenberg–Euler indices and reconstruct the optical Hessian."""

import json

import numpy as np
from scipy.constants import alpha, elementary_charge, electron_mass, hbar, c
from scipy.integrate import quad, quad_vec

from maxwell_pulse_collision import coefficients


SCHWINGER_MAGNETIC_T = electron_mass**2 * c**2 / (elementary_charge * hbar)
MAGNETIC_SERIES = (1, 1/3, -1/45, 2/945, -1/4725, 2/93555, 0)
POWERS = ((2, 0), (0, 2), (3, 0), (1, 2), (4, 0), (2, 2), (0, 4))


def magnetic_kernels(x):
    """Renormalized combinations of f(x)=x coth(x), in small-x stable form."""
    if x < 0.075:
        first = sum(
            2*k*MAGNETIC_SERIES[k]*x**(2*k-2) for k in range(2, 6)
        )
        second = sum(
            2*k*(2*k-2)*MAGNETIC_SERIES[k]*x**(2*k-2) for k in range(2, 6)
        )
        mixed = sum(
            (2*MAGNETIC_SERIES[k]/3 - 2*(k+1)*MAGNETIC_SERIES[k+1])*x**(2*k)
            for k in range(1, 6)
        )
        return np.array([first, -second, mixed])
    decay = np.exp(-2*x)
    coth = 1 + 2*decay / (1-decay)
    csch_squared = 4*decay / (1-decay)**2
    f = x*coth
    first = coth - x*csch_squared
    second = 2*csch_squared*(f-1)
    return np.array([first/x - 2/3, first/x - second, 2*f/3 - first/x])


def magnetic_response(field):
    """Return B² L_SS / L_S and B² L_PP / L_S for a field in B_S units."""
    values, _ = quad_vec(
        lambda time: np.exp(-time) * magnetic_kernels(field*time) / time,
        0, np.inf, epsabs=1e-30, epsrel=2e-11,
    )
    ls_change, b2_lss, b2_lpp = (alpha / (2*np.pi)) * values
    ls = 1 + ls_change
    return b2_lss / ls, b2_lpp / ls


def magnetic_cone_parameters(field):
    """Return (perpendicular, parallel) angular dispersion coefficients."""
    a, d = magnetic_response(field)
    return np.array([a, d / (1+d)])


def magnetic_indices(field):
    """Evaluate the real one-loop indices for a wave normal perpendicular to B."""
    a, d = magnetic_response(field)
    perpendicular = a / (np.sqrt(1-a) * (1+np.sqrt(1-a)))
    parallel = d / (1+np.sqrt(1+d))
    weak = alpha / (30*np.pi) * field**2
    return dict(field_over_B_S=field, n_parallel_minus_one=parallel,
                n_perpendicular_minus_one=perpendicular, difference=parallel-perpendicular,
                difference_over_weak_field=(parallel-perpendicular)/weak)


def action_hessian(inv_s, inv_p, terms):
    ls = 1.0
    hessian = np.zeros((2, 2))
    for (s, p), value in zip(POWERS, terms):
        if s:
            ls += value*s*inv_s**(s-1)*inv_p**p
        if s > 1:
            hessian[0, 0] += value*s*(s-1)*inv_s**(s-2)*inv_p**p
        if s and p:
            hessian[0, 1] += value*s*p*inv_s**(s-1)*inv_p**(p-1)
        if p > 1:
            hessian[1, 1] += value*p*(p-1)*inv_s**s*inv_p**(p-2)
    hessian[1, 0] = hessian[0, 1]
    return ls, hessian


def optical_modes(optical_matrix):
    """Synthetic absolute indices and electric eigenvectors for a transverse ray."""
    a, mixing, d = optical_matrix[0, 0], optical_matrix[0, 1], optical_matrix[1, 1]
    # Solve in n^2-1 to resolve the weak-field differences.
    roots = sorted(np.roots([1-a, -a-(1-a)*d-mixing**2, a*d-mixing**2]))
    modes = []
    for shift in roots:
        index = np.sqrt(1+shift)
        wave = np.array([[a-(1-a)*shift, index*mixing], [index*mixing, d-shift]])
        values, vectors = np.linalg.eigh(wave)
        modes.append((index, vectors[:, np.argmin(np.abs(values))]))
    return modes


def reconstruct(electric, magnetic, modes):
    inputs, images = [], []
    for index, polarization in modes:
        inputs.append(polarization * [index, 1])
        images.append((index**2-1) * polarization * [1/index, 1])
    measured = np.column_stack(images) @ np.linalg.inv(np.column_stack(inputs))
    transform = np.array([[-magnetic, electric], [electric, magnetic]])
    inverse = np.linalg.inv(transform)
    return inverse.T @ measured @ inverse


def read_parallel_bias(inv_p, action):
    field = np.sqrt(inv_p)
    ls, hessian = action_hessian(0, inv_p, action)
    transform = field * np.array([[-1, 1], [1, 1]])
    modes = optical_modes(transform.T @ (hessian / ls) @ transform)
    return reconstruct(field, field, modes)


def check_biased_fields():
    actions = coefficients()[[2, 3]]
    ls_mag, h_mag = action_hessian(-0.08**2/2, 0, actions[0])
    ls_extra, h_extra = action_hessian(-0.08**2/2, 0, actions[1])
    assert ls_mag == ls_extra and np.array_equal(h_mag, h_extra)
    rows = []
    for field in (0.04, 0.08, 0.12):
        inv_p = field**2
        recovered = []
        for action in actions:
            ls, hessian = action_hessian(0, inv_p, action)
            from_modes = read_parallel_bias(inv_p, action)
            assert np.allclose(hessian/ls, from_modes, rtol=2e-8, atol=1e-11)
            log_ls, _ = quad(lambda value: read_parallel_bias(value, action)[0, 1],
                             0, inv_p, epsabs=1e-12)
            inferred_ls = np.exp(log_ls)
            assert abs(inferred_ls-ls) < 1e-11
            recovered.append(from_modes[1, 1] * inferred_ls)
        injected = 12 * (actions[1, -1] - actions[0, -1]) * inv_p**2
        recovered_fraction = (recovered[1] - recovered[0]) / injected
        assert abs(recovered_fraction-1) < 5e-5
        rows.append(dict(field_over_schwinger=field, expected_hessian_excess=injected,
                         recovered_fraction=recovered_fraction))
    return rows


def main():
    fields = (2.5/SCHWINGER_MAGNETIC_T, 0.01, 0.1, 0.3, 1, 3, 10, 20)
    magnetic = [magnetic_indices(value) for value in fields]
    assert abs(magnetic[0]["difference_over_weak_field"] - 1) < 1e-8
    log_step = 1e-4
    for field, row in zip(fields, magnetic):
        upper = magnetic_indices(field*np.exp(log_step))["difference"]
        lower = magnetic_indices(field*np.exp(-log_step))["difference"]
        row["log_slope_of_difference"] = (np.log(upper) - np.log(lower)) / (2*log_step)
    print(json.dumps({"magnetic_one_loop": magnetic, "synthetic_parallel_bias": check_biased_fields()},
                     indent=2))


if __name__ == "__main__":
    main()
