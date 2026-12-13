"""Fixed-gain Maxwell scattering and a reciprocal, moving tidal clock."""

import json
from math import exp, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
from sympy import Function, Matrix, diag, diff, eye, simplify, symbols, zeros

from chronological_maxwell_focus import chronological_pointer, instantaneous_blocks, triangle_rule, vacuum_cutoffs
from quantum_maxwell_focus import CLOCK_SIGMA, HALF_WIDTH, SPATIAL_SIGMA, VOLUME, modes, pumps


GAIN = 0.1
GRAVITY_8PI = 0.08
FREQUENCY = 1.4
SPAN = (-6, 6)


def metric_identity():
    """Check the Einstein source from -∫ gamma R_00, with 8πG factored out."""
    coords = symbols("t x y z")
    gamma = Function("gamma")(*coords)
    metric = -gamma*eye(4)
    flat = diag(-1, 1, 1, 1)
    ricci = Matrix(4, 4, lambda i, j: sum(
        flat[a,a]*(diff(metric[a,i], coords[a], coords[j])
                   +diff(metric[a,j], coords[a], coords[i])
                   -diff(metric[i,j], coords[a], 2)
                   -diff(metric[a,a], coords[i], coords[j]))/2
        for a in range(4)
    ))
    einstein = ricci-flat*(flat*ricci).trace()/2
    upper = flat*einstein*flat
    laplacian = sum(diff(gamma, q, 2) for q in coords[1:])
    wanted = zeros(4)
    wanted[0,0] = laplacian
    for i in range(1,4):
        wanted[i,0] = wanted[0,i] = -diff(gamma, coords[0], coords[i])
        wanted[i,i] = diff(gamma, coords[0], 2)
    assert (upper-wanted).applyfunc(simplify) == zeros(4)
    assert all(simplify(sum(diff(upper[i,j], coords[i]) for i in range(4))) == 0
               for j in range(4))
    assert simplify(2*ricci[0,0]-laplacian-3*diff(gamma, coords[0], 2)) == 0
    return {"einstein_components": 16, "conservation_components": 4,
            "ricci_00": "(laplacian(gamma) + 3 gamma_tt)/2 after division by 8*pi*G"}


def aperture_parameters():
    axis = np.arange(-64,65)
    weight = abs(np.sinc(HALF_WIDTH*axis/pi))*np.exp(-SPATIAL_SIGMA**2*axis**2/2)
    radius_square = axis[:,None]**2+axis**2
    schur_sum = sum(weight[j]*np.sum(weight[:,None]*weight*(1+np.sqrt(radius_square+k*k))**0.5)
                    for j,k in enumerate(axis))
    envelope = np.sqrt(1+abs(axis))*np.exp(-SPATIAL_SIGMA**2*axis**2/2)
    first = 65
    ratio = sqrt((first+2)/(first+1))*exp(-SPATIAL_SIGMA**2*(2*first+1)/2)
    tail = 2*sqrt(first+1)*exp(-SPATIAL_SIGMA**2*first**2/2)/(1-ratio)
    schur = 2*(schur_sum+3*tail*(envelope.sum()+tail)**2)/VOLUME
    weights_square = weight**2
    aperture_l2 = np.sum(weights_square)**3/VOLUME
    gradient_l2 = 3*np.sum(axis**2*weights_square)*np.sum(weights_square)**2/VOLUME
    return float(schur), float(aperture_l2), float(gradient_l2)


def switch_rule():
    nodes, weights = triangle_rule(32)

    def clock(t):
        s = (t-nodes)/CLOCK_SIGMA
        w = weights*np.exp(-s*s/2)/(sqrt(2*pi)*CLOCK_SIGMA)
        return np.array([w.sum(), -(w @ s)/CLOCK_SIGMA, (w @ (s*s-1))/CLOCK_SIGMA**2])

    return clock


def frozen_pointer_sweep(clock, schur):
    assert 2*GAIN*schur/(sqrt(2*pi)*CLOCK_SIGMA) < 0.63
    rows = [chronological_pointer(cutoff, GAIN, lambda t: clock(t)[0]) for cutoff in (1,2,3,4)]
    for row in rows:
        vacuum_log = row["bare_log_pointer_real"][0]
        row["vacuum_pair_determinant_minus_one"] = float(np.expm1(-4*vacuum_log))
        row["vacuum_calibrated_Y"] = (np.exp(row["calibrated_log_visibility"])
                                      *np.sin(row["calibrated_phase"])).tolist()
        row["calibrated_signed_phase"] = row["calibrated_phase"][0]-row["calibrated_phase"][1]
    cutoffs = np.array([2,4,8,12])
    n, omega, direction, _ = modes(int(cutoffs[-1]))
    half_dressing_norm = vacuum_cutoffs(n, omega, direction, cutoffs, lambda f: 1/f**2)
    dressing = [{"cutoff": int(k), "sylvester_seed_hs_norm_squared": float(2*v)}
                for k,v in zip(cutoffs, half_dressing_norm)]
    return {"gain": GAIN, "schur_bound": schur,
            "uniform_neumann_parameter_bound": 2*GAIN*schur/(sqrt(2*pi)*CLOCK_SIGMA),
            "full_order_pointer_rows": rows, "dressing_rows": dressing}


def live_support(cutoff, clock, aperture_l2, gradient_l2):
    """Evolve a classical clock sourced by the exact cutoff Gaussian field expectation."""
    n, frequencies, _, vectors = modes(cutoff)
    frequency = np.repeat(frequencies, 2)
    count = len(frequency)
    number, pair = instantaneous_blocks(n, vectors, np.arange(count))
    columns, pump = pumps(n)
    seeds = np.zeros((count, 3), dtype=complex)
    seeds[columns,1:] = pump
    static_sum = float(np.sum(pair**2/(frequency[:,None]+frequency))/2)
    inertia = 1+1.5*GRAVITY_8PI*aperture_l2
    stiffness = FREQUENCY**2-GRAVITY_8PI*gradient_l2/2
    coupling = GRAVITY_8PI
    stiffness_bare = stiffness+2*coupling**2*static_sum
    assert stiffness > 0

    def target(t):
        return (GAIN/coupling)*clock(t)

    def pair_step(q, u, v):
        k = coupling*q
        return (-1j*(frequency[:,None]*u+k*(number@u+pair@v.conj())),
                -1j*(frequency[:,None]*v+k*(number@v+pair@u.conj())))

    def vacuum_stress(u, v):
        return np.vdot(v, number@v).real+np.sum((pair@u)*v).real

    pair_size = count**2
    initial_blocks = np.r_[np.eye(count).ravel(), np.zeros(pair_size)].astype(complex)

    def reference_rhs(t, state):
        u,v = state.reshape(2,count,count)
        return np.r_[pair_step(target(t)[0], u, v)].ravel()

    reference = solve_ivp(reference_rhs, SPAN, initial_blocks, method="DOP853", dense_output=True,
                          rtol=2e-10, atol=2e-12)
    if not reference.success:
        raise RuntimeError(reference.message)
    calibration_times = np.linspace(*SPAN, 1201)
    calibrated_force = CubicSpline(calibration_times, [
        vacuum_stress(*reference.sol(t).reshape(2,count,count)) for t in calibration_times
    ])

    def drive(t):
        q, _, acceleration = target(t)
        return inertia*acceleration+stiffness_bare*q+coupling*calibrated_force(t)

    def unpack(state):
        q,p,work = state[:3].real
        a = state[3:3+count]
        u,v = state[3+count:].reshape(2,count,count)
        return q,p,work,a,u,v

    def stress(a,u,v):
        return np.vdot(a, number@a+pair@a.conj()).real+vacuum_stress(u,v)

    def rhs(t,state):
        q,p,_,a,u,v = unpack(state)
        force = drive(t)
        a_rate = -1j*(frequency*a+coupling*q*(number@a+pair@a.conj()))
        u_rate,v_rate = pair_step(q,u,v)
        return np.r_[p/inertia, force-stiffness_bare*q-coupling*stress(a,u,v),
                     force*p/inertia,a_rate,u_rate.ravel(),v_rate.ravel()]

    def energy(state):
        q,p,_,a,u,v = unpack(state)
        free_energy = frequency @ (abs(a)**2+(abs(v)**2).sum(axis=1))
        return (p*p/(2*inertia)+stiffness_bare*q*q/2+free_energy+coupling*q*stress(a,u,v))

    times = np.linspace(*SPAN,301)
    target_curve = np.array([target(t)[0] for t in times])
    q0,v0,_ = target(SPAN[0])
    rows, curves = [], []
    for label,seed in zip(("vacuum","plus","minus"),seeds.T):
        a0 = seed*np.exp(-1j*frequency*SPAN[0])
        initial = np.r_[q0,inertia*v0,0.,a0,initial_blocks]
        solution = solve_ivp(rhs,SPAN,initial,method="DOP853",t_eval=times,rtol=1e-10,atol=8e-13)
        if not solution.success:
            raise RuntimeError(solution.message)
        q_curve = solution.y[0].real
        curve_work = solution.y[2].real
        energies = np.array([energy(state) for state in solution.y.T])
        residual = float(np.max(abs(energies-energies[0]-curve_work)))
        assert residual < 1e-7
        _,_,_,a,u,v = unpack(solution.y[:,-1])
        commutator_error = float(np.max(abs(u@u.conj().T-v@v.conj().T-np.eye(count))))
        assert commutator_error < 1e-7
        frozen = solve_ivp(
            lambda t,a: -1j*(frequency*a+coupling*target(t)[0]*(number@a+pair@a.conj())),
            SPAN,a0,method="DOP853",t_eval=[SPAN[1]],rtol=1e-10,atol=8e-13
        )
        if not frozen.success:
            raise RuntimeError(frozen.message)
        rows.append({
            "preparation": label,
            "clock_center_q_minus_vacuum_target": float(q_curve[len(times)//2]-target_curve[len(times)//2]),
            "max_clock_deviation": float(np.max(abs(q_curve-target_curve))),
            "final_coherent_field_error_from_frozen": float(np.linalg.norm(a-frozen.y[:,-1])),
            "final_vacuum_created_quanta": float(np.sum(abs(v)**2)),
            "final_drive_work": float(curve_work[-1]),
            "max_energy_minus_work_residual": residual,
            "canonical_commutator_max_error": commutator_error,
        })
        curves.append(q_curve)
    assert rows[0]["max_clock_deviation"] < 1e-8
    difference = curves[1]-curves[2]
    return {
        "cutoff": cutoff, "modes": count, "inertia": inertia, "geometric_stiffness": stiffness,
        "static_vacuum_susceptibility": static_sum, "bare_stiffness": stiffness_bare,
        "coupling": coupling, "signed_clock_contrast_at_center": float(difference[len(times)//2]),
        "peak_absolute_clock_contrast": float(np.max(abs(difference))),
        "max_lapse_perturbation_bound": float(coupling*np.max(np.abs(curves))/(2*HALF_WIDTH)**3),
        "preparations": rows,
    }


def subtracted_vacuum_force(clock):
    """Evaluate the retarded O(coupling²) vacuum force on the calibrated history."""
    cutoffs = np.array([2,4,6,8,10,12])
    n, omega, direction, _ = modes(int(cutoffs[-1]))
    nodes, weights = roots_legendre(280)
    delay, weights = 5*(nodes+1), 5*weights
    rows = []
    for center in (0.0, pi/2):
        acceleration = GAIN/GRAVITY_8PI*np.array([
            clock(center-point)[2] for point in delay
        ])
        weighted = weights*acceleration

        def kernel(frequencies):
            response = (np.sin(frequencies.ravel()[:,None]*delay) @ weighted).reshape(frequencies.shape)
            return -response/frequencies**2

        force = 2*GRAVITY_8PI**2*vacuum_cutoffs(n, omega, direction, cutoffs, kernel)
        rows.append({"clock_time": center, "force_by_cutoff": [
            {"cutoff": int(k), "force": float(value)} for k,value in zip(cutoffs,force)
        ]})
    return rows


def main():
    clock = switch_rule()
    schur, aperture_l2, gradient_l2 = aperture_parameters()
    print(json.dumps({
        "linearized_metric_check": metric_identity(),
        "aperture_norm_squared": aperture_l2,
        "aperture_gradient_norm_squared": gradient_l2,
        "prescribed_fixed_gain": frozen_pointer_sweep(clock, schur),
        "reciprocal_support": [live_support(k, clock, aperture_l2, gradient_l2) for k in (1,2)],
        "stiffness_subtracted_retarded_vacuum_force": subtracted_vacuum_force(clock),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
