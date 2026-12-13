"""Exact cutoff vacuum calibration and finite quantum clock–Maxwell dynamics."""

import json
from bisect import insort
from itertools import combinations_with_replacement
from math import exp, pi, sqrt

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal, eigvalsh
from scipy.sparse import coo_matrix, diags, eye, kron
from scipy.sparse.linalg import expm_multiply

from chronological_maxwell_focus import instantaneous_blocks
from maxwell_clock_backreaction import FREQUENCY, GRAVITY_8PI, aperture_parameters
from quantum_maxwell_focus import HALF_WIDTH, SPATIAL_SIGMA, VOLUME, modes, pumps


HALF_TRAVEL = 0.75
INERTIA = 8.0
COUPLING = GRAVITY_8PI
FINAL_TIME = 0.75


def pair_bound():
    axis = np.arange(-64,65)
    absolute = abs(np.sinc(HALF_WIDTH*axis/pi))*np.exp(-SPATIAL_SIGMA**2*axis**2/2)
    radius_square = axis[:,None]**2+axis**2
    partial = sum(absolute[j]*np.sum(absolute[:,None]*absolute*np.sqrt(radius_square+k*k))
                  for j,k in enumerate(axis))
    envelope = (1+abs(axis))*np.exp(-SPATIAL_SIGMA**2*axis**2/2)
    first = 65
    ratio = (first+2)/(first+1)*exp(-SPATIAL_SIGMA**2*(2*first+1)/2)
    tail = 2*(first+1)*exp(-SPATIAL_SIGMA**2*first**2/2)/(1-ratio)
    return float((partial+3*tail*(envelope.sum()+tail)**2)/VOLUME)


def vacuum_energy(frequency, number, pair, f):
    """Ground energy of the normal-ordered quadratic field, with no photon cap."""
    a = np.diag(frequency)+f*number
    b = f*pair
    p, vectors = eigh(a-b, check_finite=False)
    assert p[0] > 0
    root = (vectors*np.sqrt(p))@vectors.T
    squared = eigvalsh(root@(a+b)@root, check_finite=False)
    assert squared[0] > 0
    return float((np.sqrt(squared).sum()-np.trace(a))/2)


def riccati_energy(frequency, number, pair, f):
    """Independent fixed-point replay of the vacuum energy at a smaller cutoff."""
    a = np.diag(frequency)+f*number
    b = f*pair
    eigen, basis = eigh(a, check_finite=False)
    denominators = eigen[:,None]+eigen
    x = np.zeros_like(a)
    for iteration in range(1,30):
        update = -basis@((basis.T@(b+x@b@x)@basis)/denominators)@basis.T
        if np.linalg.norm(update-x) < 2e-15:
            x = update
            break
        x = update
    residual = float(np.linalg.norm(a@x+x@a+b+x@b@x))
    assert residual < 1e-12
    return {"energy": float(np.sum(b*x)/2), "riccati_residual": residual,
            "pair_graph_norm_bound": float(np.linalg.norm(x)), "iterations": iteration}


def operators(cutoff):
    n, omega, _, profiles = modes(cutoff)
    number, pair = instantaneous_blocks(n, profiles, np.arange(len(profiles)))
    return n, np.repeat(omega,2), number, pair


def static_counterterms():
    f = COUPLING*HALF_TRAVEL
    rows = []
    for cutoff in (1,2,3,4):
        _, frequency, number, pair = operators(cutoff)
        seed = pair/(frequency[:,None]+frequency)
        second = float(np.sum(pair*seed)/2)
        third = float(np.sum(seed*(number@seed)))
        values = [vacuum_energy(frequency,number,pair,sign*f) for sign in (1,-1)]
        row = {
            "cutoff": cutoff,
            "polarized_modes": len(frequency),
            "quadratic_coefficient_J": second,
            "cubic_coefficient": third,
            "vacuum_energy_at_positive_and_negative_endpoint": values,
            "residual_after_stiffness_at_positive_endpoint": values[0]+f*f*second,
            "odd_part_divided_by_f_cubed": (values[0]-values[1])/(2*f**3),
        }
        if cutoff <= 2:
            check = riccati_energy(frequency,number,pair,f)
            assert abs(check["energy"]-values[0]) < 1e-11
            row["independent_riccati"] = check
        rows.append(row)
    return rows


def field_fock(frequency, number, pair, ceiling):
    """Build the even-parity field Hamiltonian on a photon-truncated basis."""
    count = len(frequency)
    basis = [state for photons in range(0,ceiling+1,2)
             for state in combinations_with_replacement(range(count),photons)]
    index = {state: i for i,state in enumerate(basis)}
    length = len(basis)
    entries = [[] for _ in range(3)]
    number_targets = [np.flatnonzero(abs(number[:,j])>1e-15) for j in range(count)]
    pair_targets = [(i,j,pair[i,j]/(2 if i==j else 1))
                    for i in range(count) for j in range(i,count) if abs(pair[i,j])>1e-15]
    for col,state in enumerate(basis):
        for j in set(state):
            removed = list(state)
            removed.remove(j)
            for i in number_targets[j]:
                moved = removed.copy()
                insort(moved,i)
                entries[0].append(index[tuple(moved)])
                entries[1].append(col)
                entries[2].append(number[i,j]*sqrt(state.count(j)*(removed.count(i)+1)))
        if len(state)+2 <= ceiling:
            for i,j,weight in pair_targets:
                added = list(state)
                insort(added,i)
                insort(added,j)
                row = index[tuple(added)]
                value = weight*sqrt((state.count(i)+1)*(state.count(j)+1+(i==j)))
                entries[0].extend([row,col])
                entries[1].extend([col,row])
                entries[2].extend([value,value])
    stress = coo_matrix((entries[2],(entries[0],entries[1])),shape=(length,length)).tocsr()
    difference = stress-stress.T
    assert not difference.nnz or np.max(abs(difference.data)) < 1e-13
    free = diags([sum(frequency[j] for j in state) for state in basis],format="csr")
    return basis,index,free,stress


def field_seeds(n, basis, index):
    occupied, pumps_by_arm = pumps(n)
    seeds = np.zeros((len(basis),2),dtype=complex)
    eta = 0.6
    for arm,pump in enumerate(pumps_by_arm.T):
        profile = pump/np.linalg.norm(pump)
        seeds[0,arm] = 1/sqrt(1+eta*eta)
        for i,j in combinations_with_replacement(range(len(occupied)),2):
            seeds[index[tuple(sorted([occupied[i],occupied[j]]))],arm] = (
                eta*profile[i]*profile[j]*(1 if i==j else sqrt(2))/sqrt(1+eta*eta)
            )
    assert np.max(abs(np.linalg.norm(seeds,axis=0)-1)) < 1e-14
    return seeds


def quantum_clock(cutoff, ceiling, grid, inertia, stiffness, coupling=COUPLING):
    n, frequency, number, pair = operators(cutoff)
    basis,index,free,stress = field_fock(frequency,number,pair,ceiling)
    seeds = field_seeds(n,basis,index)
    dq = 2*HALF_TRAVEL/(grid+1)
    q = -HALF_TRAVEL+dq*np.arange(1,grid+1)
    diagonal = 1/(inertia*dq*dq)+stiffness*q*q/2
    hopping = np.full(grid-1,-0.5/(inertia*dq*dq))
    _, ground = eigh_tridiagonal(diagonal,hopping,select="i",select_range=(0,0))
    subtraction = np.array([vacuum_energy(frequency,number,pair,coupling*x) for x in q])
    clock = diags([hopping,diagonal-subtraction,hopping],[-1,0,1],format="csr")
    hamiltonian = (kron(clock,eye(len(basis)),format="csr")+kron(eye(grid),free,format="csr")
                   +coupling*kron(diags(q),stress,format="csr"))
    initial = (ground[:,0,None,None]*seeds[None,:,:]).reshape(-1,2)
    final = expm_multiply((-1j*FINAL_TIME)*hamiltonian,initial)
    position = final.reshape(grid,len(basis),2)
    means = q@(abs(position)**2).sum(axis=1)
    entropies = []
    for psi in position.transpose(2,0,1):
        density = psi@psi.conj().T
        entropies.append(float(1-np.sum(abs(density)**2)))
    residual = float(np.max(abs(np.sum(final.conj()*(hamiltonian@final),axis=0)
                               -np.sum(initial.conj()*(hamiltonian@initial),axis=0))))
    norm_error = float(np.max(abs(np.linalg.norm(final,axis=0)-1)))
    assert max(residual,norm_error) < 1e-9
    return {
        "mode_cutoff": cutoff, "photon_ceiling": ceiling, "clock_grid": grid,
        "coupling": coupling, "field_fock_dimension": len(basis), "joint_dimension": len(initial),
        "clock_means": means.tolist(), "signed_clock_contrast": float(means[0]-means[1]),
        "clock_linear_entropy": entropies, "max_energy_drift": residual, "max_norm_error": norm_error,
    }


def main():
    m_bound, aperture_l2, gradient_l2 = aperture_parameters()
    b_bound = pair_bound()
    f = COUPLING*HALF_TRAVEL
    a_lower = 1-f/(2*HALF_WIDTH)**3
    assert 2*f*m_bound < 0.48 and f*b_bound/(2*a_lower) < 0.14
    inertia = INERTIA+1.5*GRAVITY_8PI*aperture_l2
    stiffness = INERTIA*FREQUENCY**2-GRAVITY_8PI*gradient_l2/2
    rows = [quantum_clock(1,2,25,inertia,stiffness,0.0)]
    rows.extend(quantum_clock(k,cap,grid,inertia,stiffness) for k,cap,grid in
                ((1,2,25),(1,4,25),(1,4,39),(2,2,25)))
    assert abs(rows[0]["signed_clock_contrast"]) < 1e-12
    print(json.dumps({
        "model": "Bounded quantum clock and Maxwell field in the linearized reciprocal geometry",
        "half_travel": HALF_TRAVEL, "inertia": inertia, "physical_stiffness": stiffness,
        "gain_bound": f, "schur_number_upper_bound": m_bound, "schur_pair_upper_bound": b_bound,
        "neumann_parameter": 2*f*m_bound, "riccati_parameter": f*b_bound/(2*a_lower),
        "static_vacuum_calibration": static_counterterms(),
        "quantum_clock_time": FINAL_TIME, "quantum_clock_runs": rows,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
