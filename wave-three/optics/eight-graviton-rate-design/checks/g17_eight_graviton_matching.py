"""Evaluate and match the independent sixteen-derivative eight-graviton contacts."""

import argparse
from itertools import combinations, product
import json
from math import prod
from pathlib import Path
import sys

import numpy as np
import sympy as sp

from g11_j4_absolute_wave_read import GoldenGaussianSource, PHI
from g15_algebraic_weyl_inversion import (
    DIGITS, MODULUS, PRIME, as_residue, golden_roots, solve_mod_prime_power,
)

from einstein_four_graviton_perturbiner import ETA, FourierJet, imaginary_109

I, Q = sp.I, sp.Rational
FULL = (1 << 8)-1
METRIC = sp.diag(-1,1,1,1)
SECTORS = {
    8: ('p+^4','p+ q+^2'),
    6: ('p+^3 p-','p- q+^2'),
    5: ('p+ q+ q-',),
    4: ('p+^2 p-^2',),
}


def multiply(left,right):
    """Multiply parameter jets, retaining each external label at most once."""
    output = {}
    for a,value_a in left.items():
        for b,value_b in right.items():
            if a & b == 0:
                output[a|b] = output.get(a|b,0)+value_a*value_b
    return output


def multijet(*polynomials):
    result = {0:1}
    for polynomial in polynomials:
        result = multiply(result,polynomial)
    return result


def mask(indices):
    return sum(1 << index for index in indices)


def planar_fixture(directions,weight_curvature=0):
    # These stencils have enough nodes for the barycentric weights to
    # annihilate the first three moments.
    weights = [Q(1+weight_curvature*t**2,prod(t-u for u in directions if u!=t)) for t in directions]
    return tuple(map(sp.sympify,directions)),tuple(weights)


def momentum(direction,weight):
    a,b = sp.re(direction),sp.im(direction)
    radius = a*a+b*b
    return weight*sp.Matrix([1+radius,-2*a,2*b,1-radius])


def invariant(momenta,indices):
    total = sum((momenta[i] for i in indices),sp.zeros(4,1))
    return -(total.T*METRIC*total)[0]


def fixture_info(directions,weights):
    momenta = [momentum(t,e) for t,e in zip(directions,weights)]
    assert all((k.T*METRIC*k)[0]==0 for k in momenta)
    assert sum(momenta,sp.zeros(4,1)) == sp.zeros(4,1)
    channels = [invariant(momenta,indices) for n in (2,3,4) for indices in combinations(range(8),n)]
    assert all(value != 0 and as_residue(value) % PRIME != 0 for value in channels)
    assert sum(int(bool(e>0)) for e in weights) == 4
    return {
        'directions':list(map(str,directions)), 'signed_weights':list(map(str,weights)),
        'all_outgoing_momenta':[[str(value) for value in vector] for vector in momenta],
        'tested_nontrivial_subsets':len(channels), 'four_leg_invariant_min_abs':str(min(map(abs,channels[-70:]))),
    }


def screen(direction,sign):
    t = direction if sign==1 else sp.conjugate(direction)
    return sp.Matrix([1-t*t,-sign*I*(1+t*t),2*t])


def linear_curvature(momentum_vector,metric_wave):
    p = METRIC*momentum_vector
    return sp.MutableDenseNDimArray(
        [sp.expand((-p[b]*p[c]*metric_wave[a,d]-p[a]*p[d]*metric_wave[b,c]
                    +p[b]*p[d]*metric_wave[a,c]+p[a]*p[c]*metric_wave[b,d])/2)
         for a,b,c,d in product(range(4),repeat=4)], (4,4,4,4))


def curvature_control():
    direction,weight = Q(2,3)+I*Q(1,4),Q(3,5)
    k = momentum(direction,weight)
    results = []
    for sign in (1,-1):
        vector = screen(direction,sign)
        polarization = sp.Matrix([0,*vector])/(1+direction*sp.conjugate(direction))
        wave = polarization*polarization.T/2
        assert (k.T*METRIC*wave).applyfunc(sp.expand) == sp.zeros(1,4)
        assert sp.expand(sp.trace(METRIC*wave)) == 0
        riemann = linear_curvature(k,wave)
        electric = sp.Matrix(3,3,lambda i,j:riemann[0,i+1,0,j+1])
        magnetic = sp.Matrix(3,3,lambda i,j:sp.expand(sum(sp.LeviCivita(j,k,l)*riemann[0,i+1,k+1,l+1]
                                                          for k,l in product(range(3),repeat=2))/2))
        measured,other = electric+sign*I*magnetic,electric-sign*I*magnetic
        expected = weight**2*vector*vector.T/2
        assert (measured-expected).applyfunc(sp.simplify)==other.applyfunc(sp.simplify)==sp.zeros(3)
        gauge_vector = sp.Matrix([0,2,-1,3])
        pure_gauge = (METRIC*k)*gauge_vector.T+gauge_vector*(METRIC*k).T
        assert linear_curvature(k,pure_gauge)==sp.MutableDenseNDimArray.zeros(4,4,4,4)
        results.append({'active_chirality':sign, 'p_and_q_single_wave_zero':
                        sp.simplify(sp.trace(measured**2))==sp.simplify(sp.trace(measured**3))==0})
    return results


def chiral_jets(directions,plus_count):
    """Remove the common product of all eight signed energy weights squared."""
    directions = tuple(map(sp.sympify,directions))
    jets = []
    for support,sign in ((range(plus_count),1),(range(plus_count,8),-1)):
        t = directions if sign==1 else tuple(map(sp.conjugate,directions))
        p = {}
        for i,j in combinations(support,2):
            p[mask((i,j))] = sp.expand((t[i]-t[j])**4/3)
        q = {}
        for i,j,k in combinations(support,3):
            q[mask((i,j,k))] = sp.expand(((t[i]-t[j])*(t[j]-t[k])*(t[k]-t[i]))**2)
        jets.extend((p,q))
    return jets


def contact_row(directions,plus_count):
    p,q,p_bar,q_bar = chiral_jets(directions,plus_count)
    terms = {
        8: ((p,p,p,p),(p,q,q)),
        6: ((p,p,p,p_bar),(p_bar,q,q)),
        5: ((p,q,q_bar),),
        4: ((p,p,p_bar,p_bar),),
    }[plus_count]
    return [sp.expand(multijet(*factors).get(FULL,0)) for factors in terms]


def chiral_matching(first,second,holdout):
    injected = {
        8: sp.Matrix([Q(2,13)+I/7,Q(-5,17)+I/11]),
        6: sp.Matrix([Q(4,11)-I/17,Q(1,7)+I/13]),
        5: sp.Matrix([Q(3,17)+2*I/19]),
        4: sp.Matrix([Q(-3,19)]),
    }
    output = {}
    reconstructed = {}
    normalized_gains = {}
    for plus_count,names in SECTORS.items():
        geometries = [first,second][:len(names)]
        design = sp.Matrix([contact_row(geometry,plus_count) for geometry in geometries])
        data = design*injected[plus_count]
        recovered = (design.inv()*data).applyfunc(sp.expand)
        assert recovered==injected[plus_count]
        residues = {
            component: solve_mod_prime_power(
                [[as_residue(value) for value in row] for row in design.tolist()],
                [as_residue(take(value)) for value in data],
                PRIME,DIGITS
            )
            for component,take in (('real',sp.re),('imaginary',sp.im))
        }
        for component,take in (('real',sp.re),('imaginary',sp.im)):
            assert residues[component] == [as_residue(take(value)) for value in recovered]
        verification_row = sp.Matrix([contact_row(holdout,plus_count)])
        held_out = sp.expand((verification_row*injected[plus_count])[0])
        assert sp.expand((verification_row*recovered)[0])==held_out
        assert all(s != 0 for s in design[:,0])
        row_scale = sp.diag(*(1/value for value in design[:,0]))
        scaled_inverse = (row_scale*design).inv()
        normalized_gains[plus_count] = sum(abs(value) for value in scaled_inverse.row(0))
        reconstructed[plus_count] = recovered
        output[str(plus_count)] = {
            'columns':names, 'design':[[str(value) for value in row] for row in design.tolist()],
            'determinant_mod_109':as_residue(design.det()) % PRIME,
            'exact_recovered':list(map(str,recovered)), 'residues_mod_109_to_fourth':residues,
            'generic_nonplanar_holdout':str(held_out), 'held_out_error':'0',
            'gain_for_first_coefficient_after_row_normalization':float(normalized_gains[plus_count]),
        }
    j4 = (2*sp.re(reconstructed[8][0])-2*sp.re(reconstructed[6][0])+reconstructed[4][0])/48**4
    sign_gain = (2*normalized_gains[8]+2*normalized_gains[6]+normalized_gains[4])/48**4
    return {'independent_real_coefficients':11, 'complex_reads':5,'real_reads':1,
            'chiral_sectors_by_number_of_plus_Weyl_legs':output,
            'recovered_J4':str(j4), 'uniform_normalized_read_error_gain_on_J4':float(sign_gain)}, j4


def coherent_crossing(contact):
    u = sp.Matrix([1,-I,0])
    v = sp.conjugate(u)
    a,b = u*u.T/2,I*v*v.T/2
    # One unit plus metric wave from each of the first four legs, and one
    # orthogonal cross metric wave from each of the other four legs.
    signals = [(a,sp.conjugate(a))]*4+[(b,sp.conjugate(b))]*4
    p,p_bar = {},{}
    for i,j in combinations(range(8),2):
        plus = sp.expand(sp.trace(signals[i][0]*signals[j][0])/3)
        minus = sp.expand(sp.trace(signals[i][1]*signals[j][1])/3)
        if plus: p[mask((i,j))] = plus
        if minus: p_bar[mask((i,j))] = minus
    assert all(sp.trace(signal[0]**3)==sp.trace(signal[1]**3)==0 for signal in signals)
    q_check = [tuple(sp.expand(sp.trace(signals[i][s]*signals[j][s]*signals[k][s]))
                     for i,j,k in combinations(range(8),3)) for s in (0,1)]
    assert all(not any(values) for values in q_check)
    assert all(sp.expand(value+p_bar[key])==0 for key,value in p.items())
    j_jet = {key:sp.expand(-48*I*value) for key,value in p.items()}
    basis = multijet(j_jet,j_jet,j_jet,j_jet)[FULL]
    assert basis == 16**4*sp.factorial(4)**2
    energies = (2,3,-1,-4,4,7,-2,-9)
    assert sum(energies[:4]) == sum(energies[4:]) == 0
    current = {
        'signed_energies_for_conserving_collinear_read':energies,
        'first_four_directions':'positive z',
        'last_four_directions':'negative z',
        'J4_template_per_product_of_energy_weights_squared':int(basis),
        'contact_under_two_opposite_signed_injections':[str(basis*contact),str(-basis*contact)],
        'all_multiparticle_singular_terms_must_be_subtracted_before_collinear_limit':True,
    }
    # A coherent superposition of chirality amplitudes uses disjoint signed
    # tags, so quartic normalization must agree with the direct real-polarization template.
    return current


def mod_complex(value,modulus):
    value = sp.sympify(value)
    if value.has(sp.Float):
        raise ValueError("Complex modular reduction requires exact coefficients")
    return (as_residue(sp.re(value))+imaginary_109(modulus)*as_residue(sp.im(value))) % modulus


def eh_tree(directions,momenta,chirality,modulus,polarization_mixes=None):
    """Generalize the archived four-leg metric-current solve to seven inputs."""
    def encode(value):
        return float(value) if modulus is None else mod_complex(value,modulus)

    def encode_screen(value):
        return complex(value) if modulus is None else mod_complex(value,modulus)

    def is_zero(value):
        return np.allclose(value,0,rtol=0,atol=2e-9) if modulus is None else not np.any(value)

    dtype = np.complex128 if modulus is None else np.int64
    k = np.array([[encode(a) for a in vector] for vector in momenta])
    jet = FourierJet((k@ETA)[:-1],modulus)
    assert is_zero(jet.reduce(k.sum(axis=0)))

    def polarized_wave(direction,sign):
        norm = 1+direction*sp.conjugate(direction)
        vector = np.array([0,*[encode_screen(u/norm) for u in screen(direction,sign)]],dtype=dtype)
        return jet.divide(np.outer(vector,vector),2)

    if polarization_mixes is None:
        polarization_mixes = [(1,0)]*len(directions)
    waves = []
    for direction,sign,(same,flipped) in zip(directions,chirality,polarization_mixes):
        wave = same*polarized_wave(direction,sign)
        if flipped:
            wave += flipped*polarized_wave(direction,-sign)
        waves.append(jet.reduce(wave))
    assert all(is_zero(jet.reduce(p@wave)) and is_zero(jet.reduce(np.trace(ETA@wave)))
               for p,wave in zip(k,waves))
    currents = np.zeros((len(jet.mode),4,4),dtype=dtype)
    currents[0] = ETA
    for i,wave in enumerate(waves[:-1]):
        currents[1 << i] = wave
    for degree in range(2,len(directions)-1):
        source = jet.equations(currents)[0]
        for subset in range(1,len(currents)-1):
            if subset.bit_count()==degree:
                total = jet.mode[subset]
                currents[subset] = jet.divide(-2*source[subset],total@ETA@total)
    reduced,ricci,harmonic = jet.equations(currents)
    assert is_zero(ricci[:-1]) and is_zero(harmonic[:-1])

    def amputate(leg):
        value = jet.reduce(np.sum(-2*reduced[-1]*(ETA@leg@ETA)))
        return complex(value) if modulus is None else int(value)

    ref = np.array([0,*[encode(sp.re(u)) for u in screen(directions[-1],1)]])
    assert is_zero(jet.reduce(k[-1]@ref))
    p = k[-1]@ETA
    ward = jet.reduce(np.outer(p,ref)+np.outer(ref,p))
    assert is_zero(amputate(ward))
    return amputate(waves[-1])


def hodges_mhv(directions,weights,removed=(0,1,2)):
    """Evaluate the Hodges determinant in the same polarization convention."""
    def angle(i,j):
        return sp.conjugate(directions[i]-directions[j])

    n = len(directions)
    matrix = sp.zeros(n)
    for i,j in combinations(range(n),2):
        square = 4*weights[i]*weights[j]*(directions[i]-directions[j])
        matrix[i,j] = matrix[j,i] = sp.cancel(square/angle(i,j))
    # Both reference angle spinors are (0,1) in the unbalanced spinor gauge.
    for i in range(n):
        matrix[i,i] = -sum(matrix[i,j] for j in range(n) if j!=i)
    a,b,c = removed
    keep = [i for i in range(n) if i not in removed]
    denominator = (angle(a,b)*angle(b,c)*angle(c,a))**2
    leg_weights = prod((2*sp.sympify(e))**(2 if j>=n-2 else -2) for j,e in enumerate(weights))
    value = leg_weights*angle(n-2,n-1)**8*matrix.extract(keep,keep).det()/denominator
    return sp.cancel(value/2**(n-2))


def einstein_reference(directions,weights):
    # Keep the tensor compiler below the integer accumulation limit.
    modulus = PRIME**2
    momenta = [momentum(t,e) for t,e in zip(directions,weights)]
    chirality = [1]*6+[-1]*2
    baseline = eh_tree(directions,momenta,chirality,modulus)
    all_equal = eh_tree(directions,momenta,[1]*8,modulus)
    assert baseline % PRIME != 0 and all_equal == 0
    direct_mhv = hodges_mhv(directions,weights)
    assert direct_mhv == hodges_mhv(directions,weights,removed=(1,3,5))
    assert mod_complex(direct_mhv,modulus) == baseline
    four_dirs,four_weights = planar_fixture((0,1,-1,2))
    four_momenta = [momentum(t,e) for t,e in zip(four_dirs,four_weights)]
    four_amplitude = hodges_mhv(four_dirs,four_weights)
    assert mod_complex(four_amplitude,modulus)==eh_tree(four_dirs,four_momenta,[1,1,-1,-1],modulus)
    p,_,p_bar,_ = chiral_jets(directions,6)
    j = {key:-24*I*value for key,value in p.items()}
    j.update({key:24*I*value for key,value in p_bar.items()})
    response = sp.expand(multijet(j,j,j,j)[FULL])*prod(e**2 for e in weights)
    calibrated = mod_complex(2*response,modulus)
    assert calibrated % PRIME != 0
    injected = Q(-3,29)
    lift = as_residue(injected) % modulus
    rows = []
    for phi in golden_roots(PRIME,2):
        tau = pow(phi,-1,modulus)
        direct = eh_tree(directions,[sp.Integer(tau)*p for p in momenta],chirality,modulus)
        assert direct==baseline*tau**2 % modulus
        design = [[1,calibrated],[tau**2 % modulus,calibrated*pow(tau,16,modulus)%modulus]]
        reads = [(baseline+lift*calibrated)%modulus,(direct+lift*design[1][1])%modulus]
        recovered = solve_mod_prime_power(design,reads,PRIME,2)
        assert recovered == [baseline,lift]
        holdout_scale = tau*tau % modulus
        extra = eh_tree(directions,[sp.Integer(holdout_scale)*p for p in momenta],chirality,modulus)
        assert extra == baseline*holdout_scale**2 % modulus
        third = (extra+lift*calibrated*pow(holdout_scale,16,modulus))%modulus
        prediction = (recovered[0]*holdout_scale**2
                      +recovered[1]*calibrated*pow(holdout_scale,16,modulus))%modulus
        assert third==prediction
        rows.append({'phi':phi,'direct_scaled_EH_tree_residue':direct,'recovered_J4':recovered[1],
                     'held_out_third_read':third})
    return {'modulus':modulus,'all_equal_chirality_tree_residue':all_equal,
            'six_two_EH_tree_residue':baseline,'gauge_replacement_residue':0,
            'four_leg_Hodges_reference':str(four_amplitude),
            'eight_leg_Hodges_reference_re_and_im':[str(sp.re(direct_mhv)),str(sp.im(direct_mhv))],
            'pure_EH_degree':2,'injected_J4_coefficient':str(injected),'branches':rows}


def fourth_order_source(directions,plus_count):
    p,_,p_bar,_ = chiral_jets(directions,plus_count)
    j = {key:-24*I*value for key,value in p.items()}
    j.update({key:24*I*value for key,value in p_bar.items()})
    return multiply(j,j),multijet(j,j,j,j)[FULL]


def golden_extrapolation_lift():
    z = as_residue(Q(1,7))
    targets = [as_residue(number) for number in (Q(-3,29),Q(2,11),Q(4,17))]
    rows = []
    for phi in golden_roots(PRIME,DIGITS):
        nodes = [pow(phi,-2*j,MODULUS) for j in range(3)]
        design = [[1,x,x*x % MODULUS] for x in nodes]
        data = [sum(a*b for a,b in zip(row,targets)) % MODULUS for row in design]
        lift = solve_mod_prime_power(design,data,PRIME,DIGITS)
        assert lift == targets
        reciprocal = [pow(1-z*x,-1,MODULUS) for x in nodes]
        denominators = prod(1-z*x for x in nodes)
        actual = solve_mod_prime_power(design,reciprocal,PRIME,DIGITS)[0]
        exact = (1+z**3*prod(nodes)*pow(denominators,-1,MODULUS)) % MODULUS
        assert actual == exact
        rows.append({'phi':phi,'squared_momentum_nodes':nodes,'recovered_series':lift,
                     'reciprocal_exact_remainder':(actual-1)%MODULUS})
    return rows


def exchange_matching(directions,weights):
    momenta = [momentum(t,e) for t,e in zip(directions,weights)]
    source = GoldenGaussianSource(1/PRIME)
    # Set mu^2 and gamma^2 to 1 in these physical units.
    k0 = float(np.sum(source.weights/source.eigenvalues))
    source_jet,local_template = fourth_order_source(directions,4)
    channels = []
    for indices in combinations(range(8),4):
        if 0 not in indices:
            continue
        labels = mask(indices)
        numerator = source_jet.get(labels,0)*source_jet.get(FULL^labels,0)
        channels.append((invariant(momenta,indices),numerator))
    assert len(channels)==35
    assert 2*sum(n for _,n in channels)==local_template
    invariants = np.array([float(s) for s,_ in channels])
    normalized_numerators = np.array([float(n/local_template) for _,n in channels])
    assert abs(normalized_numerators.sum()-.5) < 1e-14
    eta = .25
    invariants *= 2*eta/np.max(np.abs(invariants))
    nodes = PHI**(-2*np.arange(3,dtype=float))
    weights_fit = np.array([prod(-b/(a-b) for j,b in enumerate(nodes) if i!=j) for i,a in enumerate(nodes)])
    assert np.max(np.abs(weights_fit-[1-2/np.sqrt(5),-1,1+2/np.sqrt(5)])) < 1e-14
    bound = k0*np.abs(normalized_numerators).sum()*eta**3*np.prod(nodes)/np.prod(1-eta*nodes)
    normalized = [
        sum(weight*np.sum(source.weights/(source.eigenvalues-node*s))
            for s,weight in zip(invariants,normalized_numerators) if weight)
        for node in nodes
    ]
    checks = []
    for total in (.02,-.02):
        contact = total-k0/2
        reads = contact+np.array(normalized)
        estimate = float(weights_fit@reads)
        assert abs(estimate-total) <= bound+1e-13
        checks.append({'contact':contact,'true_total':total,'three_finite_momentum_reads':reads.tolist(),
                       'extrapolated_total':estimate,'error':abs(estimate-total),'uniform_bound':float(bound)})
    return {'partitions':len(channels),'absolute_invariant_fraction_of_mass_gap':eta,
            'nonzero_numerators':int(np.count_nonzero(normalized_numerators)),
            'exchange_coefficient_at_zero':k0/2,'squared_momentum_ratios':nodes.tolist(),
            'extrapolation_weights':weights_fit.tolist(),'checks':checks,
            'exact_extrapolation_mod_109_to_fourth':golden_extrapolation_lift()}


def run():
    a = planar_fixture((0,2,-1,4,-3,6,-5,8))
    b = planar_fixture((0,1,-1,3,-4,6,-8,9),1)
    c = ((0,1,I,1-I,2+I,-2-I,3-2*I,-3+2*I),
         (1,1,1,-2,Q(-23,16),Q(-7,16),Q(15,16),Q(-1,16)))
    fixtures = [fixture_info(*fixture) for fixture in (a,b,c)]
    inverse,contact = chiral_matching(a[0],b[0],c[0])
    return {
        'scope':'Local on-shell eight-graviton matching at sixteen derivatives in a fixed 4D metric frame. Simulated amplitude records and a declared scalar spectrum.',
        'physical_coupling_estimate':None,'curvature_orientation_and_gauge_controls':curvature_control(),
        'conserved_noncollinear_fixtures':fixtures,'contact_inverse':inverse,
        'coherent_crossed_polarization':coherent_crossing(contact),
        'native_einstein_reference':einstein_reference(*c),
        'golden_exchange_and_contact':exchange_matching(*a),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report',type=Path)
    args = parser.parse_args()
    result = run()
    with args.report.open('x') as output:
        json.dump(result,output,indent=2,allow_nan=False)
        output.write('\n')
