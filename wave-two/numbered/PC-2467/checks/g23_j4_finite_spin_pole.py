"""Exact-spin first-order Kerr pole shifts for the J^2 reference and J^4."""

import argparse
from functools import lru_cache
import json
from math import factorial
from pathlib import Path
import time

import numpy as np
from scipy.special import roots_legendre
import sympy as sp

from g21_j4_stationary_curvature import PONTRYAGIN, U, RicciTransport, StationaryCurvature, difference_weights
from g22_kerr_pole_mode import (
    A, E, R, TH, Geometry, KerrSectoralMode, check_mode, kerr_jet, mode_reflection, spacetime_jet,
)
from jet import LC


def pairs(z):
    return [float(z.real), float(z.imag)]


def mix_coefficients(potential, shifted_radius):
    """Hermite evaluation of the three radial orders that enter the metric."""
    orders = np.arange(len(potential))
    values = []
    for j in range(3):
        shifts = shifted_radius[:, None]**(orders[j:]-j)/[factorial(int(n-j)) for n in orders[j:]]
        values.append(shifts@potential[j:])
    return values


def mixed_horizon_metric(r, theta, a, weights, potential, ricci):
    """Reconstruct at continued r without conjugating r itself."""
    u = np.cos(theta)
    sin = np.sin(theta)
    gamma, gbar = r[:, None]+1j*a*u, r[:, None]-1j*a*u
    sigma = gamma*gbar
    j = 1j*a*sin
    r2 = r[:, None]**2
    grr = r2-2*r[:, None]+a*a
    zero, one = np.zeros_like(sigma), np.ones_like(sigma)
    h0, h1, h2 = weights
    p, pr, prr = potential
    pi0, pi1, pi2 = p@h0.T, pr@h0.T, prr@h0.T
    shear = -2*gamma/gbar**2*(gamma*pi2-2*pi1)
    cross = (2*np.sqrt(2)*gamma/(sigma*gbar**2)
             *(sigma*(pr@h1.T)-(gamma+gbar)*(p@h1.T)-j*(gamma-gbar)*pi1))
    scalar = ((p@h2.T)+2*j/gamma*(p@h1.T))/gbar**2
    c_ricci, j_ricci, trace = ricci
    cross += c_ricci
    scalar = j_ricci-4*(scalar+scalar[:, ::-1])
    cross_bar = -cross[:, ::-1]
    shear_bar = shear[:, ::-1]

    n = np.stack((-one, -sigma/grr, zero, one*a*sin**2), axis=-1)/2
    mm = np.stack((-one*j, zero, sigma, 1j*(r2+a*a)*sin), axis=-1)/(np.sqrt(2)*gamma[..., None])
    mbar = np.stack((one*j, zero, sigma, -1j*(r2+a*a)*sin), axis=-1)/(np.sqrt(2)*gbar[..., None])

    def outer(x, y):
        return x[..., :, None]*y[..., None, :]

    def symmetric(x, y):
        return outer(x, y)+outer(y, x)

    values = (scalar[..., None, None]*outer(n, n)-cross[..., None, None]*symmetric(n, mm)
              -cross_bar[..., None, None]*symmetric(n, mbar)+trace[..., None, None]*symmetric(mm, mbar)
              +shear[..., None, None]*outer(mm, mm)+shear_bar[..., None, None]*outer(mbar, mbar))
    return values


def stationary_jet(spin, power, radii, theta, *, max_ell, radial_order, transport_order, stepsize=.001):
    solution = StationaryCurvature(spin, radial_order=radial_order, max_ell=max_ell, power=power)
    centered = np.abs(radii-solution.horizon) < .48
    potential = np.empty((5, len(radii), len(solution.ell)), complex)
    for keep, center_integral in ((centered, True), (~centered, False)):
        indices = np.flatnonzero(keep)
        for start in range(0, len(indices), 8):
            idx = indices[start:start+8]
            potential[:, idx] = solution.radial(radii[idx], extended=True, horizon_centered=center_integral)

    offsets = np.arange(-3, 4)
    d0, d1, d2 = [difference_weights(offsets, order) for order in range(3)]
    t_step = stepsize
    angular_shifts = (theta[None, :]+t_step*offsets[:, None]).ravel()
    angular_grid = np.concatenate((angular_shifts, np.pi-angular_shifts[::-1]))
    u = np.cos(angular_grid)
    weights = solution.angular_harmonics(u)
    pjet = np.empty((len(radii), len(theta), 6, 4, 4), complex)
    for idx, r in enumerate(radii):
        r_step = stepsize*max(1., abs(r)/3)
        dr = r_step*offsets
        r_grid = r+dr
        p = mix_coefficients(potential[:, idx], dr)
        transport = RicciTransport(solution, transport_order, anchor=r)
        ricci = transport.evaluate_with_trace(r_grid, u)
        h = mixed_horizon_metric(r_grid, angular_grid, spin, weights, p, ricci)
        h = h[:, :len(angular_shifts)].reshape(len(offsets), len(offsets), len(theta), 4, 4)
        o = len(offsets)//2
        pjet[idx, :, 0] = h[o, o]
        pjet[idx, :, 1] = np.einsum('i,itkl->tkl', d1/r_step, h[:, o])
        pjet[idx, :, 2] = np.einsum('j,jtkl->tkl', d1/t_step, h[o])
        pjet[idx, :, 3] = np.einsum('i,itkl->tkl', d2/r_step**2, h[:, o])
        pjet[idx, :, 4] = np.einsum('i,j,ijtkl->tkl', d1/r_step, d1/t_step, h)
        pjet[idx, :, 5] = np.einsum('j,jtkl->tkl', d2/t_step**2, h[o])
    return spacetime_jet(pjet.reshape(-1, 6, 4, 4))


def action_terms(geometry, power):
    a, b, ab = frozenset('a'), frozenset('b'), frozenset('ab')
    v, u = geometry.sqrtg, geometry.sqrtgJ
    j = u[E]/v[E]
    ja, jb = (u[a]-j*v[a])/v[E], (u[b]-j*v[b])/v[E]
    linear = power*j**(power-1)*u[ab]+(1-power)*j**power*v[ab]
    quadratic = power*(power-1)*v[E]*j**(power-2)*ja*jb
    return linear, quadratic


def rigid_rotation(g):
    jacobian = np.zeros((4, 4))
    jacobian[3, 0] = 1
    return tuple(jacobian.T@piece+piece@jacobian for piece in g)


def einstein_background_read(g, h, left, bg, density):
    side = Geometry({'': g, 'b': h, 'e': bg}, ['b', 'e'], need=('G',), sqrtg0=density)
    return -np.einsum('nij,nij->n', left, side.sqrtgGup[frozenset('be')])


@lru_cache(maxsize=2)
def scalar_source(power):
    pontryagin = PONTRYAGIN.subs(U, sp.cos(TH))
    b = pontryagin**(power-1)
    expr = [pontryagin, b.diff(R), b.diff(TH), b.diff(R, 2), b.diff(R, TH), b.diff(TH, 2)]
    return sp.lambdify((R, TH, A), expr, 'numpy', cse=True)


def check_contour_ricci(mode, power, max_ell=38, radial_order=112, transport_order=80):
    """Compare the continued tensor equation directly at both sides of the keyhole."""
    points = [(.26j, 1.13), (-.106+.34j, 1.02), (-.28+.025j, .94), (-.28-.025j, 2.03),
              (.46+.9j, 1.25), (1.2+2j, .72)]
    output = []
    for offset, angle in points:
        r = np.array([mode.r_plus+offset])
        th = np.array([angle])
        g = kerr_jet(r, th, mode.spin)
        h = stationary_jet(mode.spin, power, r, th, max_ell=max_ell, radial_order=radial_order,
                           transport_order=transport_order)
        density = (r*r+(mode.spin*np.cos(th))**2)*np.sin(th)
        geometry = Geometry({'': g, 'e': h}, ['e'], need=('R',), sqrtg0=density)
        gi = geometry.gi[E]
        dg = g[1]
        connection = .5*np.einsum('nld,ndab->nlab', gi,
                                   dg.transpose(0, 2, 1, 3)+dg.transpose(0, 2, 3, 1)-dg)
        j, br, bt, brr, brt, btt = scalar_source(power)(r, th, mode.spin)
        grad = np.stack((0*br, br, bt, 0*br), axis=-1)
        hessian = -np.einsum('nlab,nl->nab', connection, grad)
        hessian[:, 1, 1] += brr
        hessian[:, 1, 2] += brt
        hessian[:, 2, 1] += brt
        hessian[:, 2, 2] += btt
        upper = np.einsum('nai,nbj,nij->nab', gi, gi, hessian)
        riemann = np.einsum('nae,nebcd->nabcd', g[0], geometry.Rud[E])
        dual = .5*np.einsum('n,abef,nep,nfq,npqcd->nabcd', density, LC, gi, gi, riemann, optimize=True)
        predicted = (power-1)/2*g[0]*j[:, None, None]**power+4*power*np.einsum('nacdb,ncd->nab', dual, upper)
        computed = geometry.Ric[frozenset('e')]
        output.append({'radius': pairs(r[0]), 'theta': angle,
                       'max_residual_over_source': float(np.max(np.abs(computed-predicted))
                                                         /np.max(np.abs(predicted)))})
    return output


def published_value(spin, overtone=0, *, m=2, table=None):
    if table is None:
        table = (Path(__file__).resolve().parents[1]/'results'/'2026-12-01-finite-spin'
                 /'lit'/f'quartic_2_plus_l{m}_m{m}_n{overtone}.txt')
        if not table.is_file():
            return None
    _, real, imag = np.loadtxt(table).T
    return np.polynomial.polynomial.polyval(spin, real+1j*imag)


def stationary_backgrounds(spin, radii, theta, config):
    return {
        power: stationary_jet(spin, power, radii, theta, max_ell=config.ell,
                              radial_order=config.radial, transport_order=config.transport,
                              stepsize=config.step)
        for power in config.powers
    }


def evaluate_panel(mode, config, *, backgrounds=None):
    radii, wr, phase = mode.contour(config.radius, config.ray_angle, config.order, config.end)
    u, wu = roots_legendre(config.angular)
    theta = np.arccos(u)
    if backgrounds is None:
        start = time.monotonic()
        backgrounds = stationary_backgrounds(mode.spin, radii, theta, config)
        print(f"Stationary jets ready in {time.monotonic()-start:.1f}s", flush=True)

    radial = np.repeat(radii, len(theta))
    angle = np.tile(theta, len(radii))
    phases = np.repeat(phase, len(theta))
    measure = np.repeat(wr, len(theta))*np.tile(wu/np.sin(theta), len(radii))
    totals = {}
    for parity in config.parity:
        denominator, rotation = 0j, 0j
        results = {p: np.zeros(3, complex) for p in config.powers}
        for i in range(0, len(radial), 320):
            panel = slice(i, i+320)
            r, th, ph, weights = radial[panel], angle[panel], phases[panel], measure[panel]
            density = (r*r+(mode.spin*np.cos(th))**2)*np.sin(th)
            kerr = kerr_jet(r, th, mode.spin)
            spatial = mode.spatial(r, th, ph, parity)
            h = spacetime_jet(spatial, mode.omega, mode.m)
            left = spacetime_jet(mode_reflection(spatial), -mode.omega, -mode.m)
            # The operator is quadratic in the Fourier frequency. Vary
            # that multiplier while holding the spatial metric mode fixed.
            step = .125
            freq_fields = []
            for offset in (step, -step):
                hs = spacetime_jet(spatial, mode.omega+offset, mode.m)
                geo = Geometry({'': kerr, 'b': hs}, ['b'], need=('G',), sqrtg0=density)
                freq_fields.append(geo.sqrtgGup[frozenset('b')])
            denominator -= np.sum(weights*np.einsum('nij,nij->n', left[0],
                                                     (freq_fields[0]-freq_fields[1])/(2*step)))
            rotation += np.sum(weights*einstein_background_read(kerr, h, left[0], rigid_rotation(kerr), density))
            direct = Geometry({'': kerr, 'a': left, 'b': h}, ['a', 'b'], need=('J',), sqrtg0=density)
            for p, background in backgrounds.items():
                correction = tuple(piece[panel] for piece in background)
                eh = einstein_background_read(kerr, h, left[0], correction, density)
                j_linear, j_quad = action_terms(direct, p)
                results[p] += [np.sum(weights*piece) for piece in (eh, j_linear, j_quad)]
        totals[str(parity)] = {'denominator': pairs(denominator), 'rigid_rotation': pairs(-rotation/denominator)}
        for p, numerators in results.items():
            parts = -numerators/denominator
            totals[str(parity)][f'J{p}'] = {'shift': pairs(np.sum(parts)), 'stationary_metric': pairs(parts[0]),
                                           'linear_density': pairs(parts[1]), 'product_of_curvatures': pairs(parts[2])}
        print(json.dumps({str(parity): totals[str(parity)]}), flush=True)
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--spin', type=float, default=.676)
    parser.add_argument('--m', type=int, default=2, choices=[2, 4], help='Sectoral harmonic with l=m')
    parser.add_argument('--overtone', type=int, default=0, choices=[0, 1, 2, 3])
    parser.add_argument('--radius', type=float, default=.22)
    parser.add_argument('--ray-angle', type=float, default=np.pi/3)
    parser.add_argument('--end', type=float, default=37)
    parser.add_argument('--order', type=int, default=12)
    parser.add_argument('--angular', type=int, default=28)
    parser.add_argument('--ell', type=int, default=32)
    parser.add_argument('--radial', type=int, default=88)
    parser.add_argument('--transport', type=int, default=66)
    parser.add_argument('--step', type=float, default=.001)
    parser.add_argument('--powers', type=int, nargs='+', default=[2, 4], choices=[2, 4])
    parser.add_argument('--parity', type=int, nargs='+', default=[1], choices=[-1, 1])
    parser.add_argument('--published-reference', type=Path, help='Published mirror-even J^2 spin-fit table')
    parser.add_argument('--out', type=Path, required=True)
    config = parser.parse_args()
    start = time.monotonic()
    mode = KerrSectoralMode(config.spin, overtone=config.overtone, m=config.m)
    reference = published_value(config.spin, config.overtone, m=config.m, table=config.published_reference)
    result = {
        'settings': {key: value for key, value in vars(config).items()
                     if key not in ('out', 'published_reference')},
        'omega_Kerr': pairs(mode.omega), 'continued_fraction_error': float(mode.cf_error),
        'vacuum_control': check_mode(mode),
        'J2_even_published_fit': pairs(reference) if reference is not None else None,
        'parities': evaluate_panel(mode, config), 'wall_seconds': time.monotonic()-start,
    }
    with config.out.open('x') as target:
        json.dump(result, target, indent=2, allow_nan=False)
        target.write('\n')


if __name__ == '__main__':
    main()
