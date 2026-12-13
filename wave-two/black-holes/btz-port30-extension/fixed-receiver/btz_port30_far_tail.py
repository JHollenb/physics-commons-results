"""Screen far-cut residuals of the frozen BTZ compact witness (port 30).

The nested evolutions use the same midpoint kernels and frozen collector.
Results are binary64 diagnostics for selecting a cut and a proof method.
They do not enclose the time, mesh, or remaining ultraviolet error.
"""

import argparse
from fractions import Fraction
import json
from math import exp, expm1, log, pi, sqrt
from pathlib import Path

import numpy as np

import btz_row_defect_certificate as native


ROOT = Path(__file__).resolve().parent
FIELD_STEP = 25 / 6
METER_STEP = pi / (2 * native.METER_HALF_LENGTH)
PHI = (1 + sqrt(5)) / 2


def frozen_collector(results, p, carrier):
    ports = json.loads((results / "btz-mellin-tail/ports_W.json").read_text())
    port = next(entry for entry in ports if entry["index"] == 30)
    width, center = port["halfwidth"], port["center"]
    weight = np.array(port["W"])
    spacing = FIELD_STEP * width
    period = 2 * pi / spacing
    count = 2 ** max(15, (2 * len(p)).bit_length())
    z = np.fft.fftfreq(count) * period
    supported = abs(z) < 1
    inside = z[supported]
    angles = pi * np.arange(1, 9)[:, None] * inside
    profile = weight @ np.concatenate((np.cos(angles), np.sin(angles)))
    samples = np.zeros((2, count), complex)
    samples[:, supported] = profile * native.bump(inside) * np.exp(.5j * spacing * inside)
    transformed = np.fft.ifft(samples, axis=-1)[:, :len(p)] * period
    return 1j * width * carrier * np.exp(1j * center * p) * transformed


def parse_cuts(raw):
    cuts = []
    for item in raw.split(","):
        if ":" in item:
            count, field = map(int, item.split(":"))
        else:
            field = int(item)
            count = int(np.ceil(field / METER_STEP))
        modes = round(field / FIELD_STEP)
        if count < 1 or modes < 2 or abs(modes * FIELD_STEP - field) > 1e-8:
            raise ValueError(f"Cut {item} must align with the original momentum mesh")
        cuts.append((count, modes))
    if len(cuts) < 2 or any(n1 > n2 or p1 >= p2 for (n1, p1), (n2, p2) in zip(cuts, cuts[1:])):
        raise ValueError("Provide at least two nested cuts with strictly increasing field ranges")
    return cuts


def row_size(meter, field):
    return np.sqrt(np.sum(abs(meter)**2, axis=1) + np.sum(abs(field)**2, axis=1))


def first_actions(coupling, kernel, phase, meter, field):
    sends = (np.conj(meter) * phase).imag
    field_rate = coupling * ((sends @ kernel.real) + 1j * (sends @ kernel.imag))
    meter_rate = coupling * native.receive_of(field, kernel) * phase
    return meter_rate, field_rate


def advance_midpoint(coupling, kernel, phase, meter, field, m_keep, f_keep, width):
    meter_rate, field_rate = first_actions(coupling, kernel, phase, meter, field)
    meter_rate *= m_keep
    field_rate *= f_keep
    second_meter = coupling * native.receive_of(field_rate, kernel) * phase * m_keep
    return meter + width * meter_rate + width**2 / 2 * second_meter, field + width * field_rate


def separated_far_weights(model, retained_meter, retained_field):
    """Absolute action envelopes beyond both ends of the outer screen.

    After factoring out |g| switch s (A s/6)^-6, the components are the sums
    of the two sideband column norms. A decreasing lattice tail is bounded
    by its first term plus its integral.
    """
    field_start = model.bandwidth + FIELD_STEP/2
    meter_start = model.count*METER_STEP
    k = model.k[:retained_meter]
    p = model.p[:retained_field]
    assert field_start > k[-1] and meter_start > p[-1]
    field_out = np.zeros_like(k)
    meter_out = np.zeros_like(p)
    for sign in (-1,1):
        distance_f = field_start + sign*k
        # Substituting u=p+sign*k bounds the positive tail integral.
        integral_f = distance_f**-10/10 - sign*k*distance_f**-11/11
        nrm_f = np.sqrt((FIELD_STEP*field_start*distance_f**-12 + integral_f)/(2*pi))
        if sign == 1:
            nrm_f[0] = 0.
        field_out += model.norm_all[:retained_meter]*nrm_f
        distance_m = meter_start + sign*p
        meter_sum = distance_m**-12 + distance_m**-11/(11*METER_STEP)
        meter_out += model.carrier[:retained_field]*np.sqrt(
            model.gap/(2*native.METER_WAVE_SPEED*meter_start)*meter_sum)
    return field_out, meter_out


def replay(results, cuts, steps, stability=None, collector_bound=None, operator_allowance=0.):
    path, design, archive = native.load_archive(results)
    pieces = native.hermite_pieces(path, design)
    nmax, pmax = cuts[-1]
    model = native.Model(design, modes=pmax, bandwidth=pmax * FIELD_STEP, count=nmax,
                         ext_field_factor=1, ext_meter=0)
    expected = next(port for port in native.active_ports(archive, model.p[:1536], FIELD_STEP)
                    if port["index"] == 30)
    detector = frozen_collector(results, model.p, model.carrier)
    base_rows = expected["rows"][:, ::2] + 1j * expected["rows"][:, 1::2]
    match = float(np.max(np.linalg.norm(detector[:, :1536] - base_rows, axis=1)))
    if match >= 1e-11:
        raise ValueError(f"The extended collector disagrees with the frozen base: {match}")
    index = np.repeat(np.asarray(cuts), 2, axis=0)
    m_keep = model.n[None, :] < index[:, :1]
    f_keep = np.arange(pmax)[None, :] < index[:, 1:]
    meter = np.zeros((len(index), nmax), complex)
    field = np.tile(detector, (len(cuts), 1)) * f_keep
    e0 = row_size(meter, np.tile(detector, (len(cuts), 1)) * ~f_keep)
    base_width = 2 * Fraction(model.hw)
    width = base_width / steps
    dt = float(width)
    integral = np.zeros(len(index))
    golden_integral = np.zeros(len(index))
    weighted = e0.copy()
    golden_weighted = e0.copy()
    weighted_with_far = e0.copy()
    integrated_far = np.zeros(len(index))
    if stability is not None:
        proof = json.loads(stability.read_text())
        cert_rate = np.asarray([cell["upper_rate"] for cell in proof["certificate_by_time_cell"]])
        if len(cert_rate) % steps:
            raise ValueError("Choose a midpoint grid that divides the interval certificate grid")
        cert_rate = cert_rate.reshape(steps, -1).max(axis=1)[::-1]
    stepped_allowance = None
    if collector_bound is not None:
        certified_cut = round(32000 / FIELD_STEP)
        if stability is None or sum(k == certified_cut for _, k in cuts[:-1]) != 1:
            raise ValueError("The separate collector certificate is for the 32000 cut and requires stability")
        selected = next(i for i, (_, k) in enumerate(cuts) if k == certified_cut)
        selected_rows = slice(2*selected, 2*selected+2)
        cap_m, cap_f = cuts[selected]
        p_cert = json.loads(collector_bound.read_text())["ports"]
        port_cert = next(port for port in p_cert if port["index"] == 30)
        stepped_allowance = np.array([r["bound"] for r in port_cert["rows"]])
    near_meters, near_field = cuts[-2]
    far_f, far_m = separated_far_weights(model, near_meters, near_field)
    peaks = np.zeros(len(index))
    active_integral = 0.
    energy = np.minimum(index[:, :1] * METER_STEP, index[:, 1:] * FIELD_STEP)
    h = 2 * log(PHI) / energy
    m_golden = np.sqrt(-np.expm1(-h * model.k[None, :]) / (1 - PHI**-2))
    f_golden = np.sqrt(-np.expm1(-h * model.p[None, :]) / (1 - PHI**-2))
    for j in range(steps):
        t = model.center_exact + base_width / 2 - (j + Fraction(1, 2)) * width
        start, _, coef = native.piece_at(pieces, t)
        xs = native.piece_taylor(coef, start, t)
        z = model.kernel_value(xs, float(model.switch_series(float(t))[0]),
                               model.n, model.p, model.carrier)
        e = model.meter_phase_value(float(t), model.n)
        half_m, half_f = advance_midpoint(model.g, z, e, meter, field, m_keep, f_keep, dt / 2)
        rate_m, rate_f = first_actions(model.g, z, e, half_m, half_f)
        rate_m *= ~m_keep
        rate_f *= ~f_keep
        size = row_size(rate_m, rate_f)
        integral += dt * size
        golden_size = row_size(rate_m * m_golden, rate_f * f_golden)
        golden_integral += dt * golden_size
        c = native.APERTURE * xs[1] / 6
        sw = float(model.switch_series(float(t))[0])
        factor = abs(model.g) * sw * xs[1] * c**-6
        far = np.zeros(len(index))
        far[:-2] = factor*np.hypot(abs(half_m[:-2,:near_meters]) @ far_f,
                                   abs(half_f[:-2,:near_field]) @ far_m)
        integrated_far += dt*far
        peaks = np.maximum(size, peaks)
        abs_z = abs(z)
        cell_exponent = dt * abs(model.g) / 2 * sqrt(
            abs_z.sum(axis=0).max() * abs_z.sum(axis=1).max())
        active_integral += cell_exponent
        growth = exp(cell_exponent)
        forcing_scale = dt * expm1(cell_exponent) / cell_exponent if cell_exponent else dt
        weighted = growth * weighted + forcing_scale * size
        golden_weighted = growth * golden_weighted + forcing_scale * golden_size
        certified_exponent = dt*cert_rate[j] if stability is not None else cell_exponent
        certified_growth = exp(certified_exponent)
        certified_scale = dt*expm1(certified_exponent)/certified_exponent if certified_exponent else dt
        weighted_with_far = certified_growth*weighted_with_far + certified_scale*np.hypot(size,far)
        if stepped_allowance is not None:
            q_meter, q_field = m_keep[selected_rows], f_keep[selected_rows]
            m_row, f_row = meter[selected_rows], field[selected_rows]
            first_m, first_f = first_actions(model.g,z,e,m_row,f_row)
            second_m, second_f = first_actions(model.g,z,e,first_m*q_meter,first_f*q_field)

            def source_upper(acted_m, acted_f, input_m, input_f):
                observed = row_size(acted_m*~q_meter, acted_f*~q_field)
                halo = factor*np.hypot(abs(input_m[:,:cap_m]) @ far_f[:cap_m],
                                        abs(input_f[:,:cap_f]) @ far_m[:cap_f])
                return np.hypot(observed,halo) + operator_allowance*row_size(input_m,input_f)

            first = source_upper(first_m,first_f,m_row,f_row)
            second = source_upper(second_m,second_f,first_m*q_meter,first_f*q_field)
            full_operator = 2*cert_rate[j]
            local_action_error = operator_allowance*row_size(m_row,f_row)
            second += full_operator*local_action_error
            # G^3=(PGP)^3=0. For x in P, G²x-(PGP)²x=GQGx+QGPGx.
            # Include the separate difference of the exact and computed
            # projected step under the supplied operator error allowance.
            defect = dt*(first+local_action_error) + dt**2/2*(
                full_operator*first + second +
                (2*full_operator+operator_allowance)*local_action_error)
            stepped_allowance = certified_growth*stepped_allowance + defect
        meter, field = advance_midpoint(model.g, z, e, meter, field, m_keep, f_keep, dt)
    if not (np.all(golden_integral >= integral - 1e-14)
            and np.all(golden_integral <= sqrt(PHI) * integral + 1e-14)):
        raise AssertionError("Golden high-band bound must bracket the actual finite forcing")
    compared = row_size(meter - np.tile(meter[-2:], (len(cuts), 1)),
                        field - np.tile(field[-2:], (len(cuts), 1)))
    evidence = dict(
        status="measured finite midpoint screen",
        scope="frozen compact port 30; identical collector and momentum mesh on each cut",
        steps=steps, collector_base_match=match, active_exponent_finite_schur=active_integral,
        external_rate_enclosure=stability is not None,
        rows=[dict(meter_count=n, field_limit=round(k * FIELD_STEP),
                   initial_omitted_norm=e0[2*i:2*i+2].tolist(),
                   integrated_omitted_forcing=integral[2*i:2*i+2].tolist(),
                   golden_integrated_omitted_forcing=golden_integral[2*i:2*i+2].tolist(),
                   weighted_midpoint_tail=weighted[2*i:2*i+2].tolist(),
                   golden_weighted_midpoint_tail=golden_weighted[2*i:2*i+2].tolist(),
                   integrated_analytic_far_on_trial=integrated_far[2*i:2*i+2].tolist() if i+1<len(cuts) else None,
                   weighted_midpoint_tail_with_far=weighted_with_far[2*i:2*i+2].tolist() if i+1<len(cuts) else None,
                   peak_omitted_forcing=peaks[2*i:2*i+2].tolist(),
                   row_change_to_largest=compared[2*i:2*i+2].tolist())
              for i, (n, k) in enumerate(cuts)],
    )
    if stepped_allowance is not None:
        evidence["conditional_exact_midpoint_cutoff"] = dict(
            field_limit=32000, assumed_finite_kernel_error=operator_allowance,
            row_bounds=stepped_allowance.tolist(),
            frobenius_bound=float(np.linalg.norm(stepped_allowance)),
            scope="conditional on numerical envelope and arithmetic; exact time-midpoint product only",
        )
    return evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--cuts", default="65:6400,12800,19200")
    parser.add_argument("--steps", type=int, default=109)
    parser.add_argument("--stability", type=Path, help="interval rate certificate on a nested clock mesh")
    parser.add_argument("--collector-bound", type=Path, help="contour bound for the 32000 collector tail")
    parser.add_argument("--operator-allowance", type=float, default=0.,
                        help="conditional operator error for computed midpoint kernels")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.steps < 1 or not np.isfinite(args.operator_allowance) or args.operator_allowance < 0:
        parser.error("--steps must be positive and the error allowance finite and nonnegative")
    record = replay(args.results, parse_cuts(args.cuts), args.steps, args.stability,
                    args.collector_bound,args.operator_allowance)
    data = json.dumps(record, indent=2)
    if args.out:
        args.out.write_text(data + "\n")
    print(data)


if __name__ == "__main__":
    main()
