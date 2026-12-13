"""Evolve a planar vacuum pulse collision in the local, real one-loop EFT."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.constants import alpha
from scipy.fft import irfft, rfft, rfftfreq


LENGTH = 64.0
END_TIME = 18.0
GAINS = np.array([1.0, -1.0, 2.0, -2.0])
ANGLES = np.array([0.0, 45.0, 90.0])
PANEL = np.column_stack((np.cos(np.deg2rad(ANGLES)), np.sin(np.deg2rad(ANGLES))))
LAWS = ("Maxwell", "QED through F6", "QED through F8", "QED plus extra P4")
HIGHER_POWERS = ((5, 0), (3, 2), (1, 4), (6, 0), (4, 2), (2, 4), (0, 6))


def coefficients():
    """Return action coefficients with E and B in Schwinger field units."""
    normalization = 4 * alpha / np.pi
    fourth = normalization * np.array([4, 7]) / 360
    sixth = normalization * np.array([8, 13]) / 630
    eighth = normalization * np.array([48, 88, 19]) / 945
    qed = np.concatenate((fourth, sixth, eighth))
    added = qed.copy()
    added[-1] *= 2
    return np.array([np.zeros(7), np.r_[fourth, sixth, np.zeros(3)], qed, added])


def higher_qed_coefficients():
    return (4 * alpha / np.pi) * np.array([
        128/297, 1328/1485, 508/1485,
        1415168/225225, 3287552/225225, 353728/45045, 46496/75075,
    ])


def rotate(field):
    return np.stack((-field[:, 1], field[:, 0]), axis=1)


def pump_or_probe(position, amplitude, carrier):
    scaled = position / 7
    envelope = np.zeros_like(position)
    inside = np.abs(scaled) < 1
    envelope[inside] = np.exp(1 - 1 / (1 - scaled[inside] ** 2))
    return amplitude * envelope * np.cos(carrier * position)


def invariants(electric, magnetic):
    S = np.sum(electric**2 - magnetic**2, axis=1) / 2
    P = np.sum(electric * magnetic, axis=1)
    return S, P


def response(electric, magnetic, action):
    a, b, h, j, d_s, d_sp, d_p = action[:7]
    S, P = invariants(electric, magnetic)
    S2, P2 = S*S, P*P
    ls = 2*a*S + 3*h*S2 + j*P2 + 4*d_s*S2*S + 2*d_sp*S*P2
    lp = P * (2*b + 2*j*S + 2*d_sp*S2 + 4*d_p*P2)
    for (s_power, p_power), value in zip(HIGHER_POWERS, action[7:]):
        if s_power:
            ls += s_power * value * S**(s_power - 1) * P**p_power
        if p_power:
            lp += p_power * value * S**s_power * P**(p_power - 1)
    return ls[:, None, :], lp[:, None, :]


def constitutive(displacement, magnetic, action):
    # Weak fields make solving D = E + (L_S-1) E + L_P B a contraction.
    electric = displacement
    for _ in range(4):
        ls, lp = response(electric, magnetic, action)
        electric = displacement - (ls * electric + lp * magnetic)
    ls, lp = response(electric, magnetic, action)
    polarization = ls * electric + lp * magnetic
    auxiliary_change = ls * magnetic - lp * electric
    return electric, polarization, auxiliary_change


def total_energy(right, left, action, cell):
    displacement = right + left
    magnetic = rotate(right - left)
    electric, polarization, _ = constitutive(displacement, magnetic, action)
    S, P = invariants(electric, magnetic)
    a, b, h, j, d_s, d_sp, d_p = action[:7]
    lagrangian = S + a*S**2 + b*P**2 + h*S**3 + j*S*P**2
    lagrangian += d_s*S**4 + d_sp*S**2*P**2 + d_p*P**4
    for (s_power, p_power), value in zip(HIGHER_POWERS, action[7:]):
        lagrangian += value * S**s_power * P**p_power
    energy = np.sum(displacement * electric, axis=1) - lagrangian
    error = float(np.max(np.abs(displacement - electric - polarization)))
    return cell * energy.sum(axis=1), error


def evolve(position, initial_right, initial_left, action, steps):
    """Use translating Fourier coordinates for the two vacuum directions."""
    count = len(position)
    cell = LENGTH / count
    wave_number = 2 * np.pi * rfftfreq(count, cell)
    initial = np.stack((rfft(initial_right), rfft(initial_left)))
    corrections = np.zeros_like(initial)
    step = END_TIME / steps
    translation = np.array([-1.0, 1.0])[:, None, None, None] * 1j * wave_number
    derivative = 1j * wave_number
    derivative[count // 3 + 1:] = 0
    advance_half = np.exp(translation * step / 2)

    def rate(state, phase):
        right, left = irfft((initial + state) * phase, n=count)
        displacement = right + left
        magnetic = rotate(right - left)
        _, polarization, auxiliary = constitutive(displacement, magnetic, action)
        common = rotate(auxiliary)
        current = np.stack(((common + polarization) / 2, (common - polarization) / 2))
        return rfft(current) * derivative * phase.conj()

    for index in range(steps):
        phase = np.exp(translation * (index * step))
        half = phase * advance_half
        end = half * advance_half
        first = rate(corrections, phase)
        second = rate(corrections + step / 2 * first, half)
        third = rate(corrections + step / 2 * second, half)
        fourth = rate(corrections + step * third, end)
        corrections += step / 6 * (first + 2*second + 2*third + fourth)

    final_right, final_left = irfft((initial + corrections) * end, n=count)
    before, _ = total_energy(initial_right, initial_left, action, cell)
    after, constitutive_error = total_energy(final_right, final_left, action, cell)
    energy_error = np.abs((after - before) / before)
    return irfft(corrections[1], n=count), energy_error, constitutive_error


def run_panel(count, steps, amplitude):
    cell = LENGTH / count
    position = -LENGTH / 2 + cell * np.arange(count)
    zero_point = position - 9
    pump = pump_or_probe(position + 9, amplitude, 1.8)
    probe = pump_or_probe(zero_point, amplitude / 2, 2.2)
    law_index, angle_index, gain_index = np.indices((len(LAWS), len(ANGLES), len(GAINS)))
    groups = law_index.size
    polarization = PANEL[angle_index.ravel()]
    initial_right = np.zeros((groups + 1, 2, count))
    initial_right[:groups, 0] = pump
    initial_left = (polarization * GAINS[gain_index.ravel(), None])[:, :, None] * probe
    # The final row is the QED-plus-extra single-pulse control.
    initial_left = np.concatenate((initial_left, initial_left[[-1]]))
    actions = np.r_[coefficients()[law_index.ravel()], coefficients()[[-1]]].T[:, :, None]
    changes, energy_error, constitutive_error = evolve(
        position, initial_right, initial_left, actions, steps,
    )
    projected = np.sum(changes[:groups] * polarization[:, :, None], axis=1)
    projected = projected.reshape((len(LAWS), len(ANGLES), len(GAINS), count))
    weights = np.array([-1.0, 1.0, 0.5, -0.5])
    four_shot = np.einsum("j,lajn->lan", weights, projected)
    grad = irfft(1j * 2 * np.pi * rfftfreq(count, cell) * rfft(probe**3), n=count)
    template = -96 * cell * np.sum(pump**4) * grad
    measured = np.sum(four_shot * template, axis=-1) / np.dot(template, template)
    predicted = coefficients()[:, 4:] @ np.array([[1, 0.25, 0], [0, 0.25, 0], [0, 0.25, 1]])
    extracted = measured @ np.array([[1, -1, 0], [0, 4, 0], [0, -1, 1]])
    isolated = measured[3] - measured[2]
    background = measured[1]
    extra_orthogonal = four_shot[3, -1] - four_shot[2, -1]
    expected_extra = coefficients()[2, -1] * template
    extra_waveform_error = np.linalg.norm(extra_orthogonal - expected_extra) / np.linalg.norm(expected_extra)

    summary = {
        "spatial_points": count,
        "time_steps": steps,
        "peak_pump_over_schwinger_field": amplitude,
        "peak_high_probe_over_schwinger_field": amplitude,
        "predicted_angular_coefficients": predicted.tolist(),
        "fitted_angular_coefficients": measured.tolist(),
        "inferred_eight_field_coefficients": extracted.tolist(),
        "extra_signal_as_fraction_of_injected_P4": (isolated / coefficients()[2, -1]).tolist(),
        "extra_orthogonal_waveform_relative_l2_error": float(extra_waveform_error),
        "lower_order_mixing_as_fraction_of_full_qed": (background / predicted[2]).tolist(),
        "peak_four_shot_over_schwinger_field": np.max(np.abs(four_shot), axis=-1).tolist(),
        "max_relative_energy_error": float(np.max(energy_error)),
        "max_final_constitutive_residual": constitutive_error,
        "single_pulse_max_change": float(np.max(np.abs(changes[-1]))),
    }
    traces = dict(
        coordinate=zero_point, input_probe=probe, projected_shots=projected,
        four_shot=four_shot, unit_coefficient_template=template,
    )
    return summary, traces


def render_panel(output, run, traces):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, (waveform, angular) = plt.subplots(2, 1, figsize=(8.6, 6.2), layout="constrained")
    position = traces["coordinate"]
    series = traces["four_shot"][:, -1] * 1e8
    palette = ("#454554", "#9198a3", "#166a9c", "#a03922")
    waveform.axhline(0, color=palette[0], linewidth=0.8)
    waveform.plot(position, series[1], color=palette[1], linewidth=1.5, linestyle="--", label=LAWS[1])
    waveform.plot(position, series[2], color=palette[2], linewidth=1.8, label=LAWS[2])
    waveform.plot(position, series[3], color=palette[3], linewidth=1.8, label=LAWS[3])
    waveform.set(xlim=(-6, 6), ylabel=r"Four-shot field [$10^{-8} E_\mathrm{S}$]",
                 xlabel="Position within the outgoing probe", title="Orthogonal pump and probe")
    waveform.legend(frameon=False, loc="upper right", fontsize=9)

    excess = run["extra_signal_as_fraction_of_injected_P4"]
    theory_angles = np.linspace(0, 90, 181)
    angular.plot(theory_angles, np.sin(np.deg2rad(theory_angles))**4, color=palette[1],
                 linestyle="--", label=r"First order $\sin^4\theta$")
    angular.scatter(ANGLES, excess, color=palette[3], zorder=3, label="Evolved field")
    angular.set(xticks=ANGLES, xlabel="Probe angle (degrees)", ylabel="Fraction of added coefficient",
                ylim=(-0.05, 1.1), title=r"Change after adding the $P^4$ term")
    angular.legend(frameon=False, loc="upper left", fontsize=9)
    for axes in (waveform, angular):
        axes.spines[["top", "right"]].set_visible(False)
    figure.savefig(output, dpi=180)
    plt.close(figure)


def audit_higher_orders(count, steps, amplitude):
    """Check truncation leakage and an amplitude subtraction through fifth order."""
    high_terms = higher_qed_coefficients()
    qed_eight = coefficients()[2]
    qed_extra = coefficients()[3]
    laws = np.array([
        np.r_[qed_eight, np.zeros_like(high_terms)],
        np.r_[qed_eight, high_terms],
        np.r_[qed_extra, high_terms],
    ])
    gains = np.array([0.5, -0.5, 1, -1, 2, -2])
    cell = LENGTH / count
    position = -LENGTH / 2 + cell * np.arange(count)
    pump = pump_or_probe(position + 9, amplitude, 1.8)
    probe = pump_or_probe(position - 9, amplitude / 2, 2.2)
    number = len(laws) * len(gains)
    right = np.zeros((number, 2, count))
    left = np.zeros_like(right)
    right[:, 0] = pump
    left[:, 1] = np.tile(gains, len(laws))[:, None] * probe
    action = np.repeat(laws, len(gains), axis=0).T[:, :, None]
    changes, energy_error, _ = evolve(position, right, left, action, steps)
    shots = changes[:, 1].reshape(len(laws), len(gains), count)
    odd = (shots[:, ::2] - shots[:, 1::2]) / 2
    four_shot = odd[:, 2] - 2 * odd[:, 1]
    six_shot = (32 * (odd[:, 1] - 2 * odd[:, 0]) - four_shot) / 3
    grad = irfft(1j * 2 * np.pi * rfftfreq(count, cell) * rfft(probe**3), n=count)
    fifth_grad = irfft(1j * 2 * np.pi * rfftfreq(count, cell) * rfft(probe**5), n=count)
    template = -96 * cell * np.sum(pump**4) * grad
    fifth_order = -2880 * cell * np.sum(pump**6) * high_terms[-1] * fifth_grad
    estimates = np.stack((four_shot, six_shot)) @ template / np.dot(template, template)
    reference = qed_eight[-1]
    summary = {
        "spatial_points": count,
        "time_steps": steps,
        "peak_field_over_schwinger_field": amplitude,
        "higher_qed_order_bias_relative_to_P4_four_and_six_shot": (
            (estimates[:, 1] - estimates[:, 0]) / reference
        ).tolist(),
        "first_order_predicted_F12_bias_four_shot": float(
            (fifth_order @ template) / np.dot(template, template) / reference
        ),
        "recovered_injected_P4_fraction_four_and_six_shot": (
            (estimates[:, 2] - estimates[:, 1]) / reference
        ).tolist(),
        "max_relative_energy_error": float(np.max(energy_error)),
    }
    traces = dict(coordinate=position - 9, projected_shots=shots, four_shot=four_shot, six_shot=six_shot,
                  unit_coefficient_template=template, first_order_F12_contribution=fifth_order)
    return summary, traces


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--quick", action="store_true", help="run a small mechanics check")
    mode.add_argument("--higher-orders", action="store_true", help="audit the orthogonal panel through F12")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    if args.higher_orders:
        summary = {
            "laws": ["QED through F8", "QED through F12", "QED through F12 plus extra P4"],
            "signed_gains": [0.5, -0.5, 1, -1, 2, -2],
            "angle_degrees": 90, "runs": [],
        }
        for amplitude in (0.16, 0.08):
            row, traces = audit_higher_orders(512, 288, amplitude)
            row["traces"] = f"traces-higher-orders-{amplitude:.2f}.npz"
            np.savez_compressed(args.output / row["traces"], **traces)
            summary["runs"].append(row)
            print(json.dumps(row), flush=True)
        (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        return
    cases = ((256, 144, 0.16),) if args.quick else (
        (256, 144, 0.16), (512, 288, 0.16), (1024, 576, 0.16), (512, 288, 0.08),
    )
    summary = {"laws": LAWS, "angles_degrees": ANGLES.tolist(), "signed_gains": GAINS.tolist(), "runs": []}
    for count, steps, amplitude in cases:
        row, traces = run_panel(count, steps, amplitude)
        row["traces"] = f"traces-{count}-{amplitude:.2f}.npz"
        np.savez_compressed(args.output / row["traces"], **traces)
        summary["runs"].append(row)
        print(json.dumps(row), flush=True)
        if count == max(case[0] for case in cases) and amplitude == 0.16:
            render_panel(args.output / "crossed-pulse-receipt.png", row, traces)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
