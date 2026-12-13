"""Nearest-neighbor Floquet loops that agree under two different readouts."""

import argparse
import json
import os
from pathlib import Path

import numpy as np


# A sites sit at integer coordinates and B sites at cell centers offset by (-1/2, -1/2).
BONDS = ((0, 0), (1, 0), (1, 1), (0, 1))
LOOP = tuple((d, 1) for d in BONDS)
REVERSE = tuple((d, -1) for d in reversed(BONDS))
TRIVIAL_SNAPSHOTS = LOOP[:2] + REVERSE[2:]
TRIVIAL_POPULATIONS = ((BONDS[0], 1),) * 4


def bloch_hamiltonian(k, displacement):
    phase = np.exp(1j * (k @ displacement))
    h = np.zeros((len(k), 2, 2), dtype=complex)
    h[:, 1, 0] = phase
    h[:, 0, 1] = phase.conj()
    return h


def snapshots(drive, k, subdivisions):
    """Times are in units of 1/Omega, with a pi/2 pulse on each bond."""
    identity = np.broadcast_to(np.eye(2), (len(k), 2, 2))
    state = identity.copy()
    output = [state]
    for bond, sign in drive:
        h = bloch_hamiltonian(k, bond)
        for step in range(1, subdivisions + 1):
            theta = sign * np.pi * step / (2 * subdivisions)
            pulse = np.cos(theta) * identity - 1j * np.sin(theta) * h
            output.append(pulse @ state)
        state = output[-1]
    return np.array(output)


def strip(drive, width, height):
    records = []
    for origin_y in range(height):
        for origin_orbital in (0, 1):
            x, y, orbital, phase = 0, origin_y, origin_orbital, 0
            for (dx, dy), sign in drive:
                direction = 1 - 2 * orbital
                target = y + direction * dy
                if 0 <= target < height:
                    x, y, orbital = (x + direction * dx) % width, target, 1 - orbital
                    phase = (phase - sign) % 4
            records.append({"origin_y": origin_y, "origin_orbital": origin_orbital,
                            "shift_x": (x + width // 2) % width - width // 2,
                            "y": y, "orbital": orbital, "phase_quarter_turns": phase})
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("floquet-results.json"))
    args = parser.parse_args()
    axes = 2 * np.pi * np.arange(32) / 32
    k = np.array(np.meshgrid(axes, axes)).reshape(2, -1).T
    subdivisions = 8
    local_loop = snapshots(LOOP, k, subdivisions)
    reverse_loop = snapshots(REVERSE, k, subdivisions)
    trivial_sample = snapshots(TRIVIAL_SNAPSHOTS, k, subdivisions)
    trivial_population = snapshots(TRIVIAL_POPULATIONS, k, subdivisions)
    full_times = [0, 2 * subdivisions, 3 * subdivisions, 4 * subdivisions]
    checks = {"full_snapshot_error": float(np.max(np.abs(reverse_loop[full_times] - trivial_sample[full_times]))),
              "population_trace_error": float(np.max(np.abs(np.abs(local_loop)**2 - np.abs(trivial_population)**2))),
              "bulk_return_error": float(np.max(np.abs(local_loop[-1] - np.eye(2))))}
    if max(checks.values()) > 1e-12:
        raise ValueError(checks)
    phases = snapshots(LOOP, np.array([[np.pi, 0.0]]), subdivisions)
    references = snapshots(TRIVIAL_POPULATIONS, np.array([[np.pi, 0.0]]), subdivisions)
    probe_idx = subdivisions + subdivisions // 2
    probe_overlap = float(abs(np.vdot(phases[probe_idx, 0, :, 0], references[probe_idx, 0, :, 0]))**2)
    if probe_overlap > 1e-12:
        raise ValueError("The extra coherent readout should perfectly distinguish the pair")
    strip_rows = {name: strip(drive, 31, 7) for name, drive in (
        ("forward", LOOP), ("reverse", REVERSE), ("trivial_snapshot", TRIVIAL_SNAPSHOTS),
        ("trivial_populations", TRIVIAL_POPULATIONS))}
    for name, rows in strip_rows.items():
        if any(r["origin_y"] != r["y"] or r["origin_orbital"] != r["orbital"] for r in rows):
            raise ValueError(f"Unexpected transverse displacement for {name}")
        shifts = [r["shift_x"] for r in rows]
        expected = [-1, 1] + [0] * 12 if name in ("forward", "reverse") else [0] * 14
        if sorted(shifts) != sorted(expected):
            raise ValueError(f"Unexpected edge shifts for {name}: {shifts}")
    data = {"bonds": BONDS, "pulse_length_times_omega": np.pi / 2,
            "snapshot_times_times_omega": [i * np.pi / (2 * subdivisions) for i in full_times],
            "checks": checks, "coherent_probe_times_omega": 3 * np.pi / 4,
            "coherent_probe_momentum": [np.pi, 0], "coherent_probe_overlap_squared": probe_overlap,
            "strip_rows": strip_rows}
    args.out.write_text(json.dumps(data, indent=2) + "\n")
    if "MRUN_OUTBOX" in os.environ:
        from mrun import outbox

        outbox.put_file(args.out, args.out.name)
    print(checks, flush=True)


if __name__ == "__main__":
    main()
