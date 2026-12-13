"""Transfer the enclosed port-30 row error to the original signed rate witness."""

import argparse
from fractions import Fraction
import json
from math import inf, nextafter

from mpmath import iv
import numpy as np

import btz_port30_far_tail as tail
import btz_row_defect_certificate as native


def upper(x):
    return nextafter(float(x.b), inf)


def lower(x):
    return nextafter(float(x.a), -inf)


def replay_center(results):
    import btz_golden_receiver_defect as witness

    path, design, archive = native.load_archive(results)
    model = native.Model(design, ext_field_factor=1, ext_meter=0)
    meter, field = witness.collector(archive, model)
    clock = native.hermite_pieces(path, design)
    step = 2*Fraction(model.hw)/2048
    for j in range(2048):
        t = model.center_exact+Fraction(model.hw)-(j+Fraction(1,2))*step
        origin, _, coef = native.piece_at(clock,t)
        xs = native.piece_taylor(coef,origin,t)
        kernel = model.kernel_value(xs,model.switch_series(float(t))[0],model.n,model.p,model.carrier)
        phase = model.meter_phase_value(float(t),model.n)
        meter, field = native.step_exact(model.g,kernel,phase,meter,field,float(step))
    rows = meter, field
    covariance = witness.inner(rows,rows)/2
    transfer = witness.inner(rows,witness.launch(model))
    receipt, overlap = witness.bell_reads(covariance,transfer,np.eye(2))
    return dict(
        scope="archive port 30 using the frozen 2048-step base",
        covariance=covariance.tolist(),transfer=transfer.tolist(),
        receipt=float(receipt),bell_overlap=float(overlap),
        finite_center_entry_allowance=5e-7,
        interval_rate_lower_bits=witness.signed_witness_lower(covariance,transfer,5e-7,5e-7),
        native_generator_sha256=native.sha(native.__file__),
        archive_sha256=native.sha(results/"btz-outgoing-field-recovery.json"),
    )


def certify(results):
    iv.dps = 40
    evidence = results/"btz-mellin-tail"
    trial_path = evidence/"port30-continuous.json"
    arithmetic_path = evidence/"port30-arithmetic.json"
    center_path = evidence/"port30-finite-witness.json"
    trial = json.loads(trial_path.read_text())
    arithmetic = json.loads(arithmetic_path.read_text())
    center = json.loads(center_path.read_text())
    expected_settings = dict(field=32000, outer=48000, step="0.0018", nodes=58, degree=18,
                             rho=3., gold_power=3, reference_steps=16384)
    assert all(trial["settings"][key]==value for key, value in expected_settings.items())
    assert trial["complete"] and trial["processed_cells"]==trial["total_cells"]
    assert trial["code_sha256"]==arithmetic["continuous_source_sha256"]
    assert arithmetic["operator"]["summed_retained_and_screen_allowance_per_switch"] < (
        trial["assumed_kernel_norm_error_per_switch"])
    assert max(arithmetic["collector"]["finite_collector_error_bound"]) < (
        trial["assumed_per_row_finite_collector_error"])
    assert arithmetic["gauss"]["relative_weight_error"] < 1e-10

    _, design, archive = native.load_archive(results)
    base = next(r for r in archive["records"] if (
        r["modes"], r["cutoff"], r["compactness"], r["meter_modes"], r["steps"]
    )==(1536, 6400, .02, 65, 2048))
    witness = base["bound_witness"]
    assert (witness["center"],witness["halfwidth"],witness["strategy"])==(
        .246,.023,"creation penalty 0.3")
    choi, = witness["channel"]["success_choi_by_bin"]["real"]
    receipt = sum(iv.mpf(choi[k][k]) for k in range(4))
    overlap = sum(iv.mpf(choi[j][k]) for j in (0,3) for k in (0,3))/2
    assert abs(float(receipt.mid)-witness["channel"]["receipt"]) < 1e-12
    good = iv.log(iv.mpf(19)/5)/iv.log(2)
    other = -iv.log(15)/iv.log(2)
    score = -1 + good*overlap + other*(receipt-overlap)
    assert center["archive_sha256"]==native.sha(results/"btz-outgoing-field-recovery.json")
    assert abs(center["receipt"]-float(receipt.mid)) < 1e-12
    assert abs(center["bell_overlap"]-float(overlap.mid)) < 1e-12
    finite_margin = iv.mpf(".57097")
    assert center["interval_rate_lower_bits"] > finite_margin

    # Transfer the endpoint comparison between the two time grids through
    # their shared exact projected model.
    d_2048 = iv.mpf(json.loads((results/"btz-row-defect-certificate/analysis2048.json").read_text())
                    ["ports"]["30"]["d_certified_frobenius"])
    round3 = json.loads((evidence/"merge_round3.json").read_text())
    d_16384 = iv.mpf(round3["cert_16384"]["ports"]["30"]["d_certified"])
    numeric_reference = iv.mpf("1e-5")
    # Positive sums, norm computations, and Gauss weight errors enter
    # multiplicatively. The factor exceeds the audited errors and gamma_n.
    trajectories = [iv.mpf(a)+iv.mpf(b) for a,b in zip(trial["row_bounds"],
                    trial["measured_reference_difference"],strict=True)]
    combined = iv.sqrt(sum(x*x for x in trajectories))*iv.mpf("1.000000001")
    row_error = combined+d_2048+d_16384+numeric_reference

    # The exact infinite-lattice bracket equals the continuum bracket.
    # The 6400 contour tails bound the omitted bracket by Cauchy–Schwarz.
    old = json.loads((evidence/"r6-e0.json").read_text())
    tail_row = next(p for p in old["ports"] if p["index"]==30)["rows"]
    omitted_bracket = iv.mpf(tail_row[0]["bound"])*iv.mpf(tail_row[1]["bound"])
    model = native.Model(design,ext_field_factor=1,ext_meter=0)
    rows = tail.frozen_collector(results,model.p,model.carrier)
    finite_bracket = (rows[0].conj()@rows[1]).imag
    conservative_bracket = iv.mpf("1e-8")
    assert (iv.mpf(abs(finite_bracket-1))+omitted_bracket+iv.mpf("1e-10")).b < conservative_bracket
    # The uniform signed estimate also applies to the port-30 rescaling.
    norm_charge = iv.mpf(".0076")
    mesh_charge = iv.mpf(".063")
    mesh = json.loads((results/"btz-optical-mesh-bound.json").read_text())
    assert mesh["bound"]["signed_rate_charge_bits_upper"] < float(mesh_charge.mid)
    # The source squared amplitudes are proportional to p^7 exp(-2ap).
    # Monotonicity bounds the midpoint tail by the incomplete gamma integral.
    a = iv.mpf(4)/419
    t = 2*a*(6400-iv.mpf(25)/12)
    source_tail = iv.sqrt(iv.exp(-t)*sum(t**j/m for j,m in enumerate((1,1,2,6,24,120,720,5040))))
    source_charge = iv.mpf("1e-10")
    assert source_tail.b < iv.mpf("1e-18")
    coefficient = iv.mpf(252)
    score_lower = finite_margin-coefficient*row_error-mesh_charge-norm_charge-source_charge
    assert row_error.b < iv.mpf(".00197") and score_lower.a > 0
    return dict(
        scope="original compact port 30 on the fixed BTZ geometry, full continuous time, all meters, continuum field",
        arithmetic_model="archived binary64 dot product and four-ulp elementary evaluations; audited extended phases",
        compared_archive_discretization=dict(meters=65, field_limit=6400, steps=2048),
        receipt=float(receipt.mid),
        bell_overlap=float(overlap.mid),
        archive_signed_rate_interval=[lower(score),upper(score)],
        signed_rate_center_lower_bits=lower(finite_margin),
        full_lattice_row_error_against_16384_upper=upper(combined+numeric_reference),
        extra_time_charges=dict(at_2048=upper(d_2048),at_16384=upper(d_16384)),
        numeric_reference_allowance=upper(numeric_reference),
        row_error_upper=upper(row_error),
        target_row_error=.00197,
        lipschitz_coefficient_upper=252,
        row_rate_charge_upper_bits=upper(coefficient*row_error),
        collector_bracket_error_upper=upper(conservative_bracket),
        collector_normalization_charge_upper_bits=upper(norm_charge),
        source_cutoff_norm_upper=upper(source_tail),
        source_cutoff_charge_upper_bits=upper(source_charge),
        continuum_mesh_charge_upper_bits=upper(mesh_charge),
        continuum_signed_rate_lower_bits=lower(score_lower),
        custody=dict(continuous_sha256=native.sha(trial_path),arithmetic_sha256=native.sha(arithmetic_path),
                     center_sha256=native.sha(center_path),
                     archive_sha256=native.sha(results/"btz-outgoing-field-recovery.json"),
                     code_sha256=native.sha(__file__)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay-center",action="store_true",help="replay the original 2048-step witness center")
    args = parser.parse_args()
    result = replay_center(tail.ROOT/"results") if args.replay_center else certify(tail.ROOT/"results")
    print(json.dumps(result,indent=1))
