# Noisy mixed-field polarimetry

[Derivation and fixed-node solution](baseline.md) · [Exact Pick checks](check_pick_baseline.py) · [Optical replay output](checks/optical-output.json) · [Verification record](trace/events.jsonl)

The constitutive proof and recovered synthetic numbers concern ideal weak probes in a local parity-even action. The new question optimizes calibrated bias locations under a stated deterministic optical error envelope and uniform analytic bound.

Run `python3 check_pick_baseline.py` with SymPy. Run `python3 checks/he_birefringence_tomography.py` with NumPy and SciPy to reproduce the magnetic and parallel-bias optical controls. The latter uses the supplied local module `maxwell_pulse_collision.py`. The data are synthetic or derived from the one-loop proper-time response.
