# Noisy finite-momentum Floquet snapshots

[Sufficient error bound and exact sampling obstruction](baseline.md) · [Swap-loop source](checks/floquet.py) · [Replay output](checks/floquet-results-replay.json) · [Verification record](trace/README.md)

Run `python3 checks/baseline_bound.py` for the scalar error-bound check. With NumPy, run `python3 checks/floquet.py --out floquet-replay.json` to reproduce the reverse-loop versus retraced-drive comparison. The proposal asks when noisy finite snapshots force a unique winding, with the endpoint quasienergy gap controlled.
