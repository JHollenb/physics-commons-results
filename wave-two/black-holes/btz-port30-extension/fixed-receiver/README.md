# Fixed receiver inputs and ledger replay

The fixed model is specified by the archived clock path in `results/btz-quantum-absorbing-ring.json`, the detector design in `results/btz-affine-oscillator-design/job-5def8201dd70/report.json`, and the collector coefficients in `results/btz-mellin-tail/ports_W.json`. See `load_archive`, `hermite_pieces`, and `Model` in [the archived model code](btz_row_defect_certificate.py) and `frozen_collector` in [the collector code](btz_port30_far_tail.py). The archived optical readout provides the flagged logical-channel records in `results/btz-outgoing-field-recovery.json`.

Run the ledger with NumPy and mpmath installed.

```sh
python btz_port30_witness_budget.py
```

The archived ledger replay returns a row-error upper bound of `0.0011723160052329535` and a signed coherent-information lower bound of `0.2049463665812957` bits/use. The replay consumes archived continuous-time and arithmetic certificates. The continuum phase witness is preserved in [the separate coherence receipt](results/btz-mellin-tail/port30-rail-coherence.json). The original arithmetic assumptions still apply.

The continuous-time receipt's `settings.results` directory was replaced with `results` before archiving. Its numerical values and source-code hashes were retained. The archived replay's optional finite-center regeneration needs additional upstream code.
