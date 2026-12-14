# Selected verification record

[events.jsonl](events.jsonl) records one local Python run of the revised [fixture check](../checks/verify_receipt.py). It includes UTC timestamps, the command relative to this package, input hashes, exit status and output. Private paths and unrelated session context are omitted.

The run covers the aperture supports and the partial transpose of five exact two-qubit states. It does not simulate the loaded JT evolution or decide its continuum sign. The derivation of the source-off replacement and the parity test is in [proof.md](../proof.md). The previous scalar replay remains in the history of this directory.
