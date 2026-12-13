# Redacted verification trace

This is a compact provenance record for the current-wave audit. It is not a
full agent transcript and contains no private paths or credentials.

The older work was a two-copy observation in the research notebook
`rst-marked-gaussian-hessian-and-overlap.md`. The current audit generalized the
construction to arbitrary finite order, checked exact rational spectra through
order ten, and separated the solved exact rank threshold from the open noisy
stability question. Input-ancilla probing is not a separate escape hatch for
the same output-only observable family because product operators span the input
space. Full ancillary output readout is recorded as a different tomography
model.

Replay from the package root with:

```text
python3 -B checks/check_replica_moments.py
```

The expected compact output is in `../checks/out.txt`.
