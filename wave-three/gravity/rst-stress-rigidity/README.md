# RST full-stress collar rigidity

This package supports a follow-up comment on PC-5 #692. It records a smooth-collar
theorem that is independent of the already-posted sharp-seam obstruction:

* a globally normal ordinary-current state with the complete candidate stress
  profile has non-negative adapted excess energy;
* the excess energy bounds the increase of reference mutual information across
  the collar;
* zero excess energy fixes every bounded local current Weyl record to the
  adapted vacuum, even conditionally on a finite reference;
* at the benchmark, the exact pulled-back vacuum is locally normal but not
  globally normal in the original affine Fock representation because the two
  compactified asymptotic slopes differ.

The numerical check compares two smooth, positive, moment-matched collars with
opposite bump signs. It is a floating-point replay of the exact square identity
and is not advertised as an interval certificate.

## Reproduce

From this directory:

```text
python3 -B checks/rst_endpoint_stress_rigidity.py > /tmp/rst-output.json
```

The expected output is retained in `checks/output.json` and the public-safe
run record is in `trace/events.jsonl`. The calculation uses NumPy, SciPy and
64/96-point Gauss--Legendre panels at base-109 depths one through six.

## Scope and limits

The result concerns the ordinary current algebra, a specified smooth collar,
finite affine energy, and global normality when that hypothesis is invoked. It
does not prove endpoint dynamics, a physical evaporation model, an achievable
diary rate, or a theorem for an arbitrary characteristic algebra. The benchmark
non-normality is a limitation on using the exact profile as a globally normal
state in the original representation, not a claim that no local state exists.

## Files

* `proof.md` — statement, derivation and the distinction from the sharp-seam
  result.
* `checks/rst_endpoint_stress_rigidity.py` — self-contained replay.
* `checks/output.json` — captured replay output.
* `trace/` — redacted record of the relevant run.
