# Redacted verification trace

This is a compact provenance record for the current-wave package, not a full
agent transcript. It contains no private paths, credentials, or consent text.

The older source work is the golden-clock Bell-record note and the
teleportation gcd/Lucas research paper. The current audit separated three
layers:

1. the exact cyclic gcd/Lucas kernel and code law;
2. the uniform noncommutative subgroup theorem through
   $R=K\cap K^\perp$, the $\ell$-dimensional irreducible factor, and the
   multiplicity $m$;
3. the new bounded-jitter timing-label optimization, with the generalized
   dephasing capacity formula treated only as a reduction.

Replay from the package root with:

    python3 -B checks/check_bell_records.py

and:

    python3 -B checks/check_timing.py

The expected subgroup output is checks/out.txt and the exact timing-policy
output is checks/timing-output.txt. The $m=2,s=1$ residue-versus-arc values are
included as a worked boundary control rather than as a claim that either
partition is globally optimal.
