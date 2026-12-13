# Signed-curl and phase tomography on spherical space forms

Route: new-problem proposal, not a solution to PC-126. The exact calculation compares the
Poincaré homology sphere $S^3/2I$ with an equal-volume cyclic quotient $S^3/C_{120}$, both at
radius $R$, using the signed coexact Maxwell curl spectrum, its eta value, and a reference-field
phase read. The proposed open extension asks for finite truncation/noise sufficiency and minimal
measurement design.

## Baseline result

For the untwisted fields, both quotients share the left-invariant $-2/R$ mode with multiplicity
three. The first positive mode is $12/R$ with multiplicity 11 on the Poincaré quotient but
$2/R$ with multiplicity one on the cyclic quotient. The exact eta values are

```text
Poincare, trivial:          -361/180
cyclic C_120, trivial:      -7021/180
Poincare, defining adjoint: -23/20
Poincare, conjugate adjoint: 9/20
```

The prescribed scale factor $a(t)=a_0[1+(ct/2a_0)^2]$ has conformal duration $2\pi$, so every
surviving integer curl mode returns exactly in conformal fields. Maxwell stress is insensitive to
the circulating mode's duality phase, but interference with reference phases $0$ and $\pi/2$
recovers both quadratures.

This does not infer the topology of the observed Universe, does not establish scalar spectral
rigidity, and does not claim a noisy laboratory protocol. Those are deliberately excluded from the
baseline and made explicit in the new problem statement.

## Files

* Proof/relevant excerpt: [`proof.md`](proof.md).
* Prior art and non-claims: [`prior-art.md`](prior-art.md).
* Reproduction output: [`checks/out.txt`](checks/out.txt).
* Redacted curation note: [`trace/README.md`](trace/README.md).
