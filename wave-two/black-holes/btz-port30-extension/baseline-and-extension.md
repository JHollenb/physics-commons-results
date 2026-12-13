# Port-30 baseline and exact open extension

## Receiver scope

The baseline is the original compact receiver on the prescribed fixed BTZ geometry. It uses the archived affine packet, the fixed switch and optical window, two canonical collector rows, both counter-rotating and number-preserving couplings, all meter modes, and the continuum field. The logical input is one photon encoded across two independent rails. The output keeps the two-dimensional one-photon sector and flags the complement as erasure; no successful-click postselection is used in the signed rate read.

The archived finite receiver and its real two-by-two Gaussian/Wick read are checked against the native quantum calculation. The continuum transfer uses the row-defect, field-mesh, meter-tail, normalization, and source charges recorded by the source notes.

## Archived continuum ledger

From the supplied JSON receipt port30-witness-budget.json:

- scope: original compact port 30 on fixed BTZ, full continuous time, all meters, continuum field;
- arithmetic model: archived binary64 dot products and four-ulp elementary evaluations, with audited extended phases;
- row error upper bound: $1.1723160052329535\times10^{-3}$;
- target row error: $1.97\times10^{-3}$;
- continuum signed rate lower bound: $0.2049463665812957$ bits/use;
- finite-center lower bound: $0.5709699999999999$ bits;
- continuum mesh charge: $0.063$ bits;
- collector normalization charge: $0.0076$ bits;
- row-rate charge: $0.2954236333187043$ bits.

From port30-rail-coherence.json:

- finite-center witness interval: $[0.4087813551868862,0.4087952015233836]$;
- continuum Bell-witness lower bound: $0.3668725822703262$;
- continuum real logical-coherence lower bound: $0.3668725822703262$;
- continuum entanglement-breaking-distance lower bound: $0.3668725822703262$;
- continuum sign-guess probability with coin on erasure: $0.8668725822703262$.

The archived source hashes are preserved in checks/check_output.txt.

The exact packet, switch, port-30 collector rows, Neumann-meter normalization, projected
kernel, and flagged two-rail convention are copied into [detector-definition.md](detector-definition.md).
The two key source receipts are copied under [receipts/](receipts/), so this package does
not depend on a live source-repository link for the numerical baseline.

## Why this is not yet an unconditional full-Choi theorem

The source notes explicitly distinguish the positive signed rate for the original compact readout from the quantitative full Choi comparison and the calibrated active-port mixture. The limiting Choi budget at 4096 steps has a summed charge $0.0295$ against a sharp radius $0.0294$, before the unresolved infinite tails; the normalization term is the stated obstacle. The rate ledger closes only under the binary64/four-ulp arithmetic model and its audited phase assumptions.

## Open problem target

Let $\mathcal N_{30}$ be the exact continuum flagged quantum channel induced by the fixed receiver above, with the erasure flag retained. Close a validated arithmetic and operator-tail certificate for the full Choi state $J(\mathcal N_{30})$ that implies

$$
I_{\rm coh}^{\rm Bell}(\mathcal N_{30})\ge0.20\ {\rm bits/use}
$$

for the specified Bell input and

$$
\inf_{\mathcal E\in{\rm EB}}
\frac12\lVert J(\mathcal N_{30})-J(\mathcal E)\rVert_1\ge0.36.
$$

The proof must control continuous time, all meter modes, the field continuum, collector/packet normalization, counter-rotating terms, phase evaluation, and the infinite-dimensional Choi comparison with no unproved binary64 or libm accuracy premise. A rigorous failure certificate may instead show that one target bound is false. A follow-up may apply the same method to the calibrated active mixture of ports 41, 49, 55 and the compact receiver, but that mixture is not required for the primary target.
