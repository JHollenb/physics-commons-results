# Compact BTZ port-30 continuum witness and open Choi extension

This package records the compact BTZ port-30 continuum rate and phase/coherence witness as a baseline, then isolates the remaining unconditional certificate problem. It does not call the archived arithmetic result an unconditional full-Choi theorem.

## Baseline

For the fixed prescribed BTZ geometry, original compact port-30 packet, switch, optical window, two collector rows, both counter-rotating and number-preserving couplings, all meter modes, and continuum field:

- the archived row-error ledger gives $1.1723160052\times10^{-3}$ against a $1.97\times10^{-3}$ target;
- the signed Bell-input coherent-information lower bound is $0.2049463666$ bits per independent use;
- the continuum two-rail phase/coherence receipt gives a Bell-witness lower bound, real logical coherence lower bound, and entanglement-breaking-distance lower bound of $0.3668725823$;
- the phase-sign guess probability with a random coin on erasure is at least $0.8668725823$.

These numbers are enclosed under the archived binary64 dot-product/four-ulp elementary-function model with audited extended clock phases. The source explicitly leaves the complete limiting Choi comparison, its infinite tails, and the calibrated active-port mixture as separate targets.

## Proposed open extension

Upgrade the port-30 result to an unconditional, exact-arithmetic/validated-continuum certificate for the full flagged channel, retaining erasure rather than postselecting successful clicks. A successful proof should preserve conservative margins

$$
I_{\rm coh}^{\rm Bell}\ge0.20\ {\rm bits/use},
\qquad
\inf_{\mathcal E\ {\rm entanglement\ breaking}}
\frac12\lVert J(\mathcal N_{30})-J(\mathcal E)\rVert_1\ge0.36,
$$

or give a rigorous counterexample to one of these bounds. The certificate must close the remaining time-step, field/meter-tail, collector normalization, phase-arithmetic, and full-Choi comparison errors, without relying on the archived floating-point library assumption. The calibrated mixture of the three active ports is a secondary extension, not silently folded into the port-30 baseline.

## Contents

- baseline-and-extension.md: definitions, numbers, and exact open gap.
- detector-definition.md: portable packet, switch, optical-window, collector, meter,
  kernel, normalization, mesh, and flagged-channel conventions.
- claims.md: proven/enclosed/conditional/open ledger.
- prior-art.md: sources and the neighboring AdS2 channel result.
- checks/check_output.txt: direct read-back of both archived JSON receipts and source hashes.
- receipts/: copied `port30-witness-budget.json` and `port30-rail-coherence.json` key receipts.
- issue.md: exact new-problem draft with MATERIALS_BASE placeholder.
- trace/: selected redacted trajectory.

[Fixed receiver inputs and executable ledger](fixed-receiver/).
