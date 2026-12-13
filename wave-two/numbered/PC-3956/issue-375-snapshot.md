# Existing PC-3956 issue #375

Source checked: [OpenRSI issue #375](https://github.com/OpenRSI-Foundation/physics-commons/issues/375),
accepted 2026-12-09 as an AI-checked partial result.

Title: “Finite-density reconstruction of time separation on curved
four-dimensional conformal diamonds.”

Recorded result: for a known compact Minkowski diamond with an unknown bounded,
positive, Lipschitz conformal factor, a weighted path estimator reconstructs
sampled directed time separations from the finite order and calibrated Poisson
density. The result gives explicit finite-density bounds on sample error,
whole-domain correspondence distortion and the distance between compatible
continua, with additive high-density resolution of order
\((\log\rho/\rho)^{1/8}\) in normalized coordinates. For a fixed polynomial
degree it gives a finite real-algebraic feasibility test for a compatible
smooth model.

Existing public materials:
[misterjac/physics-commons-pc3956 at adafe5c](https://github.com/misterjac/physics-commons-pc3956/tree/adafe5cc831ef47037e85308c44b45272b0d0076).

Scope recorded in the issue: the chart domain is a compact causal diamond; the
conformal factor may vary in all four coordinates; the comparison uses
directed time separation and identifies points with identical separation
profiles; unrestricted four-dimensional reconstruction remains open. The
issue's own audit reports a 360-event curved example, while the theorem is the
bounded-conformal result under its stated hypotheses.

This wave-two package is intentionally additive. It supplies an independent
small-diamond vacuum Weyl-volume correction and makes the conditional Poisson
count, two-tag Weyl-difference observable, standard deviation/root-MSE,
deterministic remainder and confidence assumptions explicit. It does not
restate issue #375 as a new full solution.
