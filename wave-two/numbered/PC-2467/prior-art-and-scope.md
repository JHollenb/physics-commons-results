# PC-2467 prior art and scope

## Commons record checked

- Problem: [PC-2467](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2467),
  “Higher-mode quasinormal frequencies of rapidly rotating black holes at
  finite modified-gravity coupling.”
- Catalog status at the audit cut: partially resolved.
- GitHub search at preparation time: no existing PC-2467 issue.

The full statement asks for a specified regular Petrov-I branch, a coupled
linear perturbation problem (for example shift-symmetric
Einstein–scalar–Gauss–Bonnet), finite coupling over a rapid-rotation interval,
and convergence of selected higher modes. This package does not claim those
requirements. It contributes a fixed-ADM Kerr, Petrov-D, first-order
\(R+\eta J^2+\lambda J^4\) benchmark for 220, 221 and 440, with explicit
contour controls, a mass/spin-free two-operator matrix, and a conditional
strain replay.

## Subsequent Commons scope and validation

**December 31, 2026 update.** The original [submission #707](https://github.com/OpenRSI-Foundation/physics-commons/issues/707) was
not accepted for PC-2467 because its first-order Kerr calculation does not
address that problem's finite-coupling Petrov-I metric and extra-field target.
The narrower benchmark was accepted as the new problem [PC-91539](https://github.com/OpenRSI-Foundation/physics-commons/issues/15548#issuecomment-8237217848).
Qingyun Qian's [solution #15816](https://github.com/OpenRSI-Foundation/physics-commons/issues/15816) was accepted as AI-checked and
corroborates the original \(440\) coefficients at \(\chi=0.676\); Xiao Huang's
[community review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16893) reproduced the headline convergence bounds
with minor numerical and shared-code caveats. See the
[dated validation record](high-spin-comparator-gap.md#december-31-2026-external-validation)
for the full-precision comparison, the high-spin reconciliation, and the
remaining scope limitations. No new solver run or detector analysis is claimed.

The derivative benchmark isolates $J^2$ and $J^4$ at zero couplings,
with other deformation coefficients held fixed at zero. The later
solution concerns only this formal perturbative response, not relative
power counting or observational detectability in a generic EFT.

## Prior sources

- Cano et al., rotating higher-derivative black holes and QNM spin expansion,
  [arXiv:2409.04517](https://arxiv.org/abs/2409.04517), including the published
  \(J^2\) tables and high-spin convergence diagnostics.
- Leaver/Kerr continued fractions as implemented and cross-checked against
  [arXiv:1410.7698](https://arxiv.org/abs/1410.7698).
- Hertz reconstruction and radiation-gauge conventions,
  [arXiv:2403.20311](https://arxiv.org/abs/2403.20311).
- Quadratic ringdown modeling,
  [arXiv:2601.05734](https://arxiv.org/abs/2601.05734).
- Public GW250114 strain release,
  [GWOSC event page](https://gwosc.org/eventapi/html/O4_Discovery_Papers/GW250114_082203/v1/).
- PC-2467 statement and catalog, linked above.

## Claim boundary

The first-order expansion is valid only while the dimensionless coupling
corrections remain perturbative. It does not establish existence or stability
of a finite-coupling Petrov-I black-hole branch, coupled scalar-led modes,
global rapid-spin convergence, or a measured nonzero coupling. The conditional
GW250114 fit has weak reach and leaves the physical sign unresolved.
