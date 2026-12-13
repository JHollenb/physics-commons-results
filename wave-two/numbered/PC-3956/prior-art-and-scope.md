# PC-3956 prior art, relation to issue #375, and scope

## Commons record checked

- Problem: [PC-3956](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3956),
  “Mathematical reconstruction of a smooth four-dimensional Lorentzian manifold
  from discrete causal sets.”
- Catalog status at the audit cut: partially resolved; unrestricted
  four-dimensional reconstruction remains open.
- Existing accepted result: [issue #375](https://github.com/OpenRSI-Foundation/physics-commons/issues/375),
  “Finite-density reconstruction of time separation on curved four-dimensional
  conformal diamonds,” accepted as a partial result (AI-checked).
- Existing materials commit: [adafe5c](https://github.com/misterjac/physics-commons-pc3956/tree/adafe5cc831ef47037e85308c44b45272b0d0076).

Issue #375 already covers a bounded positive Lipschitz conformal factor on a
known compact Minkowski diamond, a weighted path estimator, a deterministic
whole-domain correspondence bound, a finite algebraic feasibility test, and a
finite-density pass probability. This package does not claim those results as
new. Its count note restates the conditional Poisson step so the assumptions,
tail bound, root-MSE decomposition, and confidence radius are auditable beside
the independent Weyl-volume correction.

## Independent volume correction

The local source paper corrects the Weyl-squared coefficients in Eq. 79 of
Jinzhao Wang, *Geometry of small causal diamonds*, Phys. Rev. D 100, 064020
(2019), [arXiv:1904.01034](https://arxiv.org/abs/1904.01034). In vacuum and
four dimensions it gives

\[
V=\frac{2\pi}{3}l^4\left[1+l^4\left(\frac{17}{630}E^2+
\frac1{210}B^2\right)+O(l^6)\right].
\]

It identifies the two algebraic slips in the printed derivation and checks the
correction by exact Weyl algebra, the full Riemann-normal-coordinate pipeline,
an exact plane wave, and Schwarzschild in two frames. The correction is local
and asymptotic; it is not a solution of unrestricted PC-3956.

## Poisson observable scope

The central-count observable assumes a calibrated physical sprinkling density
\(\rho\), strict interior counts, a normal-neighbourhood vacuum diamond, and a
bounded sixth-order relative remainder. It estimates

\[
K=\frac{17}{630}E^2+\frac1{210}B^2
  =\frac{W}{63}+\frac{C_{abcd}C^{abcd}}{720}.
\]

Without an independent value of \(C_{abcd}C^{abcd}\), one count identifies \(K\),
not \(W\) and the scalar invariant separately. Density-calibration uncertainty,
non-vacuum matter, null/short-interval relative accuracy, and generic
non-conformal embeddings are outside the claim.

For two fixed, tagged equal-size diamonds in predetermined frames, the scalar
term cancels. The package records
\[
\widehat{\Delta W}=\frac{189(N_u-N_v)}{2\pi\rho\ell^8},\qquad
\operatorname{Var}(\widehat{\Delta W}\mid g,u,v)
=\left(\frac{189}{2\pi}\right)^2
\frac{\operatorname{Vol}(D_u\triangle D_v)}{\rho\ell^{16}},
\]
with standard deviation \(O(\rho^{-1/2}\ell^{-6})\) and deterministic
small-\(\ell\) bias \(O(\ell^2)\). The tags are fixed or explicitly conditioned
on, not selected from the same counts.

## Sources used

- Wang, [arXiv:1904.01034](https://arxiv.org/abs/1904.01034).
- Surya, causal-set review, [arXiv:1903.11544](https://arxiv.org/abs/1903.11544).
- Rideout and Wallden, [arXiv:0810.1768](https://arxiv.org/abs/0810.1768).
- Roy, Sinha and Surya, [arXiv:1212.0631](https://arxiv.org/abs/1212.0631).
- Madsen, [arXiv:2607.05840](https://arxiv.org/abs/2607.05840).
- Existing issue #375 materials and audit, linked above.
