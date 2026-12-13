# [New problem] Full Choi-sign certificate for the loaded C28 JT receiver

### Field

Mathematical physics / quantum information / JT gravity / continuum quantum
channels

### Statement

Fix the following receiver and input model. The signal field has
$\Delta=1$ and its boundary insertion is
$$
B_i(\tau)=e^{-\tau H_i}O_i e^{-\tau H_i},\qquad i=L,R,
$$
with the fixed heat time $\tau=0.45$. The independent support field has the
same heat regularization. Work on the exact C28 spectral corner used by the
construction, with canonical momentum radius $R=\sqrt{336}$, all continuous
primary degrees retained, and the commuting bounded support fields
$X_L,X_R$. Set $M=14.085$, $X=X_L/M$, $Y=X_R/M$, and use the exact
opening
$$
U_{28}=e^{i\lambda XY},\qquad \lambda=|g|A M^2,\qquad g=-0.70,
$$
where $A=1.3\int_0^1\exp(1-1/(1-u^2))\,du$.

The laboratory receiver has three unitary gates per side with phase tags
$(0,1,7)$, coupling $0.2$, and the fixed base-109 aperture weights
$$
(0.05179609672131554-0.998657681272435i,\;
  0.10744133330642712-0.06587399966303796i,\;
  0.14510917664915576+0.3921061450718098i).
$$
The gate times are the three Gauss–Legendre nodes mapped affinely to
$[-3.15,-1.20]$ on Alice's side and $[1.15,3.10]$ on Bob's, applied in
increasing time. The logical Alice qubit is maximally entangled with a
two-dimensional reference. Prepare the common JT length/matter packet $\eta$
independently in the matter vacuum, with a Gaussian length envelope centered
at $1.65$, width $0.58$, and carrier $e^{-1.3i\ell}$, followed by the
normalized cold energy filter in the receiver specification. Bob starts in
$|0\rangle$. Use the complete trace-preserving
two-qubit readout, with no postselection on detection, support number, particle
number, primary degree, or a favorable energy sector.
See the [fixed receiver specification](./receiver_spec.json) for the gate generators, apertures, and normalization.

Let $J_0$ be the normalized reference--Bob Choi state with the opening off,
and $J_1$ the state with the exact loaded C28 opening above. Define
$$
C_s=J_s-\frac{I_R}{2}\otimes\operatorname{Tr}_R J_s,\qquad s\in\{0,1\}.
$$
Determine the source-on sign of $\lambda_{\min}(J_1^{T_B})$. A strict-PPT
certificate may bound both unrestricted partial-transpose block determinants
away from zero. An NPT certificate should give an explicit negative eigenvalue
margin. If the least eigenvalue vanishes, certify the zero and positivity of
the other eigenvalues. Use the exact source-off replacement result
$\|C_0\|_1=0$ as the baseline.

For the strict-PPT branch, let $X_{\rm out},Z_{\rm out}$ be the exact
continuum one-signal outputs of the polarized receiver, set
$t_0=109/12$, $Y_{\rm out}=t_0Z_{\rm out}$, and use
$P_\pm=\|X_{\rm out}\pm Y_{\rm out}\|^2$. The fixed polarized C28 reduction is
$$
W=(1-\kappa)P_+-(1+\kappa)P_->3.47\times10^{-11},\qquad
\kappa=\frac4{109}.
$$
This is a sufficient continuum target for both unrestricted partial-transpose
determinants. The inequality remains to be proved for the fixed receiver.

The answer must separate the exact continuum statements from finite
quadrature, particle, primary, and support regulators. A conditional implication
such as “a signed C28 read above the stated threshold implies the odd
determinant” is useful progress, but it is not by itself a continuum Choi
certificate.

### Best known result

The following facts are established at different levels.

* **Exact, conditional on the stated free-matter JT continuum model.** The
  heat-regularized opposite-boundary gates commute in the continuum, and the
  source-off receiver is a replacement channel
  $J_0=I_R/2\otimes\rho_B$ for the prescribed Bob marginal $\rho_B$.
  The source-off target is therefore $C_0=0$. A ground-state marginal is a
  special energy-selective realization, not an extra assumption in this
  two-qubit statement.
* **Exact finite-form/interval baselines on C28.** For the original positive
  C28 detector, the reciprocal bound has
  $\Gamma_\sigma<1.169973\times10^{-10}$ at
  $\sigma=3\times10^{-19}$. An incident adjoint modulus above
  $3.367954\times10^{-12}$ is sufficient for the unrestricted odd
  determinant. A positive-window test
  $\|h_av_a\|>0.008575184$ is another sufficient criterion. For the joint
  strict-PPT branch, the finite C28 archive gives
  $\widehat W\in[1.64047249,1.64047251]\times10^{-10}$ at 55 energy nodes,
  degree ten and support cap four. A combined two-output error of at most
  $5.0\times10^{-6}$ relative to that tape suffices for strict PPT. The
  continuum error bound remains open.
* **Finite frozen-history evidence.** The degree-eighteen scaled occupied
  coordinate norm is above $3.1059078600\times10^{-6}$, against a target
  $3.113711\times10^{-7}$, leaving
  $2.794536801\times10^{-6}$ for adverse signed changes after the
  published normalization. The first-pair Parseval mass is enclosed in
  $[0.0320120747413467,0.0320120747413470]$, hence the first-pair action
  norm is below $0.253030$. The C28 vacuum-block generator mismatch is
  below $7.088\times10^{-5}$, with a frozen-history Duhamel charge below
  $2.585\times10^{-9}$.
* **Still open.** The full source-on sign needs a continuum enclosure of the
  loaded forward and adjoint histories, occupied return terms, physical Bob
  terminal, and remaining primary/support tails. Finite Choi signs and the
  source-off finite residual are not used as continuum claims.

### Why it matters

The source-off statement is a precise continuum causality target for a
trace-preserving local receiver. A certified negative partial-transpose
eigenvalue in the source-on arm would show reference entanglement surviving in
the complete loaded readout, while a certified nonnegative limit would identify
the obstruction in the proposed receiver. The related [BTZ port-30 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/702) asks for coherent-information and entanglement-breaking-distance margins for a flagged two-rail AdS3 channel. The present target is the least partial-transpose eigenvalue of the two-qubit AdS2 JT readout.

### How an answer can be checked

Submit a self-contained proof package with the exact receiver specification,
source code, raw interval/analytic receipts, and a redacted trajectory. The
checker or reviewer should:

* reproduce the base-109 aperture and the exact C28 input normalization;
* include the source-off reference and the complete prescribed Bob marginal in
  the Choi trace-norm bound;
* enclose the loaded forward and adjoint histories, the signed cross Gram,
  occupied returns, primary-degree tail, support-occupation tail, energy-corner
  tail, and physical Bob terminal;
* either compute both unrestricted partial-transpose determinants and certify
  strict positivity/separability, using the $W>3.47\times10^{-11}$ route, or
  compute a certified negative eigenvalue margin for NPT;
* show a regulator/convergence argument whose errors are independent of the
  finite grid sign. A finite replay alone is evidence, not a certificate.

The arithmetic baseline can be replayed with the
[scalar checker](./checks/verify_receipt.py). Its verdict is
intentionally “baseline arithmetic valid; no continuum sign certified.”

### Sources

* Heat-regularized JT boundary algebras and locality:
  <https://arxiv.org/html/2611.15452v1#S4>
* Canonical JT generators and the energy representation:
  <https://arxiv.org/html/2303.04701#S4>
* Two-qubit partial-transpose separability criterion:
  <https://arxiv.org/abs/quant-ph/9605038>
* The C28 signed Gram, reciprocal detector, and continuum-tail derivations are
  archived with the reproducible materials package.

### Materials

[Receiver definition, proof and replay](./README.md)

### Tools used

OpenAI Codex, the archived interval calculations, and a Python decimal replay of the stated scalar bounds.

### AI trajectory

[Selected redacted work record](./trace/events.jsonl) · [Record scope](./trace/README.md)

### Contributors

Jake Holl | Independent researcher | | JHollenb | proposer
