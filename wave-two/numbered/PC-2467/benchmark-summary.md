# Finite-spin first-order Kerr benchmark for PC-2467

## Setup and claim boundary

The calculation is a perturbative benchmark for the local action

\[
 S\supset\int d^4x\,\sqrt{-g}\,[R+\eta J^2+\lambda J^4],
 \qquad J=C_{abcd}{}^\star C^{abcd}.
\]

Set \(\bar\eta=\eta/M^6\) and \(\bar\lambda=\lambda/M^{14}\). The pole
calculation holds the ADM mass and angular momentum fixed and computes

\[
 M\delta\omega_{\ell mn}
 =\bar\eta\,c_{\ell mn}^{(2)}
  +\bar\lambda\,c_{\ell mn}^{(4)}
  +O(\bar\eta^2,\bar\lambda^2,\bar\eta\bar\lambda).
\]

The background is Kerr (Petrov D), and the result is first order in the
couplings. It is not a finite-\(\lambda\) solution of a coupled
Einstein-scalar-Gauss-Bonnet or other Petrov-I perturbation problem. It is
therefore a perturbative benchmark adjacent to PC-2467, not a solution
within that problem's registered scope.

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

## Direct finite-spin responses at \(\chi=0.676\)

The contour calculation uses the Leaver pole, Hertz reconstruction, a
stationary curvature correction and a bilinear solvability condition. The
reference poles include

\[
 M\omega_{220}=0.5223126004-0.0816477170i,\qquad
 M\omega_{221}=0.5101621-0.2469605i,
\]
\[
 M\omega_{440}=1.12210249-0.08528409i.
\]

The first-order \(J^4\) responses are:

| mode | mirror even \(c^{(4)}\) | mirror odd \(c^{(4)}\) |
| --- | ---: | ---: |
| 220 | \(-2.3391076-0.9395315i\) | \(-3.2786-6.0899i\) |
| 221 | \(-2.0486562-18.2922433i\) | \(-41.1271361+0.0017017i\) |
| 440 | \(-6.1202241-6.6263020i\) | \(-4.9558826-11.9664940i\) |

The two finite-spin contour differences are \(4.39\times10^{-5}\) (even) and
\(1.58\times10^{-4}\) (odd) for 221, and \(3.36\times10^{-7}\) for the
reported 440 even/odd replay. The sampled exterior linearized-vacuum Ricci
residual is below \(1.6\times10^{-14}\) relative to the local metric
amplitude. The continued stationary/source residuals in the 440 replay are
\(5.10\times10^{-9}\) for \(J^2\) and \(7.66\times10^{-8}\) for \(J^4\).

## Mass- and spin-free two-operator inverse

Using the 220, 221 and 440 poles, define the log damping/frequency contrasts
and project out the local Kerr spin direction. At \(\chi=0.676\),

\[
\begin{pmatrix}
D_{221,\perp}\\ F_{221,\perp}\\ D_{440,\perp}\\ F_{440,\perp}
\end{pmatrix}
=
\begin{pmatrix}
 0.6212764 & 62.2461713\\
-0.0234135 & 1.4714453\\
 7.1202514 & 65.2387128\\
-1.1666989 & -1.6854318
\end{pmatrix}
\begin{pmatrix}\bar\eta\\\bar\lambda\end{pmatrix}
 +O(\|(\bar\eta,\bar\lambda,\delta\chi)\|^2).
\]

For the even 220+221 coordinates, the response-column sine is \(0.06126\)
and the smaller singular value is \(0.03809\). Adding 440 raises these to
\(0.63405\) and \(4.58292\). This is an identifiability result for the
linearized pole equations, not a detector detection claim.

## Conditional strain result

The GW250114 replay propagates the early-fit covariance, uses public H1/L1
strain and 512 off-source clips per setting, and allows the coherent
quadratic waveform nuisance. The linear 440 direction has forecast SNR about
0.05. With the 440 pole shifted, the local \(J^4\) scales are
\(\sigma_{\bar\lambda}=0.0743\) at \(6M_f\) and \(0.254\) at \(8M_f\) in one
conditional setup; signed scores and their off-source tails depend on the
window and nuisance model. The physical sign is not established. This
conditional strain exercise is evidence for a calibrated benchmark, not a
finite-coupling observation.
