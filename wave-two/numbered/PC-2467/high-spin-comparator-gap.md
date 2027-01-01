# High-spin \(J^2\) comparator gap and subsequent validation

## Original comparison (December 2026)

The direct \(m=4\) \(J^2\) response agrees with the published tabulation at
\(\chi=0.3\) to \(1.23\times10^{-5}\) (mirror even) and
\(3.76\times10^{-5}\) (mirror odd) in complex norm. At the target
\(\chi=0.676\), the same comparison is not converged:

| parity | direct contour \(c_{440}^{(2)}\) | published polynomial fit | norm gap | raw-table interpolation | norm gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| even | \(-3.914717-0.782458i\) | \(-3.369230-0.839756i\) | \(0.5485\) | \(-5.509919-1.399690i\) | \(1.7105\) |
| odd | \(-10.190570-1.674208i\) | \(-9.575197-1.618036i\) | \(0.6179\) | \(-7.041909+0.629822i\) | \(3.9016\) |

The published finite-spin expansion reports order-change diagnostics of
\(0.3443\) (even) and \(3.8965\) (odd) near this spin, so the discrepancy
cannot be treated as a roundoff error or silently used as a high-spin
validation. The direct \(J^4\) coefficients are retained as a benchmark with
their contour and residual controls, but at the time of submission a fully
converged independent high-spin \(J^2\) comparison was still required.

## Original fallback benchmark

The original proposed narrower benchmark was:

> At fixed ADM mass and angular momentum, reproduce the mirror-even and
> mirror-odd \(J^2\) \(440\) pole shifts on Kerr for
> \(\chi\in[0.638,0.716]\) with a declared spectral/contour error below
> \(10^{-3}\) in complex norm, reconcile the direct contour with the
> published slow-spin table, and only then compare the \(J^4\) 440 response
> on the same validated implementation.

The computed baseline is the table above, plus the low-spin agreement at
\(\chi=0.3\). At the original audit cut the fallback remained open because the high-spin
comparator had not supplied an independent converged reference.

## December 31, 2026 external validation

The scope decision on [#707](https://github.com/OpenRSI-Foundation/physics-commons/issues/707#issuecomment-7682344573) separated this first-order Kerr
calculation from PC-2467's finite-coupling metric/extra-field problem.
The author posed the independent benchmark as [#15548](https://github.com/OpenRSI-Foundation/physics-commons/issues/15548),
accepted as PC-91539 on December 30, 2026.

On December 31 Qingyun Qian submitted an external solution
([#15816](https://github.com/OpenRSI-Foundation/physics-commons/issues/15816), [pinned derivation](https://github.com/QingyunQian/OpenProblemHunter/blob/d2f606d1f13fcd255f5ff0cc7b3db79dae38cf93/problems/gravitation/PC-091539-kerr-440-j4-response/proof.md),
[pinned results](https://github.com/QingyunQian/OpenProblemHunter/blob/d2f606d1f13fcd255f5ff0cc7b3db79dae38cf93/problems/gravitation/PC-091539-kerr-440-j4-response/results.json)), [accepted](https://github.com/OpenRSI-Foundation/physics-commons/issues/15816#issuecomment-8249412517) as AI-checked.
The submission explicitly identifies and compares the earlier #707
candidate values. It evaluates the specified five spins
\(0.638,0.657,0.676,0.696,0.716\), both reflection parities, and the
low-spin control at \(0.300\). Its first method uses a metric action Hessian
and contour solvability; its second uses the modified Teukolsky equation,
Wald decoupling and Sturm-Liouville contour solvability. Both include the
fixed-ADM stationary correction and the direct perturbation.

The following read-back uses the original full-precision
[December 1 receipt](https://github.com/JHollenb/physics-commons-results/blob/f49e6bd2d729f88d37bd0bf00c2e8a639a4a2091/wave-two/numbered/PC-2467/artifacts/j4-440-response-2026-12-01.json) (event-spin 440 panel) and Qian's
pinned `results.json` (summary rows, `A_C2` at \(\chi=0.676\)).
The right column is the complex absolute difference calculated from the
stored values, before display rounding. No original coefficient is replaced.

| Invariant | Parity | Original contour | Qian A-C2 | Absolute difference |
| --- | --- | ---: | ---: | ---: |
| $J^2$ | even | -3.914717422086-0.782458407081i | -3.914717385967-0.782458432601i | 4.423e-8 |
| $J^2$ | odd | -10.190570307609-1.674208494413i | -10.190570271211-1.674208525615i | 4.794e-8 |
| $J^4$ | even | -6.120224108167-6.626302355571i | -6.120223707800-6.626302376419i | 4.009e-7 |
| $J^4$ | odd | -4.955882585847-11.966494159473i | -4.955882807259-11.966494167863i | 2.216e-7 |

Across the requested grid, Qian reports maximum cross-formulation differences
of \(1.85\times10^{-5}\) for \(J^4\) and \(1.36\times10^{-6}\) for \(J^2\).
The 12-spin reconciliation with the Cano et al. raw tables and fits
supports spin-expansion truncation as the source of the high-spin
discrepancy: the odd-sector difference relative to Cano's adjacent-order
indicator is \(0.990\)–\(1.072\) on the five-spin grid. This is numerical
evidence for the truncation explanation, not a rigorous bound on the exact
error of the published expansion.

[Xiao Huang's community review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16893) (December 31, 2026) reproduced
the headline convergence figures, obtaining maximum cross-formulation
differences of \(1.502\times10^{-5}\) for \(J^4\) and \(1.741\times10^{-6}\)
for \(J^2\) in a diagnostic replay, well below the problem's \(10^{-3}\)
tolerance. The review records three caveats: the two formulations share
the stationary-background and Kerr-mode helpers, so their agreement is
not independent end-to-end validation of those inputs; the unmodified
verification script stopped at a coarse \(48\times24\) stationary check
(the finer \(54\times26\) grid passed); and the refined \(J^4\) Method B
difference at \(\chi=0.676\) reached \(1.922\times10^{-6}\) in the replay
rather than the smaller originally reported value. The review judged the
issues minor and the headline benchmark satisfied. These are reported
numerical convergence checks and an AI-checked community result, not
interval-certified error bounds or independent expert peer review.

The previous independent-comparison gap is therefore addressed at the
PC-91539 benchmark level by Qian's result and Huang's review. The original
receipt, comparison to Cano, and rejected submission remain unchanged.
PC-91539 isolates the formal first derivatives at
\(\bar\eta=\bar\lambda=0\), with all other deformation coefficients fixed
to zero. It does not claim that a linear sixteen-derivative \(J^4\)
contribution dominates quadratic lower-order terms or other operators
in a general finite-coupling EFT. This external validation is restricted
to the \(440\) benchmark; it does not validate the \(220\)/\(221\)
coupling shifts, the GW250114 detector inference, or the finite-coupling
Petrov-I branch and extra-field spectrum required by PC-2467.
