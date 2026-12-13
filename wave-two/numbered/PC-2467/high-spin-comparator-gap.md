# High-spin \(J^2\) comparator gap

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
their contour and residual controls, but a fully converged independent
high-spin \(J^2\) comparison is still required.

## Precise unclosed fallback benchmark

If PC-2467 maintainers want a narrower benchmark rather than the partial
solution, the unclosed task is:

> At fixed ADM mass and angular momentum, reproduce the mirror-even and
> mirror-odd \(J^2\) \(440\) pole shifts on Kerr for
> \(\chi\in[0.638,0.716]\) with a declared spectral/contour error below
> \(10^{-3}\) in complex norm, reconcile the direct contour with the
> published slow-spin table, and only then compare the \(J^4\) 440 response
> on the same validated implementation.

The computed baseline is the table above, plus the low-spin agreement at
\(\chi=0.3\). The fallback remains open because the high-spin comparator has
not yet supplied an independent converged reference.
