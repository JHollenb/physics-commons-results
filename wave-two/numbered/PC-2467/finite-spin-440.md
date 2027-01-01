---
title: The linear 440 pole and the quadratic ringdown in GW250114
date: 2026-12-01
updated: 2026-12-31
---

# The linear \(440\) pole and the quadratic ringdown in GW250114

The finite-spin calculation gives the linear \(440\) pole a first-order response to the \(J^4\) term in the Einstein extension. This is an additional complex pole, with a different frequency and damping time from the quadratic \(220\times220\) tone. The extra pole improves the separation of \(J^2\) and \(J^4\) in the local pole equations. The conditional strain test measures how much of that information is accessible in GW250114. [Earlier observer audit](observer-audit.md) · Hard-problem status (workspace index note omitted from public bundle)

## Finite-spin response of the linear pole

For the action \(R+\eta J^2+\lambda J^4\), write \(J=C\cdot{}^\star C\), \(w_n=M\omega_n\), \(\bar\eta=\eta/M^6\), and \(\bar\lambda=\lambda/M^{14}\). The ADM mass and spin are fixed in the pole calculation. The first-order shift is \(\delta w_n=\bar\eta c_n^{(2)}+\bar\lambda c_n^{(4)}\), with time dependence \(e^{-i\omega t}\). The stationary metric, direct curvature bilinear and derivative of the Einstein Hessian are the same as in the \(220\) calculation. The reconstruction uses the \(m=4\) azimuthal derivatives and a Jacobi expansion for the spin-weighted spheroidal harmonic. For \(u=\cos\theta\), its spherical basis is proportional to

\[
  (1-u)^{(m-2)/2}(1+u)^{(m+2)/2}P_{\ell-m}^{(m-2,m+2)}(u).
\]

The \(m=4\) spherical harmonics through \(\ell=8\) agree with LAL's convention to \(8.4\times10^{-17}\) in the sampled values. The parity convention remains equatorial reflection because the azimuthal half-turn is \(+1\) for these even \(m\). [Hessian and contour derivation](finite-spin-220.md#the-first-order-pole-shift) · [Generalized mode reconstruction](checks/g22_kerr_pole_mode.py) · [Bilinear implementation](checks/g23_j4_finite_spin_pole.py)

At \(\chi=0.676\), \(w_{440}=1.12210249-0.08528409i\). Positive \(\lambda\) lowers the frequency and increases the damping of either parity. For the even mode the two fractional changes are \(\delta f/f=-5.45\,\bar\lambda\) and \(\delta\gamma/\gamma=77.7\,\bar\lambda\) in the isolated \(J^4\) model.

| Correction | Mirror even | Mirror odd | Largest change between contours |
| --- | ---: | ---: | ---: |
| \(c_{440}^{(2)}\) | \(-3.914717-0.782458i\) | \(-10.190570-1.674208i\) | \(2.48\times10^{-9}\) |
| \(c_{440}^{(4)}\) | \(-6.120224-6.626302i\) | \(-4.955883-11.966494i\) | \(3.36\times10^{-7}\) |

The second contour multiplies the horizon loop radius by the golden ratio \(\varphi\) and changes the ray angle, endpoint and quadrature. The linearized vacuum Ricci residual divided by the metric amplitude is below \(1.6\times10^{-14}\) at the sampled exterior points. Rigid rotation recovers \(-m=-4\) within \(3\times10^{-13}\). A separate comparison of the continued stationary Ricci and the source on both sides of the horizon cut and on the ray gives maximum source-normalized residuals of \(5.10\times10^{-9}\) for \(J^2\) and \(7.66\times10^{-8}\) for \(J^4\). [Contour, mode and angular records](artifacts/j4-440-response-2026-12-01.json) · [Continued Ricci checks](artifacts/j4-gw250114-440-conditional-2026-12-01.json)

At \(\chi=0.3\), comparison to the interpolated published \(J^2\) tables gives complex differences of \(1.23\times10^{-5}\) and \(3.76\times10^{-5}\) for the even and odd poles. Both are within the respective changes reported for adjacent orders in the spin expansion. At \(\chi=0.676\), the differences from the published fit are \(0.5485\) and \(0.6179\), or about 16% and 6.4% relative to the fit. The differences from the interpolated tabulation are \(1.7105\) and \(3.9016\), with order-change norms \(0.3443\) and \(3.8965\). These are separate numerical comparisons. Cano et al. use a finite spin expansion with Padé resummation and discuss the convergence of the higher angular modes. At the original audit cut the high-spin cross-method discrepancy was unresolved. [Published calculation, §§ III.3 and IV](https://arxiv.org/html/2409.04517v2) · [Authors' mode tables](https://github.com/pacmn91/BeyondKerrQNM) · [Raw tables and interpolations used here](artifacts/j4-440-response-2026-12-01.json)

### December 31, 2026: independent numerical corroboration

The original [submission #707](https://github.com/OpenRSI-Foundation/physics-commons/issues/707) was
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

At \(\chi=0.676\), the absolute differences between the archived values
and Qian's A-C2 values are \(4.42\times10^{-8}\), \(4.79\times10^{-8}\)
for \(J^2\) (even, odd) and \(4.01\times10^{-7}\), \(2.22\times10^{-7}\)
for \(J^4\). The new grid comparison supports spin-expansion truncation as
the explanation of the Cano discrepancy. The original numbers and
strain analysis below are unchanged; the follow-up does not establish
a full finite-coupling EFT prediction or a measured nonzero coupling.

## What an independent 440 pole adds

At fixed remnant parameters, a quadratic daughter with parents \(i,j\) has pole \(w_i+w_j\) and inherits \(\delta w_i+\delta w_j\). In particular, \(w_{440}-2w_{220}=0.0774773+0.0780113i\), and the even \(J^4\) derivative of the difference is \(-1.44201-4.74724i\). The complex ratio \((w_{440}-2w_{220})/w_{220}\) removes the common mass scale. The quadratic contribution supplies a test of the parent waveform and the linear \(440\) supplies another pole measurement. [Prior \(220\) calibration](finite-spin-220.md#numerical-result-and-controls) · [Quadratic mode model](https://arxiv.org/html/2601.05734v2)

For \(n\in\{221,440\}\), let \(D_n=\log(\gamma_n/\gamma_{220})\), \(F_n=\log(f_n/f_{220})\), and \(T=\log(\gamma_{220}/f_{220})\), with \(\gamma_n=-\operatorname{Im}\omega_n\) and \(f_n=\operatorname{Re}\omega_n/(2\pi)\). All five coordinates remove mass. At the Kerr reference, \(\partial_\chi T=-1.20036\). In each coordinate \(X\in\{D_n,F_n\}\), subtract \((\partial_\chi X/\partial_\chi T)\delta T\) to cancel the local spin derivative. The resulting dimensionless response at \(\chi=0.676\) is

\[
\begin{pmatrix}
D_{221,\perp}\\ F_{221,\perp}\\ D_{440,\perp}\\ F_{440,\perp}
\end{pmatrix}
=
\begin{pmatrix}
 0.621276 & 62.2462\\
 -0.0234135 & 1.47145\\
 7.12025 & 65.2387\\
 -1.16670 & -1.68543
\end{pmatrix}
\begin{pmatrix}\bar\eta\\\bar\lambda\end{pmatrix}
+O(\lVert(\bar\eta,\bar\lambda,\delta\chi)\rVert^2).
\]

In these unweighted coordinates the sine between the two columns rises from \(0.0613\) for \(220+221\) to \(0.634\) with \(440\). The smaller singular value rises from \(0.0381\) to \(4.583\). Substituting only the published even \(440\) \(J^2\) coefficient from the polynomial fit or interpolated tabulation gives sines \(0.633\) and \(0.668\). The three complex poles yield four real coordinates after removing mass and spin. A third curvature term would need a calibrated response outside the span of the two displayed columns and enough detector precision to resolve it. [Two-mode elimination](finite-spin-221.md#separate-j2-and-j4-with-the-same-two-poles) · [Numerical matrix and pole gaps](artifacts/j4-gw250114-440-conditional-2026-12-01.json)

## Conditional GW250114 strain test

The replay uses public H1 and L1 strain at 4096 Hz and the archived GR fits through \(0M_f\) and \(+2M_f\). The late segments start at \(6M_f\) and \(8M_f\) and each spans \(40M_f\). The archived first-difference covariance conditions late noise on the early samples. If \(J_E\) is the Jacobian of the early fit, including its regularizers, and \(J_L\) is the derivative of its conditional late prediction, the additional forecast covariance is \(U U^{\mathsf T}\), where \(U U^{\mathsf T}=J_L(J_E^{\mathsf T}J_E)^{-1}J_L^{\mathsf T}\). The late forecasts and parameter derivatives use the same samples and detector response. Each empirical background has 512 off-source clips and an added Gaussian draw from the forecast covariance. The four settings reuse the event and their time segments overlap. Early forecast and covariance (workspace source note omitted from public bundle) · [Public strain release](https://gwosc.org/eventapi/html/O4_Discovery_Papers/GW250114_082203/v1/)

The pole derivatives hold the GR complex source amplitudes at \(6M_f\). The linear \(440\) and \(441\) amplitudes come from fitting the residual \(h_{44}\) after subtracting the forecast ten-tone quadratic bundle. That reconstruction leaves about \(8.5\%\) of the forecast \(h_{44}\) in residual norm. Each linear amplitude has two free quadratures in the detector projection. The quadratic nuisance has one complex amplitude for the coherent bundle and another for a copy with 10% shorter decay times. The \(J^2\) and \(J^4\) waveform derivatives include the shifts of the ten daughter poles. A control freezes the daughter poles with the same amplitude nuisance. A separate arm fits remnant mass and spin locally in addition to propagating the early fit covariance. Source coefficient table (workspace source note omitted from public bundle) · [Native strain replay](checks/g28_j4_440_conditional_read.py)

For a forecast residual \(r\) and a coupling derivative \(q=P_\perp\partial_{\bar\lambda}h\), both in the conditional and forecast-whitened metric, the signed score is \(r^{\mathsf T}q/\lVert q\rVert\). Its Gaussian local scale is \(\sigma_{\bar\lambda}=1/\lVert q\rVert\). Here \(P_\perp\) removes the selected nuisance derivatives, including \(\partial_{\bar\eta}h\) in the joint profile. The injection dose sets the largest fractional linear-mode frequency or damping change to 5% among the calibrated modes. The finite-dose injections test the first-order strain derivative.

### Overtone and covariance controls

For the \(223\) overtone the long ray and initial Leaver truncation missed the rigid rotation value \(-2\) by about 0.4 at the first early-fit spin. Using 4,800 Leaver terms and two shorter ray contours brings the rotation errors below \(1.2\times10^{-5}\) at both early-fit spins and at the event median. The \(J^2\) and \(J^4\) shifts agree to \(2.5\times10^{-5}\) relative across those contours. For the two archived early fits the even \(J^4\) coefficients are \(-293.7453-69.7450i\) and \(-291.3300-71.5800i\). The event-median \(222\) shifts also agree on the two short contours to \(8.6\times10^{-9}\) relative. The earlier \(223\) arm projects its frequency and damping derivatives out of its own waveform and every quadratic daughter that contains it. [Short contours and initial rotation controls](artifacts/j4-gw250114-440-conditional-2026-12-01.json)

Unit column scaling is needed before forming the nuisance basis. Strain amplitudes and physical parameter derivatives otherwise differ enough in numerical scale for the first replay to drop nuisance directions. In the corrected replay the early-informed coherent nuisance basis has 16 columns with calibrated \(223\) and rank 16. Adding free remnant mass and spin gives rank 18. Rescaling the columns across 24 orders of magnitude changes the projected coupling direction by less than \(5\times10^{-15}\) of the input norm. The early covariance uses the archived optimizer's difference step at the frozen fit. Its eight reported parameter standard deviations match the archive within \(8\times10^{-8}\) relative. A wider centered difference control changes the archived standard deviations by at most 6.2% and leaves the reach conclusion intact. [Numerical controls and first replay](artifacts/j4-gw250114-440-conditional-2026-12-01.json)

### Measured reach

The table uses the calibrated \(223\), both quadratic nuisance templates, the original early fit covariance, and a local profile over \(J^2\), mass and spin. In the amplitude column the predicted linear \(440\) is projected off the other five linear amplitudes and the two quadratic templates. A 5% change in the most responsive pole component corresponds to \(\lvert\bar\lambda\rvert\simeq7.7\times10^{-5}\) in this six-mode model.

| Early cut | Late start | Forecast linear \(440\) SNR | \(\sigma_{\bar\lambda}\), \(440\) held at Kerr | \(\sigma_{\bar\lambda}\), \(440\) shifted | Signed score, \(440\) shifted | SNR at the 5% dose |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| \(0M_f\) | \(6M_f\) | 0.0502 | 0.119 | 0.0743 | −1.45 | 0.00104 |
| \(0M_f\) | \(8M_f\) | 0.0444 | 0.218 | 0.254 | +0.61 | 0.000305 |
| \(+2M_f\) | \(6M_f\) | 0.0506 | 0.122 | 0.0765 | −1.49 | 0.00101 |
| \(+2M_f\) | \(8M_f\) | 0.0451 | 0.223 | 0.273 | +0.61 | 0.000285 |

Allowing \(440\) to shift increases the joint local response norm by about 60% at \(6M_f\) and decreases it at \(8M_f\). The signed scores in the table have two-sided off-source tails between 0.119 and 0.540. The linear amplitude tails range from 0.195 to 0.361. In the four joint panels the 5% injections give the same 26 threshold crossings in 512 clips as the respective null draws. This SNR applies to the linear \(440\) after late conditioning and nuisance projection. The published full-signal \((4,4)\) multipole has a different time interval and includes all modeled content of that multipole. [Native statistics and injections](artifacts/j4-gw250114-440-conditional-2026-12-01.json) · [Published full-signal multipole](https://gwosc.org/eventapi/html/O4_Discovery_Papers/GW250114_082203/v1/)

The comparison that frees the \(223\) frequency and damping has a large positive residual score at \(6M_f\) under the free-remnant quadratic model. It has similar scores with the daughter poles frozen and loses the feature at \(8M_f\) or with the direct \(223\) calibration. The score is thousands of times the expected score increment from the 5% injection in that profile. Its dependence on the source model and the window leaves the physical sign unresolved. The current calculation holds excitation coefficients at their GR values and measures local frequency and damping directions. The physical coupling still needs a resolved independent pole or stronger external remnant information and a joint waveform that accounts for excitation corrections. In a heavy scalar tower completion, the inferred local \(\lambda\) would include both contact and exchange. The Golden Bridge integral gives the separate exchange forward model. [Model comparisons and off-source controls](artifacts/j4-gw250114-440-conditional-2026-12-01.json) · Golden Bridge matching and contact ambiguity · Base-109 stationary inverse

## Replay

From the workspace root, compute the first \(440\) panel with the following command. The second contour and low-spin settings are stored in the pole artifact. For the shorter overtone replays instantiate `KerrSectoralMode(spin, overtone=n, terms=4800)` and pass each recorded settings object to `evaluate_panel` as an `argparse.Namespace`. The strain artifact contains the two exact `calibrated_223_input` objects used in the archive replay. [Mode and contour settings](artifacts/j4-440-response-2026-12-01.json) · [Short overtone settings and input hashes](artifacts/j4-gw250114-440-conditional-2026-12-01.json)

~~~sh
uv run --with qnm==0.4.4 --with sympy --with mpmath python -B \
  research/papers/extra-term-audit/checks/g23_j4_finite_spin_pole.py \
  --spin .676 --m 4 --overtone 0 --radius .22 --ray-angle 1.15 --end 55 \
  --order 11 --angular 38 --ell 38 --radial 106 --transport 76 \
  --powers 2 4 --parity 1 -1 --out /tmp/j4-c440.json
~~~

For the strain replay, extract `calibrated_223_input` to a JSON file. Supply the archived forecast code directory, early results and quadratic coefficient table, the two public strain files as `H1.h5` and `L1.h5`, and the finite-spin pole artifact. Set `LAL_DATA_PATH` to the released NRSur7dq4 and remnant model files. The saved run arguments and hashes identify the files. For the free-\(223\) comparison, omit `--calibrated-223`. The wider centered covariance comparison uses `--centered-early-jacobian`. [Conditional strain script](checks/g28_j4_440_conditional_read.py) · [Public surrogate models](https://dcc.ligo.org/LIGO-T2500012/public) · [Strain results and job records](artifacts/j4-gw250114-440-conditional-2026-12-01.json)
