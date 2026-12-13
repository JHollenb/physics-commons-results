---
title: The J⁴ overtone and the two-pole GW250114 fit
date: 2026-12-01
---

# The \(J^4\) overtone and the two-pole GW250114 fit

The finite-spin \(221\) mode shifts by \(c_{221}\lambda/M^{14}\) in \(M\omega_{221}\) for the isolated \(R+\lambda J^4\) action, with \(J=C\cdot{}^\star C\). At \(\chi=0.676\), \(c_{221}=-2.0487-18.2922i\) for the mirror-even mode and \(-41.1271+0.0017i\) for the mirror-odd mode. The two contours differ in complex norm by \(4.4\times10^{-5}\) for the even mode and \(1.6\times10^{-4}\) for the odd mode. The even overtone's damping shift per unit coupling is 19.5 times the fundamental's in absolute units. [Fundamental and derivation](finite-spin-220.md) · [Overtone and spin panels](artifacts/j4-221-response-2026-12-01.json)

## Overtone calibration

Use the same stationary correction, mode reconstruction and action bilinear as for \(220\), and replace the Leaver root by the \(n=1\) root. The Kerr value is \(M\omega_{221}=0.5101621-0.2469605i\). Both numerical contours continue the same horizon exponent and use a decaying outgoing ray. The comparison changes the radius by \(\varphi\), the ray angle and length, and the radial and angular grids.

The even \(J^2\) control gives \(-1.4330-0.6185i\), within \(0.74\%\) of the published fit. Interpolation of the four nearby published numerical values gives \(-1.4936-0.6466i\), differing by \(0.0668\) in complex norm. Their reported last-order spin variation has a norm of \(0.0790\) at this spin. The numerical \(J^4\) responses of both modes are evaluated at fixed ADM mass and angular momentum. [Solver and overtone switch](checks/g23_j4_finite_spin_pole.py) · [Published reference table](https://github.com/pacmn91/BeyondKerrQNM/blob/0afe6281bec6a6224bfd55fe4600d5966c6a7135/QNM_shifts/quartic_2_domega_plus_l2_m2_n1.txt) · [Published spin convergence analysis](https://arxiv.org/html/2409.04517v2)

The complex spin interpolation uses 14 anchors. At \(\chi=0.7868\), chosen after the first ringdown-only fit, a new direct contour solve gives absolute interpolation errors of \(0.01058\) and \(0.00906\) in \(c_{220}\) and \(c_{221}\). These correspond to \(0.0370\%\) and \(0.0248\%\) of the respective direct responses. [Held-out spin and native replay](artifacts/j4-gw250114-two-mode-2026-12-01.json)

The damping convention is \(\gamma_n=-\operatorname{Im}\omega_n>0\). For the even modes at \(\chi=0.676\), \(\delta\gamma_{221}/\gamma_{221}=74.07\,\bar\lambda\) and \(\delta\gamma_{220}/\gamma_{220}=11.51\,\bar\lambda\), with \(\bar\lambda=\lambda/M^{14}\) for the actual remnant. At the old \(6M\) length limit, the overtone's first-order damping correction has order-one fractional size. This motivates checking the likelihood on matched ranges where both modes decay.

## Remove the common remnant mass

Let \(w_n(\chi)=M\omega_n^{\rm Kerr}\), \(c_n=c_{22n}\), and take complex frequencies in one common frame. The ratio removes the factor \(1/M\), including any common redshift.

\[
r=\frac{\omega_{221}}{\omega_{220}}
=r_0+\bar\lambda r_1+O(\bar\lambda^2),\qquad
r_0=\frac{w_1}{w_0},\quad r_1=\frac{c_1-r_0c_0}{w_0}.
\]

For a small change about the reference \(\chi\), \(\delta r=r_\chi\delta\chi+r_1\bar\lambda\), where \(r_\chi=\partial_\chi r_0\). For \(\operatorname{Im}(\bar r_\chi r_1)\ne0\), the signed first-order inverse is

\[
\bar\lambda=
\frac{\operatorname{Im}[\bar r_\chi\,\delta r]}
     {\operatorname{Im}[\bar r_\chi\,r_1]} .
\]

At \(\chi=0.676\), \(r_0=1.02559-0.31250i\), \(r_\chi=-0.04397+0.37947i\), and \(r_1=6.47943-33.56346i\). The determinant is \(-0.9830\). The component of \(r_1\) normal to the Kerr curve is \(7.53\%\) of its magnitude. This is a locally invertible signed read with weak separation from spin. The detector calculation also projects off the fitted mode amplitudes and nuisance remnant coordinates using the measured strain covariance. Signed contrasts with nuisance responses (workspace source note omitted from public bundle) · [Pole-ratio and waveform implementation](checks/g25_j4_two_mode_fit.py)

The complex ratio removes the common complex phase along with the mass scale. Three real ratios can retain that phase information. In particular, define \(D=\log(\gamma_1/\gamma_0)\) and \(T=\log(\gamma_0/\operatorname{Re}\omega_0)\). At \(\chi=0.676\),

\[
\begin{aligned}
\delta D&=-0.0237430\,\delta\chi+62.5624\,\bar\lambda,\\
\delta T&=-1.20036\,\delta\chi+15.9855\,\bar\lambda,\\
\delta D-0.0197799\,\delta T&=62.2462\,\bar\lambda .
\end{aligned}
\]

The last expression has positive gain. Across the 14 sampled spins the Kerr damping ratio \(\gamma_1/\gamma_0\) runs from \(3.0130\) to \(3.0345\). The third real ratio \(F=\log(\operatorname{Re}\omega_1/\operatorname{Re}\omega_0)\) gives \(\delta F+0.0631056\,\delta T=1.47145\,\bar\lambda\) after the same spin cancellation. Equivalently, if the two fundamental observables set the apparent Kerr mass and spin, the overtone retains log damping and log frequency deviations of \(62.2462\,\bar\lambda\) and \(1.47145\,\bar\lambda\). At \(\bar\lambda=0.00525\) these are \(0.327\) and \(0.00773\). The LVK \(6M\) analysis with free overtone deviations constrains its log frequency to roughly \(\pm0.3\) around its median and reports that its log damping remains prior-limited. This identifies which of those two measurements directly tests the isolated interaction. [LVK spectroscopy](https://arxiv.org/html/2509.08054v1#S4)

### Separate \(J^2\) and \(J^4\) with the same two poles

For the joint action \(R+\eta J^2+\lambda J^4\), set \(\bar\eta=\eta/M^6\). At first order the two independent responses add. Each real pole frequency contributes a fractional derivative \(\operatorname{Re}c_n/\operatorname{Re}w_n\) and each damping rate contributes \(\operatorname{Im}c_n/\operatorname{Im}w_n\). Use the independently checked even \(J^2\) coefficients \(c_{220}^{(2)}=-1.312784-0.146802i\) and \(c_{221}^{(2)}=-1.432991-0.618525i\). The mass-free, spin-canceled system at \(\chi=0.676\) is

\[
\begin{pmatrix}
D_\perp\\F_\perp
\end{pmatrix}
=\begin{pmatrix}
0.621276 & 62.2462\\
-0.0234135 & 1.47145
\end{pmatrix}
\begin{pmatrix}
\bar\eta\\\bar\lambda
\end{pmatrix},
\qquad
D_\perp=\delta D-0.0197799\,\delta T,\quad
F_\perp=\delta F+0.0631056\,\delta T .
\]

The determinant is \(2.37157\) on the first contour and \(2.37195\) on the golden-ratio contour. Thus \(D_\perp+26.5350\,F_\perp=101.291\,\bar\lambda\) cancels \(\bar\eta\) as well. Its frequency coefficient quantifies the precision required in the second observable. The normalized determinant is \(0.0612\), the sine of the angle between the two response columns in these log-ratio coordinates. The two complex poles provide two real directions after mass and spin are removed. Fitting a third independent curvature coefficient with the same remnant requires another observable or independent constraint. [Fundamental \(J^2\) control](artifacts/j4-finite-spin-c220-2026-12-01.json) · [Both response matrices](artifacts/j4-gw250114-two-mode-2026-12-01.json)

## Public remnant records

The discovery release's area file contains initial-area and SNR samples for 16 cuts. A separate file, `pre_-40M_with_lnL_cut.dat`, contains 8,175 joint progenitor samples for the reference \(-40M\) cut. Its SNR array exactly matches the corresponding area-file array. The released \(6M\) two-mode remnant samples come from post-merger strain under a Kerr spectrum. Their central 90% spin interval of \(0.595\)–\(0.815\) informed the extension of the response grid to \(0.55\)–\(0.86\). The LVK consistency study uses a frequency split and supplies a separate comparison. [Time-domain discovery analysis and supplement](https://arxiv.org/html/2509.08054v1) · [Public discovery data](https://zenodo.org/records/16877102) · [Frequency-split comparison](https://arxiv.org/html/2509.08099v1)

## Native two-mode comparison

The amplitude-marginalized fit uses the public H1 and L1 strain and the same 64 GR full-signal remnant draws as the \(220\) study. At each draw \(x=\lambda/M_{\rm src,med}^{14}\) is rescaled to that draw's own source mass, while the detector-frame mass sets the frequency conversion. At \(6M\) and \(8M\), compare the \(220+221\) templates with both shifts applied to the original prescription that holds \(221\) at Kerr. They use the same amplitude priors, detector covariance, draw list and coupling support. For each retained draw evaluate the fractional damping derivatives \(\partial_x\gamma_n/\gamma_n\) at \(x=0\). Their largest absolute value gives the symmetric half width \(x_*=1/\max_{i,n}|\partial_x\gamma_{i,n}/\gamma_{i,n}|=0.0105072\) for decaying templates. Quarter and half supports are also evaluated. Near the full support edge some first-order corrections approach unity.

The primary replay uses the published sky and merger time with 4096 Hz public strain and \(0.1055\) s per detector. The actual \(6M\) starts are GPS \(1420878141.2209473\) at H1 and \(1420878141.2185059\) at L1. At \(6M\) the archived reference requested starts about \(65\) and \(117\) microseconds later after accounting for the sky delay. A comparison uses the archived reference and its 2048 Hz conditioning. The published analysis also uses finer raw timing and a longer integration window. [LVK timing and conditioning](https://arxiv.org/html/2509.08054v1)

The free-remnant check profiles the two complex mode amplitudes in each polarization and optimizes \(M_{\rm det}\) and \(\chi\) over the tabulated domain, with the redshift fixed for the conversion to \(x\). A separate local read uses the whitened derivative of the strain with respect to \(x\), then projects it off amplitude, mass and spin derivatives. The determinant of the pole ratio is an identifiability check. The projected strain norm and profile likelihood characterize the actual measurement. [Likelihood, profiling and injection code](checks/g25_j4_two_mode_fit.py) · [Data conditioning and prior fit](finite-spin-220.md#signed-fit-to-gw250114)

| Window, 4096 Hz | Overtone treatment | \(P(x<0)\) | Central 90% in \(10^3x\) | \(Q_{90}(|\lambda|^{1/14})\) |
| --- | --- | ---: | ---: | ---: |
| \(6M\) | Shared \(J^4\) shift | 0.904 | \([-4.965,\ 1.013]\) | 63.146 km |
| \(6M\) | Kerr \(221\) | 0.630 | \([-4.770,\ 4.013]\) | 62.985 km |
| \(8M\) | Shared \(J^4\) shift | 0.855 | \([-4.918,\ 1.843]\) | 63.078 km |
| \(8M\) | Kerr \(221\) | 0.646 | \([-4.848,\ 4.037]\) | 63.069 km |

The uniform half-support prior alone gives \(63.158\) km at 90%. On quarter and full support the shared-shift \(6M\) read gives \(P(x<0)=0.804\) and \(0.915\), with corresponding lengths \(60.230\) and \(63.951\) km. Zero stays inside both central 90% intervals. On half support the shared-shift log evidence relative to GR is \(0.464\) at \(6M\) and \(0.205\) at \(8M\). The archived 2048 Hz replay gives shared-shift negative probabilities of \(0.926\) and \(0.821\) on half support. Refining the coupling and amplitude quadratures in that replay changes the four reported half-support lengths by less than \(0.001\) km. [Both timing conventions and prior sweeps](artifacts/j4-gw250114-two-mode-2026-12-01.json)

In the 4096 Hz fit with no remnant distribution, the best negative scan point improves \(\chi^2\) by \(3.080\) at \(6M\) and \(1.726\) at \(8M\) relative to the free-remnant GR peak. At \(6M\) the fit moves from \(M_{\rm det}=72.59M_\odot,\ \chi=0.7671\) at GR to \(61.28M_\odot,\ \chi=0.6238\) at \(x=-0.001970\). The best points are internal to the scan and change the overtone damping by about half. The whitened strain retains \(0.249\%\) and \(0.152\%\) of the amplitude-projected coupling information after projecting off free mass and spin. The resulting local \(\sigma_x\) is \(0.0227\) and \(0.0245\), respectively. These errors describe a linearized direction near the free Kerr fit.

For \(24\) off-source noise windows at \(6M\), the 90% intervals cover the fixed-remnant injection in \(23/24\), \(24/24\) and \(22/24\) trials at \(x=0,+x_*/4,-x_*/4\). They exclude zero in \(1/24\), \(3/24\) and \(0/24\) of those trials. The first-order, mirror-even two-mode result calibrates a signed detector observable. GW250114's sign preference remains conditional on the first-order waveform, data start and remnant information. [Free-remnant profiles and individual injections](artifacts/j4-gw250114-two-mode-2026-12-01.json)

### Remnant information from before merger

The NRSur7dq4Remnant calculation at 20 Hz maps all 8,175 joint pre-merger rows to detector-frame mass and spin. The redshift comes from each row's luminosity distance in Planck15. At the public reference sample the calculation reproduces the released detector mass and spin to better than \(2\times10^{-12}\) in their respective units and the source mass to \(2\times10^{-8}M_\odot\). The predicted \(5/50/95\) percentiles are \(66.29/69.66/73.98M_\odot\) for detector-frame mass, \(0.639/0.703/0.776\) for spin and \(60.09/62.97/66.65M_\odot\) for source mass. The fit evaluates 64 draws with the same random seed, and their spin range stays inside the calibrated ringdown grid. The remnant model extrapolates past a component spin of \(0.81\) on 1,420 of the 8,175 initial rows and on 16 of the 64 fit draws. Remnant conversion code (workspace source omitted from public bundle) · [Official remnant fit data](https://dcc.ligo.org/LIGO-T2500012/public)

The wider pre-merger mass and spin distribution gives a smaller decaying-template cap \(x_*=0.00725956\) for the selected draws. For the direct comparison with the same full-signal remnant fit, use the common \(|x|\le0.00362978\) support, which gives a \(61.511\) km prior 90% upper length. The likelihood fits use the same 4096 Hz analysis windows and fixed sky position.

| Window | GR remnant input | \(P(x<0)\), shared shift | Central 90% in \(10^3x\) | \(\log(Z_{J^4}/Z_{\rm GR})\) |
| --- | --- | ---: | ---: | ---: |
| \(6M\) | Full signal | 0.862 | \([-3.496,\ 1.383]\) | 0.393 |
| \(6M\) | Pre-merger only | 0.697 | \([-3.296,\ 2.037]\) | −0.313 |
| \(8M\) | Full signal | 0.809 | \([-3.466,\ 1.916]\) | 0.202 |
| \(8M\) | Pre-merger only | 0.765 | \([-3.319,\ 1.776]\) | −0.167 |

The negative trend persists with the pre-merger time cut and weakens on matched support. The \(61.22\) and \(61.26\) km upper lengths track the chosen prior. The pre-merger comparison assumes the GR remnant map and approximates the likelihoods of the disjoint time windows as independent. The fit uses the isolated first-order pole response with no higher-order waveform or other curvature operators. The two-operator inverse supplies the measurement equation for a joint \(J^2,J^4\) inference, whose frequency and damping precision remains to be established. [Matched-support posteriors, remnant draws and input hashes](artifacts/j4-gw250114-two-mode-2026-12-01.json)

The related-work audit checks how the mirror split, a common polarization envelope and a separate linear \(440\) template behave on these windows. It also finds an earlier waveform prediction with a conditional-noise treatment across the time cut. [Detector geometry, quadratic interference and source-calibration audit](observer-audit.md)

The direct \(440\) calculation extends the two-mode inverse to four real mass- and spin-independent contrasts. Its strain replay propagates the early forecast covariance and allows the coherent quadratic waveforms along with the linear modes. [Three-pole inverse and conditional strain](finite-spin-440.md)
