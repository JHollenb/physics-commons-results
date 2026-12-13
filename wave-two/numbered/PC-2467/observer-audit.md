---
title: What the existing work adds to a signed ringdown measurement
date: 2026-12-01
---

# What the existing work adds to a signed ringdown measurement

The archived early-time quadratic bundle gives a feasible way to retain a linear \(440\) measurement in the GW250114 model. Projecting out that one coherent waveform retains \(51\%\)–\(65\%\) of the least visible \(440\) direction. A free-phase detuned bundle reduces the range to \(15\%\)–\(29\%\). Free amplitudes and phases for all ten quadratic tones leave about \(3\%\). The \(220+221\) fit supplies two real pole contrasts after removing mass and spin, so a validated linear \(440\) would add room for another curvature coefficient. Two-pole derivation and strain results · [Projection and replay data](artifacts/j4-ringdown-observer-audit-2026-12-01.json)

## A mirror split removes the Kerr pole

The main Linearization Boundary paper recovers signed information with a displaced quadratic read. The tower paper gives its signed trace analogue. The physical operation available here is a difference of two resolved poles. For mirror-even and mirror-odd modes on the same remnant, the Kerr contribution is identical. At first order let \(d_k=c_{\rm even}^{(k)}-c_{\rm odd}^{(k)}\), and let \(w_K=M\omega_K\). Then

\[
w_K\,\frac{\omega_{\rm even}-\omega_{\rm odd}}{\omega_{\rm even}}
=d_2\,\frac{\eta}{M^6}+d_4\,\frac{\lambda}{M^{14}}+O(\bar\eta^2,\bar\lambda^2,\bar\eta\bar\lambda).
\]

The ratio removes the overall mass scale. The Kerr spin derivative of the ratio is zero at zero coupling. The response coefficients are evaluated at the reference spin. Writing the complex right-hand side as \(z\), the signed \(J^4\) inverse is \(\operatorname{Im}(\bar d_2 z)/\operatorname{Im}(\bar d_2d_4)\). Main paper §5.3 · Tower paper §4.1 · Finite-spin parity calculation

| Mirror pair at \(\chi=0.676\) | \(d_2\) | \(d_4\) | Determinant | Sine between response columns |
| --- | ---: | ---: | ---: | ---: |
| \(220\) | \(0.33018+0.68077i\) | \(0.93951+5.15034i\) | \(1.06094\) | \(0.2678\) |
| \(221\) | \(2.60908+0.62554i\) | \(39.07848-18.29394i\) | \(-72.17567\) | \(0.6234\) |

The second numerical contour reproduces the two determinants to about \(3\times10^{-7}\) and \(5.4\times10^{-4}\) in absolute units. The even-only \(220+221\) log-ratio columns have sine \(0.0612\). These angles describe the separation of the calibrated responses in their respective coordinates. The measured waveform errors determine the useful separation. [Fundamental coefficients](artifacts/j4-finite-spin-c220-2026-12-01.json) · [Overtone coefficients](artifacts/j4-221-response-2026-12-01.json)

The aligned-spin selection rule removes the mirror-odd branches at the source. For a source with both branches excited, their splitting provides a separate measurement if the poles or their known polarization waveforms can be resolved. The detector-network theorem concerns the strain polarizations \(h_+\) and \(h_\times\). Their separation leaves a second inversion for the mirror amplitudes. In the spherical \((2,2)\) envelope for equatorial parity \(s=\pm1\), write \(h=u z+s v\bar z\), with \(z=Ae^{-i\omega t}\), \(u=(1+\cos\iota)^2\), and \(v=(1-\cos\iota)^2\). The analytic response columns of the network in the degenerate Kerr limit are

\[
F\begin{pmatrix}u+v & u-v\\ i(u-v)&i(u+v)\end{pmatrix},
\qquad F=(F_+,F_\times).
\]

The determinant of the mixing matrix is \(4iuv\). Face-on and face-off orientations therefore hide the distinction at a coincident pole even for rank-two \(F\). At the published GW250114 reference, \(v/u=0.02033\) and the equal-weight H1 and L1 antenna matrix has condition number \(10.19\). The combined spherical parity matrix has condition number \(253.0\), with column overlap \(0.999969\). These are geometric checks at a fixed inclination. The parity selection rule and the antenna conditioning are independent constraints. Aligned-spin proof · Detector-network theorem · [Published reference sky and timing](https://arxiv.org/html/2509.08054v1)

## What survives in the strain

The Gaussian paper and the hidden-information paper suggest retaining the component orthogonal to calibrated nuisances. The native likelihood already whitens and projects the strain derivatives. As a check, impose the same spherical ellipticity on the two even modes, then allow a shared ellipticity and polarization-angle derivative. At the archived free-remnant Kerr points this gives local \(\sigma_x=0.02311\) and \(0.02565\) at \(6M\) and \(8M\), compared with \(0.02273\) and \(0.02445\) using independent polarization quadratures. The tied-envelope errors are slightly larger in both windows. The remnant points and antenna geometry are frozen for the diagnostic. The window-power, Gaussian read and fidelity methods can preserve distinguishability from the supplied waveform. Linear combinations of the same strain can only preserve or reduce its score rank. Gaussian paired quadratures · Signed nuisance contrast · Golden clock and fidelity proof

The other candidate is the linear \(440\) pole. At \(\chi=0.676\) its Kerr frequency is \(M\omega_{440}=1.12210-0.08528i\), while \(2M\omega_{220}=1.04463-0.16330i\). The quadratic pole changes at twice the fundamental's shift when only the parent frequency changes. It adds no independent pole response to that model. A linear \(440\) measurement could add up to two real pole coordinates. It needs an explicit separation from the quadratic read in the same samples. The published full-signal study constrains the \(440\) frequency with a modeled mode amplitude and reports weak damping sensitivity. A separate nonlinear study fits a coherent ten-tone quadratic contribution in the \((4,4)\) multipole. [LVK spectroscopy](https://arxiv.org/html/2509.08099v1) · [Nonlinear ringdown analysis](https://arxiv.org/html/2601.05734v2)

On the archived 4096 Hz H1 and L1 \(6M\) and \(8M\) windows, project the linear \(440\) quadratures off the \(220\) and \(221\) amplitudes first. Adding freely varying quadratic amplitudes leaves \(40\%\)–\(46\%\) of the linear \(440\) amplitude norm for \(220\times220\) alone, \(17\%\)–\(20\%\) for the three pairs through \(221\), and \(3.0\%\)–\(3.4\%\) for all ten pairs through \(223\). The ranges are the extrema of the singular values of the residual projection on the preprojected \(440\) subspace. They quantify waveform separation at unit norm. The astrophysical amplitude and its detection remain separate. An identical-\(440\) amplitude control leaves less than \(7\times10^{-15}\). [Native projection code](checks/g27_j4_ringdown_observer_audit.py)

### Retain the relative phases from the early data

The earlier waveform study supplies the missing lower-dimensional nuisance model. Its parent amplitudes \(A_i\) from \(220\)–\(223\), inferred from the early-only NRSur7dq4 waveform, predict the daughter amplitudes \(\mathcal R_{ij} A_i A_j\). Replaying the archived early fits at the nominal peak and at \(+2M_f\) reproduces their fitted remnant masses, spins and parent residuals. Use those relative amplitudes in the two native detector windows and allow the entire bundle a free complex amplitude. The result uses the published sky and a fixed spherical polarization envelope for its angular factors.

| Quadratic nuisance allowed | \(440\) norm retained in the least visible direction |
| --- | ---: |
| Freely varying quadratures on all ten tones | 2.9%–3.1% |
| One coherent bundle with a free complex amplitude | 51.0%–65.0% |
| Coherent bundle and independently scaled and phased copy with 10% shorter damping times | 15.1%–28.6% |

The reported ranges cover both starts, both frozen early fits, and the archived free-Kerr and full-signal remnant reference points. The ten quadratic ratio tables overlap through \(\chi=0.75\). The full-signal reference \(\chi=0.67613\) lies inside that range. The free-Kerr references \(\chi\simeq0.767,0.795\) use the earlier low-spin amplitudes with either their original poles or the poles at the free-Kerr reference. The latter is a shape stress test with fixed relative amplitudes. These estimates hold the source shapes fixed. A joint physical likelihood needs the propagated early fit covariance, the uncertainty of the quadratic source model and the calibrated finite-spin \(440\) response. Earlier conditional-noise fit · Complex quadratic coefficients · [Native panels and reconstructed parents](artifacts/j4-ringdown-observer-audit-2026-12-01.json)

## Related work with different physical inputs

| Workspace work | What carries over |
| --- | --- |
| Base-109 radial inverse and the stationary Kerr calculation | The leading radial powers \(x^{10},x^{22},x^{24}\) with \(x=r_H/r\) distinguish \(J^2,I^2J^2,J^4\) with a common offset on two golden branches. The next physical row needs the corresponding wave response on a measured mode. Rotating quadrupole and current octupole moments provide independent source observables, with weak reach on the archived inspiral strain. Radial inverse and fifth-reading control · Inspiral sensitivity |
| Static and dynamical directions hidden by Kerr | The Weyl speciality discriminant gives a real tidal response in directions invisible to the stationary metric. At zero spin the bare \(J^4\) quadratic action vanishes. The available electric tidal release leaves the small predictions outside its tested prior support. A calibrated magnetic or other finite-frequency response would give a new measurement with different curvature dependence. Weyl-kernel wave and tidal calculation |
| Golden Bridge appendix and clock receiver | The rechecked theta integral fixes the positive exchange \(\lambda_{\rm ex}=0.0885274295168\,\gamma^2/(2\mu^2)\) at \(r_0=1/109\) for the stipulated tower. The local contact remains an independent contribution to \(\lambda\). The crossed-wave combination \(H_1-H_3/3\) is an existing absolute signed read given a calibrated source. The Einstein–Maxwell gradiometer and stress pointer explain how to preserve a reference phase in that kind of measurement. Integral verification · Absolute crossed-wave read · Continuum stress pointer |
| Electromagnetic invisibility and the portal phase controls | These motivated fixing the detector-visible powers and perturbing only the hidden phases. That transfer already distinguishes the original relative phases of the quadratic bundle from all 108 broad base-109 phase controls on four numerical mergers at \(4M\). The existing detector replay of the phase contrast has expected SNR \(0.0034\) against its detuned rival. Phase controls and strain replay |
| Earlier-only ringdown prediction | This already predicts the ten quadratic tones from \(h_{22}\) parent amplitudes and calibrated complex coefficients on disjoint early strain. It uses the late conditional-noise covariance \(C_{LL}-C_{LE}C_{EE}^{-1}C_{EL}\) and carries early fit uncertainty into the scoring window. It is a direct source of a calibrated lower-dimensional quadratic nuisance model, with its own phase ambiguity and weak off-source injection reach. Early–late construction and two-event replay |

The follow-up extends the stationary Kerr and contour-bilinear calculation to \(\ell=m=4\). Two contours give \(c_{440}^{(4)}=-6.1202-6.6263i\) for the even branch at the event spin. The projected template norm here describes geometric distinguishability. The follow-up uses the early source amplitude and covariance on the conditional strain to evaluate the available signal. Finite-spin calibration and strain result · [Mode reconstruction](checks/g22_kerr_pole_mode.py)

## Reproduce the native projection

The unchanged H1 and L1 strain hashes and timing settings match the two-mode run. The independent-quadrature \(\sigma_x\) values reproduce that run to \(5\times10^{-17}\) in absolute units. The archived projections are from mrun jobs job-437de66d53e7 and job-4ce9ad25abb9. The JSON contains the full coherent_predictions object used as the optional coherent-predictions input and records its hash. The early bundle comes from qnm_prediction at its \(6M_f\) anchor, multiplied by the existing daughter_coefficients and interpolate_ratios functions. These inputs and the recorded argument list rerun the projection in the same public strain environment. [Projection code](checks/g27_j4_ringdown_observer_audit.py) · Early reconstruction code · [Input hashes and results](artifacts/j4-ringdown-observer-audit-2026-12-01.json)
