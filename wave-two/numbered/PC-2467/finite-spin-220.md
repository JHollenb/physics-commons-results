---
title: The J⁴ Kerr ringdown at the GW250114 spin
date: 2026-12-01
---

# The \(J^4\) Kerr ringdown at the GW250114 spin

At the median GW250114 spin \(\chi=0.676\), the first-order mirror-even ringdown coefficient is \(c_{220}\simeq-2.3391-0.9395i\) for the isolated action \(R+\lambda J^4\), with \(J=C\cdot{}^\star C\). The convention is \(M\delta\omega_{220}=c_{220}(\chi)\lambda/M^{14}\) at fixed ADM mass and spin, with time dependence \(e^{-i\omega t}\). Positive \(\lambda\) lowers the oscillation frequency and increases the damping rate. Stationary reconstruction (workspace source note omitted from public bundle) · Leading spin coefficient (workspace source note omitted from public bundle)

## The dynamical mode and the adjoint

Set \(M=1\). The outgoing and ingoing conditions are imposed in the same spin-\(-2\) Teukolsky mode, with \(z=(r-r_+)/(r-r_-)\) and

\[
R_{-2}=e^{i\omega r}(r-r_+)^\xi(r-r_-)^{3+2i\omega-\xi}\sum_{n\ge0}a_n z^n,
\qquad
\xi=2-\frac{i(2r_+\omega-am)}{r_+-r_-}.
\]

The minimal solution is recovered by backward continued-fraction ratios. The spin-weighted angular mixing coefficients give the spheroidal mode. Applying the ingoing radiation-gauge Hertz operator to the separated solution, then adding or subtracting its equatorial reflection, gives the two complex metric modes of definite parity. For \(m=2\), the azimuthal half-turn in spatial inversion contributes \(+1\). The parity-even action leaves the two modes uncoupled, so each has its own scalar solvability condition. Pullback by \((t,\phi)\mapsto(-t,-\phi)\) gives the left mode in the symmetric action bilinear, with the branch of the radial function kept fixed. [Mode implementation](checks/g22_kerr_pole_mode.py) · [Kerr continued fraction](https://arxiv.org/abs/1410.7698) · [Hertz reconstruction, Eq. 3.10a](https://arxiv.org/html/2403.20311v4) · [Parity-preserving Kerr splitting](https://arxiv.org/html/2409.04517v2)

The regularized bilinears run over a counterclockwise loop about \(r_+\) and a ray on which the outgoing mode decays. The loop is divided by \(e^{4\pi i\xi}-1\). This follows by comparing the two radial legs of the keyhole after one winding. The ray angle and loop radius keep the radial series in \(|z|<1\), and \(\sqrt{-g_0}=\Sigma\sin\theta\) is continued algebraically.

The stationary Green function is evaluated at the continued radii. Near the loop the decaying-mode integral is its value at \(r_+\) minus the integral from \(r_+\) to the current radius along the same branch. The quadratic variable \(w=y+\sqrt{y-1}\sqrt{y+1}\), where \(y=(r-1)/\sqrt{1-a^2}\), keeps the hypergeometric argument \(w^{-2}\) within the unit disk on the sampled contour. Euler's integral with \(t=1-x^2\) gives the final quadrature

\[
Q_\ell(y)=2w^{-\ell-1}\int_0^1
   \frac{(1-x^2)^\ell}{\sqrt{1-(1-x^2)/w^2}}\,dx .
\]

The weighted \(Q_\ell''\) and \(Q_\ell'''\) follow from the first-derivative recurrence and the Legendre equation. The source integrals and traceful metric transport are analytic on this continuation. Equatorial reflection supplies the functions that are conjugate on the real exterior while keeping the continued radius fixed. [Euler integral](https://dlmf.nist.gov/15.6.E1)

The metric two-jet uses four radial derivatives of the reconstruction potential, with

\[
\mathcal P_\ell'''=\frac{2\Delta'R_\ell+\Delta R_\ell'+\int_r^\infty T_\ell(t)\,dt}{k_\ell},
\qquad
\mathcal P_\ell''''=R_\ell .
\]

The first equation follows by differentiating the stationary potential identity and eliminating \(R_\ell''\) with the radial equation. It provides the derivatives near the horizon without differencing nearly cancelled Green integrals. Stationary potential identity (workspace source note omitted from public bundle) · [Contour implementation](checks/g23_j4_finite_spin_pole.py)

## The first-order pole shift

Let \(B_{\rm EH}^{(0)}\) be the Einstein action Hessian on Kerr. The solvability condition is

\[
c_{220}=-\frac{B_{\rm EH}^{(1)}(\tilde h,h)+B_{J^4}(\tilde h,h)}
{\partial_\omega B_{\rm EH}^{(0)}(\tilde h,h)}.
\]

The stationary metric varies the Einstein Hessian in \(B_{\rm EH}^{(1)}\). The frequency derivative holds the spatial mode fixed while varying the Fourier multiplier. Let \(V=\sqrt{-g}\), \(U=VJ\), and use indices \(1,2\) for the two mode variations. The pointwise curvature engine evaluates the direct bilinear using

\[
D_{12}(VJ^p)
=pJ^{p-1}D_{12}U+(1-p)J^pD_{12}V
+p(p-1)VJ^{p-2}(D_1J)(D_2J).
\]

The identity comes from differentiating \(U^pV^{1-p}\). In the mirror-even Schwarzschild mode the first variations of \(J\) vanish by parity. At finite spin their product contributes and must be retained. The same bilinear and conventions also evaluate \(p=2\). [Curvature engine](results/2026-12-01-c220/code/jet.py) · [Bilinear replay](checks/g23_j4_finite_spin_pole.py) · [Published \(J^2\) reference](https://arxiv.org/abs/2409.04517)

## Numerical result and controls

The Kerr reference is \(M\omega_{220}=0.5223126004-0.0816477170i\). The Leaver residual is below \(5\times10^{-14}\). The mirror-even and mirror-odd metric modes satisfy the linearized vacuum Ricci equations on the tested real exterior to within \(4.8\times10^{-15}\) of the local metric amplitude. The rigid rotation control gives \(\partial_{\Omega}(M\omega)=-2\), including the sign. A separate check applies the coordinate Ricci tensor to the analytically continued stationary metric and compares it with the tensor source on both sides of the horizon cut and on the ray.

| Parity | \(J^4\) coefficient at \(\chi=0.676\) | From the stationary Einstein Hessian | From the terms linear in the varied densities | From the product of first varied curvatures |
| --- | --- | --- | --- | --- |
| Mirror even | \(-2.3391-0.9395i\) | \(0.5000+0.4408i\) | \(2.4286+0.4051i\) | \(-5.2677-1.7854i\) |
| Mirror odd | \(-3.2786-6.0899i\) | \(0.0244-1.1567i\) | \(-1.6669-2.3375i\) | \(-1.6360-2.5957i\) |

The three pieces are evaluated in the chosen radiation gauges. Their total is the pole shift. The product term drives the even response in the opposite direction from the other two combined. The leading even term \(c_3\chi^3\) is \(-3.3058+1.0305i\) at this spin. The full response is \(0.728\) times its magnitude and rotates its direction by about \(39.2^\circ\). The earlier \(65.7\) km estimate assumed the magnitude of the full response was at least that of the leading term. Substitution into the archived twelve-phase map gives \(67.2\) km at the median mass and spin over the tested starts and phases. Archived conditional map (workspace result note omitted from public bundle) · Leading-spin result and assumptions (workspace source note omitted from public bundle)

The first wider contour generated a large numerical error in the complex weighted \(Q_\ell''\) at high \(\ell\), while the wave bilinear and its denominator agreed. The conformal representation agrees with a 50-digit \(Q_\ell\) derivative evaluation at the affected sample radii through \(2\times10^{-14}\) relative error. Direct Euler quadrature also resolves a separate accuracy loss found close to the left side of the cut. The largest sampled source-normalized residual of the continued \(J^4\) Ricci equation falls to \(5.8\times10^{-8}\). The final replay changes the loop radius by \(\varphi\) together with the ray angle, quadrature, angular cutoff and transport grid. The even and odd coefficients change by \(1.52\times10^{-7}\) and \(2.40\times10^{-7}\), respectively. The data retain the failed panel. [Contour checks](artifacts/j4-finite-spin-c220-2026-12-01.json)

Using the same background and dynamical solver with \(J^2\) gives \(-1.31278-0.14680i\) for the even pole at \(\chi=0.676\), within \(0.58\%\) of the published polynomial fit. The direct published tabulation, interpolated across the four enclosing spin samples, differs in complex norm by \(0.0159\) for the even branch and \(0.0164\) for the odd branch. Its estimated spin-truncation scales there are \(0.0191\) and \(0.0049\), respectively. At \(\chi=0.03\) the even \(J^2\) result agrees with the tabulation within \(2\times10^{-9}\). The Schwarzschild axial \(J^2\) response is \(-0.1990068-0.3523202i\), matching the independent static-spin calculation. For \(J^4\), a linear extrapolation of \(c_{\rm even}(\chi)/\chi^3\) from \(\chi=0.01,0.03\) gives \(-10.74095+3.33853i\), within \(0.36\%\) of the independent leading coefficient. [Published tabulation and fit](https://github.com/pacmn91/BeyondKerrQNM) · [Spin-truncation estimates, §IV](https://arxiv.org/html/2409.04517v2) · Small-spin control (workspace source note omitted from public bundle) · [Numeric panels](artifacts/j4-finite-spin-c220-2026-12-01.json)

The parity splitting also supplies a common-remnant signed read. If both poles can be resolved for the same event, the Kerr pole cancels in their difference. For \(d=c_{\rm even}-c_{\rm odd}\),

\[
\frac{\lambda}{M^{14}}=
\frac{\operatorname{Re}\!\left[\bar d\,M(\omega_{\rm even}-\omega_{\rm odd})\right]}{|d|^2}
+O((\lambda/M^{14})^2).
\]

At the event spin \(d\simeq 0.9395+5.1504i\). A covariance-weighted version of this read can use both measured quadratures. The present strain fit uses the mirror-even fundamental. [Parity of the finite-spin correction](https://arxiv.org/html/2409.04517v2#S3.SS2)

## Signed fit to GW250114

The overtone follow-up computes the \(221\) response and replays the early fit with one coupling shared by both poles. It also profiles remnant mass and spin directly on the ringdown. [Two-mode follow-up](finite-spin-221.md)

The later \(440\) calculation gives another independent linear response and tests it against a coherent quadratic waveform on the same public event. [Finite-spin \(440\) and conditional strain](finite-spin-440.md)

The direct fit uses the archived H1 and L1 strain, the same 216 samples at 2048 Hz per start, and the released NRSur7dq4 remnant posterior. The five spin anchors \((0.638,0.665,0.676,0.686,0.716)\) give a complex spline for \(c_{220}\). Each draw uses its own spin, detector-frame mass to convert the frequency, and source-frame mass to compute \(\lambda/M_{\rm src}^{14}\). All 64 main draws lie inside the spin anchors. The uniform prior is on \(x=\lambda/M_{\rm src,med}^{14}\). Its edges give an absolute dimensionless shift of \(0.06\) for the median remnant. The \(6M\) window includes a Kerr \(221\) overtone to match the earlier analysis. [Likelihood code](checks/g24_j4_gw250114_likelihood.py) · [Public strain](https://gwosc.org/eventapi/html/O4_Discovery_Papers/GW250114_082203/v1/) · [Released remnant draws](https://zenodo.org/records/16877102) · Archived window and noise model (workspace result note omitted from public bundle)

| Start | Central 90% interval for \(x\) | \(P(\lambda>0)\) | 90% upper limit on \(\lvert\lambda\rvert^{1/14}\) |
| --- | --- | --- | --- |
| \(6M\) plus Kerr \(221\) | \([-0.01274,\ 0.00328]\) | \(0.151\) | \(67.11\) km |
| \(12M\) | \([-0.00643,\ 0.00788]\) | \(0.545\) | \(65.09\) km |
| \(17M\) | \([-0.01124,\ 0.00532]\) | \(0.241\) | \(66.54\) km |

The prior upper limit is \(70.34\) km. A 24-draw replay with a different amplitude-grid size changes the reported limits by at most \(0.20\) km. The fixed-remnant injection check uses 36 off-source windows with the same fitted \(220\) amplitude. The central 90% interval covers zero in 32 windows, the positive injected shift in 32, and the negative injected shift in 31. The signs preferred by the on-source windows differ, and every signed interval includes zero. The three log evidence ratios for the signed model against the fixed GR pole are \(-0.77,-1.50,-1.04\) in the listed order. Posterior, injection rows, and input hashes (workspace artifact omitted from public bundle)

The magnitude limit uses the isolated operator, the mirror-even \(220\) and the released GR full-signal remnant posterior. The fit holds the overtone at Kerr at \(6M\). The \(O(\lambda^2)\) waveform, corrections to the remnant inference and a joint fit to other curvature operators remain open. The signed physical coupling remains undetermined. [LVK spectroscopy and remnant comparisons](https://arxiv.org/abs/2509.08099) · Hard-problem status (workspace index note omitted from public bundle)

## Replay

Run the metric-mode bilinear from the workspace root.

~~~sh
uv run --with qnm==0.4.4 --with sympy --with mpmath python -B \
  research/papers/extra-term-audit/checks/g23_j4_finite_spin_pole.py \
  --spin .676 --order 11 --angular 32 --ell 32 --radial 84 --transport 64 \
  --end 43 --parity 1 -1 --out /tmp/j4-c220.json
~~~

The strain replay uses the archived rd250114 environment and file paths. The numerical bundle’s native_fit_panels field locates the five raw panel objects used by the fit. Save them as individual JSON files for the likelihood script’s panels argument. The median fit anchor and final Euler replay differ in complex norm by \(6.3\times10^{-6}\) at \(\chi=0.676\). [Likelihood code](checks/g24_j4_gw250114_likelihood.py) · [Panel settings and job receipt](artifacts/j4-finite-spin-c220-2026-12-01.json) · Original data acquisition instructions (workspace result note omitted from public bundle)
