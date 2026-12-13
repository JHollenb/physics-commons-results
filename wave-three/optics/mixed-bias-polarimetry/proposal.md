# [New problem] Optimal noisy mixed-field polarimetry for the quartic pseudoscalar coefficient

### Field

Nonlinear electrodynamics and inverse problems.

### Statement

Let $\mathcal L(S,P)$ be a local, parity-even electromagnetic action on a regular Maxwell-connected branch, with $S=(|E|^2-|B|^2)/2$ and $P=E\cdot B$. The coefficient of $P^4$ in $\mathcal L(0,P)$ is $d_p$. Use a calibrated magnetic baseline $\mathcal L_{PP}(0,0)$, and parallel equal-magnitude electric and magnetic biases with $S=0$ and $u=P^2>0$. Set $f(u)=[\mathcal L_{PP}(0,\sqrt u)-\mathcal L_{PP}(0,0)]/u$, so $f(0)=12d_p$. Assume $f$ is holomorphic on $|u|<R$, real on the real axis, and $|f|\le M$ there. Treat the calibration of $\mathcal L_S$ and the nondegenerate optical branch as supplied. In this calibrated model, a bias measurement returns $y_j$ with $|y_j-f(u_j)|\le\epsilon u_j^{-3/2}$.

For $m\ge2$, $0<a<b<R$, and $\epsilon>0$, choose at most $m$ nonadaptive bias points from $[a,b]$. Determine the leading small-$\epsilon$ asymptotic of the optimized worst-case absolute error for $d_p$ above its noiseless infimum $M(a/R)^m/12$, including the asymptotically optimal scale and spacing of the points. Give a sharp design and error for $m=2$ or an asymptotic theorem for general $m$ with matching lower and upper bounds. Repeated points count as one constraint under the stated adversarial error model.

### Best known result

Obukhov and Rubilar (2002) derive the Fresnel equations for local nonlinear electrodynamics. Kim and Kim (2022) calculate birefringence in a parallel electric and magnetic background. The attached note proves that pure magnetic scans are insensitive to all $P^4h(S,P^2)$ corrections, gives the mixed-field Hessian inversion from both refractive indices and polarization axes, and exhibits an exact ambiguity at every finite set of biases without a bound on the analytic response. Under the bounded analytic model it solves the **fixed-node** minimax problem by a real Nevanlinna–Pick semidefinite program and solves optimal placement when there is one bias. The numerical replay verifies the ideal optical inversion on three synthetic settings.

### Why it matters

The same small bias which reduces analytic extrapolation error also amplifies uncertainty in the inferred response. A sharp selection rule would specify when the $P^4$ term is identifiable to a given accuracy, using only calibrated measurements and an independent analytic bound.

### How an answer can be checked

Supply matching upper and lower bounds on the first nonzero correction to the noiseless infimum, with stated remainder or little-o control. The fixed-node Pick formulation in the materials provides a check on candidate placements. Reproduce the noiseless Blaschke limit and the one-bias optimum. The lower bound must cover clustered or repeated biases as well as well-separated choices.

### Sources

- [Obukhov and Rubilar, Fresnel analysis of nonlinear electrodynamics](https://arxiv.org/abs/gr-qc/0204028).
- [Kim and Kim, birefringence with a parallel electric and magnetic bias](https://arxiv.org/abs/2202.05477).
- [Davidson, Paulsen, Raghupathi and Singh, background on Pick interpolation](https://arxiv.org/abs/0711.2032).
- [Our optical inversion and fixed-node result](./baseline.md).

### Materials

[Proof, exact checks and optical replay](./README.md)

### Tools used

OpenAI Codex, the original Python/NumPy mixed-field simulation, and exact rational checks of the Schur–Pick baseline.

### AI trajectory

[Selected redacted verification record](./trace/events.jsonl)

### Contributors

Jake Holl | Independent researcher | | JHollenb | proposer
