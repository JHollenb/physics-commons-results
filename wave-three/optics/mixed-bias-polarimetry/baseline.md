# What calibrated bias measurements recover

## Constitutive inversion

Use natural units, $S=(E^2-B^2)/2$ and $P=E\cdot B$, with a local parity-even action. On a pure magnetic background and for a transverse ray the two phase indices satisfy

$$n_\parallel^2=1+B^2\mathcal L_{PP}/\mathcal L_S,\qquad n_\perp^{-2}=1-B^2\mathcal L_{SS}/\mathcal L_S.$$

The second ratio gives $\partial_S\log\mathcal L_S(S,0)$ with the Maxwell normalization $\mathcal L_S(0,0)=1$. The first then determines $\mathcal L_{PP}(S,0)$. Adding $P^4h(S,P^2)$ changes none of these derivatives on $P=0$. For finitely many off-axis values $u_j=P_j^2>0$, even all first and second invariant derivatives remain unchanged at the tested biases if the added term is $\eta P^4\prod_j(P^2-u_j)^3$. Its $P^4$ coefficient is $\eta\prod_j(-u_j)^3$, which can be nonzero.

For fields $E_0,B_0$ along $z$, a ray along $x$, and transverse electric-polarization direction $e=(e_y,e_z)$, put $w=(ne_y,e_z)$ for each mode. If $H$ is the invariant Hessian, the constitutive linearization reads

$$K w=(n^2-1)\operatorname{diag}(n^{-2},1)w,\qquad K=T^{\mathsf T}HT/\mathcal L_S,\qquad T=\begin{pmatrix}-B_0&E_0\\E_0&B_0\end{pmatrix}.$$

Writing $W$ for the matrix of the two $w$ vectors and $Y$ for their corresponding right-hand sides, $K=YW^{-1}$ on a regular branch with $W$ invertible. Multiplying either column by a real nonzero factor leaves the answer unchanged. The calibrated $\mathcal L_S$ converts $H/\mathcal L_S$ to $H$. With a continuously known mixed-bias path at $S=0$, the mixed entry also gives $\partial_P\log\mathcal L_S$ and can be integrated from zero.

For the finite noisy problem, take $\mathcal L_S$ as independently calibrated. On an index range bounded away from zero and with a uniform lower bound on $\sigma_{\min}(W)$, the identity

$$\widehat K-K=(\delta Y-K\delta W)(W+\delta W)^{-1}$$

gives a norm bound proportional to the index and axis errors, provided the perturbation is small relative to the lower bound. When $E_0=B_0$, $T^{\mathsf T}T=2|P|I$. Converting $K$ to the Hessian therefore costs a factor $1/(2|P|)$, up to the calibrated $\mathcal L_S$ factor. Dividing the change in $\mathcal L_{PP}$ by $u=P^2$ costs another $1/u$. The model uses an outward error envelope $\epsilon u^{-3/2}$ with constants absorbed into $\epsilon$. It treats the baseline and calibration as supplied and does not infer an analytic bound for a physical vacuum from these sparse reads. [Fresnel theory](https://arxiv.org/abs/gr-qc/0204028) · [Parallel-field forward model](https://arxiv.org/abs/2202.05477)

## Exact error at fixed nodes

Normalize $x=u/R$ and $g(x)=f(Rx)/M$ with $f(u)=[\mathcal L_{PP}(0,\sqrt u)-\mathcal L_{PP}(0,0)]/u$. The coefficient of interest is $f(0)/12$. Let $\delta_j=\min(1,\epsilon/(M u_j^{3/2}))$ for the purpose of evaluating the zero-data radius. Among real-symmetric Schur functions, put

$$r(x_1,\ldots,x_m)=\sup\{g(0): |g(x_j)|\le\delta_j\}.$$

The minimax absolute error at these nodes is exactly $Mr/12$. At zero observed data the pair $g,-g$ supplies the lower bound. For any feasible observations, the half-difference of two consistent Schur functions is a Schur function and obeys the zero-data interval bounds. Thus the feasible interval for the target has diameter at most $2Mr/12$. Its midpoint attains this bound in the worst case. This argument uses the original, possibly unclipped observational errors, since every Schur function already has modulus at most one.

Set $x_0=0$, $G_{ij}=(1-x_ix_j)^{-1}$ and $W=\operatorname{diag}(w_0,\ldots,w_m)$ with $w_j=g(x_j)$ real. Distinct nodes make $G$ positive definite. By scalar Pick interpolation, $w$ is feasible exactly when $G-WGW\succeq0$. Conjugating a complex interpolant and taking their average produces a real-symmetric interpolant for real data. The Schur complement gives the affine constraint

$$\begin{pmatrix}G& WG\\GW&G\end{pmatrix}\succeq0.$$

Maximize $w_0$ with these constraints and $|w_j|\le\delta_j$ for $j\ge1$. This is an exact finite optimization at fixed nodes. Merge duplicates before building $G$. If all observations are exact, the Blaschke product gives $r=\prod_j x_j$ by attaining the usual zero-factor bound. [Pick interpolation background](https://arxiv.org/abs/0711.2032)

## One bias

For a single node $x=u/R$ and $\delta=\min(1,\epsilon/(Mu^{3/2}))$, Schwarz–Pick gives $r=(x+\delta)/(1+x\delta)$, attained by a disk automorphism when $\delta<1$ and by the constant function at $\delta=1$. In the nonsaturated region the derivative of $\operatorname{atanh}r=\operatorname{atanh}x+\operatorname{atanh}\delta$ changes sign at

$$\frac{x(1-\delta^2)}{1-x^2}=\frac32\delta.$$

The left side strictly increases and the right side decreases with $u$. Take the critical point if it is in the allowed interval and otherwise minimize at its adjacent endpoint. If every point is saturated the radius is one. For several nodes the fixed-design program is exact and the global choice of biases is the requested result.
