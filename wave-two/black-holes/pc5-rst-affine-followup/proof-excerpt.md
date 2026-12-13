# Proof excerpt: sharp RST affine obstruction

## Sharp branch data

On the two ordinary branches of the sharp RST ray, with $u=u_E$,

$$
p_-(u)=-\ln[4(P+e^{-u})],\qquad p_+(u)=u-\ln 4.
$$

For $M=P=8$, the source gives

$$
u_E=29.92055845832015,
\quad p_-(u_E^-)=-3.4657359027997394,
\quad p_+(u_E^+)=28.53426409720026.
$$

Let $\omega_\sharp$ be the sharp stitched spectator-current state. It is locally normal on each open branch. For opposite-side smooth profiles rescaled to collar width $\ell$, the branch variances have their vacuum limits, while the cross covariance is

$$
C_\sharp(\ell)=O\!\left(\frac{\ell^2e^{-4M}}{(4M)^2}\right)\to0.
$$

The affine-vacuum pairing of the same profiles is dilation invariant and nonzero:

$$
C_0=-\int\frac{f_-(x)f_+(y)}{4\pi(y-x)^2}\,dx\,dy\ne0.
$$

For the benchmark polynomial profile $16z^2(1-z)^2$, the source records $C_0=-0.00257713$, while the checked sharp leading coefficient is $-2.79940\times10^{-19}$ multiplying $\ell^2$.

## Discontinuous translation orbit

Let $\omega_s$ be any full Weyl-state completion of the punctured sharp state with seam at $s$, and let $\alpha_t$ be the ordinary outgoing affine shift of Weyl tests. For $t\ne0$, choose an arbitrarily small interval $I$ around $s$ for which $I+t$ lies strictly on one side of the original seam. On $I$, the translated state is locally normal in the ordinary current representation. The following bounded construction makes the separation explicit.

Choose real smooth opposite-side profiles $f_-,f_+$ with supports in $[-2,-1]$ and $[1,2]$, and set $h_j(u)=(f_-+f_+)((u-s)/\ell_j)$ with $\ell_j=\ell_0q^j$ and $0<q<1/4$. For small $\ell_0$, every support lies in $I$ and distinct supports are disjoint. Let

$$
Q_j=\frac{W(h_j)+W(h_j)^*}{2},\qquad S_N=\frac1N\sum_{j=1}^N Q_j .
$$

The cross covariance of distinct smears is bounded by $Cq^{|j-k|}$ in both the outgoing vacuum and the sharp state, because the current kernel is proportional to $(u-w)^{-2}$ and the two ray branches have bounded positive derivatives with a fixed incoming gap. For commuting Gaussian smears, $\operatorname{Cov}(Q_j,Q_k)$ is therefore $O(q^{2|j-k|})$, so $\operatorname{Var}(S_N)=O(N^{-1})$. In the ordinary outgoing vacuum, $S_N$ converges strongly to $aI$, where

$$
a=\exp[-(V_-+V_++2C_0)/2].
$$

In the sharp state its mean converges to

$$
b=\exp[-(V_-+V_+)/2]\ne a.
$$

Pick a continuous $g:[-1,1]\to[0,1]$ with $g(a)=0$ and $g(b)=1$. Local normality forces every normal state on $I$ to give $\langle g(S_N)\rangle\to0$, while the sharp state gives $\langle g(S_N)\rangle\to1$. Testing with $2g(S_N)-I$ yields norm distance two. Thus the separation uses bounded current observables supported in $I\setminus\{s\}$ and no unbounded stress measurement. Hence

$$
\|\omega_s\circ\alpha_t-\omega_s\|=2\qquad(t\ne0).
$$

If a state is normal in a representation where $\alpha_t$ is implemented by a strongly continuous unitary group, its orbit is norm-continuous. The equality above therefore rules out such a normal implementation for the sharp state. More generally, if $\rho$ has a norm-continuous outgoing affine orbit, norm invariance and the triangle inequality give

$$
2\le 2\|\omega_s-\rho\|+\|\rho\circ\alpha_t-\rho\|,
$$

so $\|\omega_s-\rho\|\ge1$ after $t\to0$. This is a representation obstruction, not a stationarity assumption.

## Central seam labels cannot restore positive energy

Suppose a direct integral of sharp seam representations carries a central self-adjoint seam label $Q$, and a putative outgoing affine evolution satisfies

$$
U(t)=e^{-itH_u},\qquad U(t)QU(t)^*=Q+tI.
$$

With $V(k)=e^{ikQ}$, the Weyl relation is

$$
V(k)U(t)V(k)^*=e^{-ikt}U(t).
$$

Stone uniqueness gives

$$
V(k)H_uV(k)^*=H_u+kI.
$$

Unitary equivalence then forces $\sigma(H_u)=\sigma(H_u)+k$ for every real $k$. A nonempty spectrum with this property is all of $\mathbb R$, so $H_u$ has no lower bound. The remaining escape routes are a fixed seam (with a changed global affine action), a noncentral/dynamical endpoint degree of freedom, or the positive incoming generator $H_v$, whose action is not one global outgoing affine shift.

## Scope

The result excludes a normal, globally outgoing, strongly continuous affine implementation of the exact sharp state and the literal central-label repair. It does not exclude an interacting edge extension with a different observable action, nor does it decide whether the physical evaporation process supplies the joint access assumed by issue #692.
