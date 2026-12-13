# Proof and relevant excerpt

The canonical source is the file
math/maxwell-return-on-the-poincare-sphere.md in the immutable jacobs-notebook revision listed
in ../source-map.md.

## Exact return

For $g=-c^2dt^2+a(t)^2h$, with $h$ the unit round metric on
$M_\Gamma=\Gamma\backslash S^3$, and
$$
a(t)=a_0\left[1+\left(\frac{ct}{2a_0}\right)^2\right],
$$
define
$$
\sigma(t)=c\int_0^t\frac{ds}{a(s)}
=2\arctan\left(\frac{ct}{2a_0}\right).
$$
Then $\sigma$ runs from $-\pi$ to $+\pi$, so the conformal duration is $2\pi$. Maxwell's
two-form equations are conformally invariant in four dimensions. On transverse data in the static
conformal metric,
$$
\partial_\sigma(\mathbf E+i\mathbf B)=-iC(\mathbf E+i\mathbf B),\qquad C=*_{h}d.
$$
The round-cover curl eigenvalues are $\pm(k+2)/R$, and quotient invariance only removes modes, so
every surviving eigenvalue is integral in units of $1/R$. Therefore
$e^{-2\pi iRC}=I$ by spectral expansion: every finite-energy source-free Maxwell datum returns in
conformal fields.

## Signed spectrum

For $V_n=\operatorname{Sym}^n\mathbb C^2$ and coefficient representation $\rho$, let
$$
a_n^\rho=\dim(V_n\otimes W_\rho)^\Gamma.
$$
The coexact signed multiplicities are
$$
m^\rho_{-,k}=(k+3)a_k^\rho,\qquad
m^\rho_{+,k}=(k+1)a_{k+2}^\rho,\qquad
\lambda_{\pm,k}=\pm(k+2)/R.
$$
The invariant generating function is obtained by character averaging:
$$
H_\rho(z)=\frac1{|\Gamma|}\sum_{g\in\Gamma}
\frac{\chi_\rho(g)}{1-x_gz+z^2},\qquad
x_g=\operatorname{tr}_{\mathbb C^2}(g).
$$
For $\Gamma=2I$ and the trivial representation,
$$
H_{\mathbf1}(z)=\frac{1+z^{30}}{(1-z^{12})(1-z^{20})},
$$
so $a_0=1$, $a_2=\cdots=a_{11}=0$, and $a_{12}=1$. The first positive mode is therefore
$12/R$ with multiplicity 11. For $C_{120}$, $a_2=1$ from the weight-zero line of $V_2$, so the
first positive mode is $2/R$ with multiplicity one. The shared left-invariant mode is $-2/R$ with
multiplicity three in both cases.

The eta value follows from the exact character sum
$$
\eta_\rho(0)=-\frac1{|\Gamma|}\sum_{g\ne1}\chi_\rho(g)\frac{2+x_g}{2-x_g}.
$$
Evaluating the $2I$ trace classes and the $C_{120}$ cotangent sum gives
$$
\begin{array}{c|c|c}
\text{system}&\text{first signed modes }(-\text{freq},m_-;+\text{freq},m_+)&\eta_\rho(0)\\
\hline
2I,\mathbf1&(-2,3;12,11)&-361/180\\
C_{120},\mathbf1&(-2,3;2,1)&-7021/180\\
2I,\text{defining adjoint}&(-4,5;2,1)&-23/20\\
2I,\text{conjugate adjoint}&(-8,9;6,5)&9/20
\end{array}
$$

## Completed bounded-order certificate

The finite-pair idea has a general algebraic certificate in Bär's generating-function formula. For
two groups $\Gamma,\Gamma'$, set
$$
D(z)=\prod_{\gamma\in\Gamma}\det(I-z\gamma)
\prod_{\gamma'\in\Gamma'}\det(I-z\gamma').
$$
For either curl sign, multiply the difference $F_\Gamma(z)-F_{\Gamma'}(z)$ of the signed
multiplicity generating functions by $(1+z^2)D(z)$. In Bär's expression the constant term cancels,
and every remaining term is a polynomial of degree at most
$$
4\bigl(|\Gamma|+|\Gamma'|\bigr)-2.
$$
Consequently, if two quotients have matching signed multiplicities through coefficient degree
$8m-2$ and both group orders are at most $m$, then their full signed curl spectra agree. Thus the
uniform invariant in the issue obeys the completed baseline bound
$$
K(m)\le 8m-2
$$
whenever no curl-isospectral non-isometric pair occurs in the bounded-order family. If such a
pair exists, the definition sets $K(m)=\infty$; the eta invariant cannot be an independent tie
breaker because it is determined by the full signed spectrum. Sharper bounds and a classification
of any exact curl-isospectral obstruction remain open.

## Phase read

The circulating field $F_\theta$ has the same stress tensor for every duality phase $\theta$. If
$G_\beta$ is a prepared reference of amplitude $B$, the difference between the energy densities of
$G_\beta+F_\theta$ and $G_\beta-F_\theta$ is
$$
u(G_\beta+F_\theta)-u(G_\beta-F_\theta)
=4\epsilon_0AB\cos(\theta-\beta).
$$
Choosing $\beta=0$ and $\beta=\pi/2$ recovers $A\cos\theta$ and $A\sin\theta$. This is an
additional phase-sensitive observable, not an eta tie-breaker for exact signed-isospectral pairs.

## What remains open

The completed bound does not decide whether full signed curl isometry rigidity holds for all bounded
orders, whether $8m-2$ is sharp, or which two-sided free subgroups realize the worst case. It also
does not infer real cosmological topology. The new-problem draft asks for that uniform rigidity or
obstruction classification, with the idealized pair and phase read retained only as baseline
controls.
