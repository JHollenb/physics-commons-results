# Sharp stability of erasure capacity from noisy permutation moments

**Jacob Hollenbeck | Independent researcher**

For flagged qubit erasure channels with two branch states of rank at most $D$,
the worst-case trace error scales as $\varepsilon^{1/D}$ under coordinatewise
moment noise. The largest noise radius below which a one-sided capacity promise
can always be decided scales as $\gamma^D$. We determine the leading constants
in both laws. For $D\ge2$ the constant is specified by a unique ordered solution
of $D-2$ polynomial equations. The extremal spectra approach a single nonzero
eigenvalue in each branch. At any one fixed specimen, even on the rank boundary,
the trace error relative to that specimen has a local linear upper bound.

## 1. Measurement and decision

Write the nonnegative eigenvalues of the two branch states as $D$-tuples
$a,b$, padding with zeros. Put $p_r(x)=\sum_i x_i^r$,
$q=p_1(a)$, and $p_1(b)=1-q$. For the channel
$\rho\mapsto(\rho\otimes A)\oplus(\operatorname{Tr}\rho)B$, the success
flag implements a qubit erasure channel with capacity $\max(0,2q-1)$.
An $r$-cycle on product inputs gives
$p_r(a)\operatorname{Tr}(\rho_1\cdots\rho_r)+p_r(b)$.
Choosing cyclic input traces zero and one separates the two branch moments.
The error bound below applies to the resulting branch moments. [Erasure-channel capacity](https://arxiv.org/abs/quant-ph/9701015) · [Pinned exact construction and experimental model](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/quantum/replica-capacity/proof.md)

Let $M(x)=(p_2(x),\ldots,p_{D+1}(x))$, $P(a,b)=(M(a),M(b))$.
An observation $z$ satisfies $\|z-P(a,b)\|_\infty\le\varepsilon$.
Let $\omega_D(\varepsilon)$ be the infimum, over all functions of $z$,
of the worst absolute error in $q$. For $0<\gamma\le1/2$, let
$\varepsilon_D^*(\gamma)$ be the **first noise level permitting ambiguity**
between $q\le1/2$ and $q\ge1/2+\gamma$. This convention specifies what
happens at equality under closed noise balls. [Problem and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/724#issuecomment-7677014383)

**Theorem.** Fix $D\ge2$, set $n=D-1$, and use the positive constant
$K_n$ from Section 3. With $C_D=(D+1)K_{D-1}/(3D+1)$,

$$
\omega_D(\varepsilon)\sim \frac12\left(\frac{2\varepsilon}{C_D}\right)^{1/D},
\qquad
\varepsilon_D^*(\gamma)\sim\frac{C_D}{2}\gamma^D
$$

as $\varepsilon\downarrow0$ and $\gamma\downarrow0$, respectively.
For $D=1$ the two answers at every noise or gap are
$\omega_1(\varepsilon)=\min(\varepsilon,1/2)$ and
$\varepsilon_1^*(\gamma)=\gamma(1+\gamma)/2$. For every rank the promise
admits an error-free decision exactly when $\varepsilon<\varepsilon_D^*(\gamma)$.

### Exact characterization at finite noise

Let $G_D(h)$ be the minimum of $\|P-P'\|_\infty$ over specimen pairs with
$q'-q=h$, $0\le h\le1$. Let $H_D(\gamma)$ be the minimum over pairs
with $q\le1/2$ and $q'\ge1/2+\gamma$. Both minima are attained on compact
simplices. Then

$$
\omega_D(\varepsilon)=\tfrac12\max\{h:G_D(h)\le2\varepsilon\},
\qquad
\varepsilon_D^*(\gamma)=\tfrac12 H_D(\gamma).
\tag{1}
$$

At each attainable observation $z$, take the midpoint of the smallest and
largest consistent traces. Its worst error is half their difference. Every
competing estimate has at least that error on one endpoint. Two specimens share
an observation precisely when their moment vectors are at distance at most
$2\varepsilon$, as witnessed by their coordinatewise midpoint. This proves
both formulas, including failure of decision at equality. The estimator may
take any value at an unattainable observation.

The largest possible estimation error is first attained at
$\varepsilon=1/(2D)$. Indeed a trace gap of one compares a trace-one
branch with a zero branch on each side. Its second moment is at least
$1/D$ by Cauchy–Schwarz. The uniform trace-one spectrum has moments
$D^{1-r}$, so its distance from zero is precisely $1/D$.

For computations define $d_D(s,t)=\min\|M(x)-M(y)\|_\infty$ at traces
$p_1(x)=s,\ p_1(y)=t$, where $0\le s\le t\le1$. At fixed $q=s,q'=t$
the two branches can be chosen independently, giving the exact distance

$$
L_D(s,t)=\max\{d_D(s,t),d_D(1-t,1-s)\}.
\tag{2}
$$

Thus $G_D(h)=\min_{0\le s\le1-h}L_D(s,s+h)$, and $H_D(\gamma)$ minimizes
$L_D$ over the promised rectangle. These expressions also give finite
polynomial certificates. To test whether $2\omega_D(\varepsilon)\ge h$,
use four nonnegative $D$-tuples, impose the two trace normalizations,
the inequality $q'-q\ge h$, and the $4D$ signed inequalities
$-2\varepsilon\le P'_j-P_j\le2\varepsilon$. For decision failure replace
the trace-gap inequality by the two promise inequalities. Real quantifier
elimination decides these predicates at algebraic inputs and isolates their
optimal algebraic endpoints. This gives an exact fixed-rank algorithm. The
asymptotic theorem evaluates those endpoints to leading order in every rank. [Real quantifier elimination and root isolation](https://link.springer.com/book/10.1007/3-540-33099-2)

## 2. A Newton identity at the rank boundary

Let $e_j(x)$ denote the elementary symmetric functions, with $e_0=1$.
Use the polynomial in a putative trace $s$ and higher moments $p$

$$
E_k(s,p)=[z^k]\exp\left(sz+\sum_{r=2}^k(-1)^{r-1}p_r z^r/r\right).
$$

At a true spectrum this is $e_k(x)$, since the generating series agrees
through order $k$ with $\prod_i(1+x_i z)$. Consequently

$$
E_{D+1}(p_1(x)+h,M(x))
=\sum_{j=1}^{D+1}e_{D+1-j}(x)\frac{h^j}{j!}.
\tag{3}
$$

For $h\ge0$ every term is nonnegative. On $0\le s,p_r\le1$,
$|E_j|\le1$ by coefficientwise domination by
$\exp(\sum_{r\ge1}z^r/r)=(1-z)^{-1}$. The partial derivative in $p_r$
has absolute value at most $1/r$. If $y$ has trace $p_1(x)+h$, then
$E_{D+1}(p_1(y),M(y))=0$. Hence the right hand side of (3) is at most
$B_D\|M(x)-M(y)\|_\infty$, where $B_D=\sum_{r=2}^{D+1}1/r$.

For two normalized specimens of trace gap $h$, the smaller trace in branch
A and the smaller trace in branch B add to $1-h$. One is at least
$(1-h)/2$. Keeping the $e_1$ and $e_0$ terms for that branch gives

$$
G_D(h)\ \ge\ \frac{h^D}{(D+1)!\,B_D}.
\tag{4}
$$

In particular any pair with vanishing moment distance has vanishing trace gap.
Full spectral uniqueness also follows from the nonnegative power-sum theorem
of Melánová, Sturmfels and Winter. [Proposition 24, *Recovery from Power Sums*](https://arxiv.org/abs/2106.13981)

There is a stronger bound when one specimen is fixed. On the branch whose
trace decreases from its reference value $s$ to $s-h$, let $r\ge1$ be
the reference rank. Write $x$ for that branch. Then $e_{r+1}(x)=0$ and
$e_r(x)>0$, so
$E_{r+1}(s-h,p(x))=-h e_r(x)+O_x(h^2)$.
The perturbed nonnegative branch has $e_{r+1}\ge0$. The same derivative
bound in the known moments, together with (4), gives
$h=O_x(\|P-P'\|_\infty)$ near the fixed specimen. Either branch can supply
this bound according to the sign of $q'-q$. The constant depends on the
positive eigenvalues of the reference branch.

## 3. The dimension-dependent constant

For $n\ge1$, consider nonnegative $n$-tuples $u,v$ subject to

$$
p_1(v)-p_1(u)=1,\qquad p_j(v)=p_j(u)\quad (2\le j\le n).
\tag{5}
$$

Let $K_n$ be the minimum of $|p_{n+1}(v)-p_{n+1}(u)|$. It can be computed
directly. Set $z_0=0,\ z_n=1$ and solve, in $0<z_1<\cdots<z_{n-1}<1$,

$$
\sum_{i=0}^{n-1}(-1)^i
       (z_{i+1}^{\,k}-z_i^{\,k})=0,\qquad k=2,\ldots,n.
\tag{6}
$$

There is precisely one ordered solution. With
$J=\left|\sum_{i=0}^{n-1}(-1)^i(z_{i+1}-z_i)\right|>0$, it gives

$$
K_n=\frac{\prod_{i=1}^{n-1}z_i}{J^n}.
\tag{7}
$$

The empty system gives $K_1=1$. For $n=2$, $z_1=1/\sqrt2$, and
$K_2=2+3\sqrt2/2$.

**Existence of an extremum.** The map to $p_1,\ldots,p_n$ has an invertible
Vandermonde Jacobian at strictly positive distinct coordinates. Nearby
tuples can therefore agree on $p_2,\ldots,p_n$ with a nonzero trace gap.
A common dilation gives (5). At (5), the degree-$(n+1)$ Newton identity
and linear dependence on $p_{n+1}$ give

$$
(-1)^{n+1}\bigl(p_{n+1}(v)-p_{n+1}(u)\bigr)
=(n+1)\sum_{j=1}^{n+1}\frac{e_{n+1-j}(u)}{j!}.
\tag{8}
$$

The $e_0$ term is strictly positive. The $e_1$ term controls $p_1(u)$
on each objective sublevel, and (5) bounds $p_1(v)$ there as well. Closed
bounded sublevels give an attained positive minimum.

**The extremal multiplicities.** At a minimizing pair there are at least
$n$ distinct positive nodes with nonzero signed multiplicity. Otherwise,
if there were $1\le m\le n-1$, the $m$ equations at powers
$2,\ldots,m+1$ would annihilate a nonzero vector under an invertible
Vandermonde matrix times a positive diagonal. With zero such nodes the
trace gap vanishes. The Jacobian of the $n$ constraints (5) with respect
to positive coordinates has rank $n$, by using one column at each of $n$
distinct positive nodes. Work on the face with the zero coordinates fixed
and the positive coordinates free. By (8), minimizing the absolute objective
also gives a stationary point of the signed difference. In the Lagrange
multiplier equations, division by each coordinate's sign gives the same
polynomial of degree $n$ with leading coefficient $n+1$ at every positive
node. Thus there are exactly $n$ distinct positive nodes $x_1<\cdots<x_n$.

Define $F(t)=\#\{v_i>t\}-\#\{u_i>t\}$. For $k\ge1$,
$p_k(v)-p_k(u)=k\int_0^{x_n} t^{k-1}F(t)\,dt$. On this interval $F$
is constant on $n$ successive intervals. Orthogonality to $t,\ldots,t^{n-1}$
forces $n-1$ changes of sign. Indeed, with fewer changes, a polynomial
formed from $t$ and one linear factor at each change makes its product
with $F$ have one sign and nonzero integral. The polynomial lies in the
stated span. For $n=1$ the nonzero trace already gives the sole nonzero
interval. The interval values therefore alternate and are nonzero integers.
Extending $F$ by zero outside $[0,x_n]$, its total variation is at least
$1+2(n-1)+1=2n$. Each of the $2n$ eigenvalues contributes at most one
unit to that variation. Equality forces alternating interval values of
magnitude one, with one atom at each endpoint and two at each interior node.

Normalize $x_n$ to one. Integrating the alternating signs gives (6).
Conversely any ordered solution determines the monic polynomial
$Q(t)=\prod_{i=1}^{n-1}(t-z_i)$, whose sign is orthogonal to
$t,\ldots,t^{n-1}$. For any monic polynomial $R$ of the same degree,
integration of $|R|\ge\operatorname{sign}(Q)R$ against $t\,dt$
shows that $Q$ minimizes $\int_0^1 t|R(t)|\,dt$. If two ordered
solutions existed, this inequality would be equality between their two
polynomials, forcing the same sign almost everywhere and the same simple
zeros. Existence has already followed from the minimizing pair. Moreover
$Q(0)\int_0^1\operatorname{sign}(Q)=\int_0^1|Q|>0$, by the same
orthogonality with $Q-Q(0)$. This proves $J>0$. This sign construction
is an instance of the classical Hobby–Rice moment problem. [Pinkus, *A Simple Proof of the Hobby–Rice Theorem*](https://doi.org/10.1090/S0002-9939-1976-0425470-0)

Restoring the unit trace gap gives positive nodes $x_i=z_i/J$. Let
$w_i$ be their signed multiplicities and $T(t)=\prod_{i=1}^n(t-x_i)$.
The nullspace for (5) at powers $2,\ldots,n$ gives
$w_i x_i^2=c/T'(x_i)$. Lagrange interpolation of $t^{n-1}$ gives
$\sum_i w_i x_i^{n+1}=c$, while partial fractions of $1/T$ evaluated
at zero give $\sum_i w_i x_i=-c/T(0)=1$. Thus $K_n=|T(0)|$, proving
(7). The jumps of $F$ recover the two extremizing multisets, oriented
so that $p_1(v)>p_1(u)$.

## 4. Small-noise distance for one branch

Write $n=D-1$ and $g_D(s)=(D+1)s/(D+(D+1)s)$. For every sequence
$s_h\to s>0$ with $0\le s_h<s_h+h\le1$,

$$
\frac{d_D(s_h,s_h+h)}{h^D}\longrightarrow K_n g_D(s)
\qquad(h\downarrow0).
\tag{9}
$$

**Lower bound.** If the limit inferior in (9) is finite, take a sequence
realizing it and minimizing pairs $x,y$ with moment distance $O(h^D)$.
From the term $e_2(x)h^{D-1}/(D-1)!$
in (3), $e_2(x)=O(h)$. Also
$2e_2(y)=(s_h+h)^2-p_2(y)=2e_2(x)+O(h)$.
The largest coordinate of each tuple is bounded below by its trace divided
by $D$. Its product with the sum of the other coordinates is at most $e_2$.
Consequently we can write $x=(m,h u_h)$, $y=(m',h v_h)$ with bounded
nonnegative $n$-tuples and $m,m'\to s$. The difference at order $D$
gives $m'-m=O(h^D)$, by the mean value theorem and the bounded tails.

Pass to a further subsequence with $u_h\to u,\ v_h\to v$ and
$(m'-m)/h^D\to b$. Trace difference gives (5) at order one. For
$2\le k\le n$, the order-$k$ discrepancy divided by $h^k$ tends to
zero and the two macroscopic terms contribute $O(h^{D-k})$, giving the
remaining equalities in (5). Set $c=p_D(v)-p_D(u)$. At orders $D,D+1$
the discrepancies divided by $h^D$ tend respectively to

$$
c+D s^{D-1}b,\qquad (D+1)s^D b.
\tag{10}
$$

For positive $\alpha,\beta$, $\min_b\max(|c+\alpha b|,|\beta b|) =|c|\beta/(\alpha+\beta)$, attained at $b=-c/(\alpha+\beta)$.
Since $|c|\ge K_n$, (10) gives the desired lower bound.

**Attainment.** Start with the boundary pair from Section 3 and allow its
$n$ distinct positive nodes to move, preserving their signed multiplicities
and the zero atom. Write $u_h,v_h$ for the resulting tuples. Fix $b$ at
the minimizer for (10) with this pair. Choose
$m=s_h-hp_1(u_h)$, $m'=m+b h^D$. Require

$$
p_1(v_h)-p_1(u_h)=1-bh^{D-1},\qquad
p_k(v_h)-p_k(u_h)=-\frac{(m+b h^D)^k-m^k}{h^k}
\quad(2\le k\le n).
\tag{11}
$$

The quotients on the right extend polynomially to $h=0$ with value zero.
At $h=0$ the equations reduce to (5). Their Jacobian with respect to
the nodes is $(k w_i x_i^{k-1})_{1\le k,i\le n}$, an invertible weighted
Vandermonde matrix. The implicit function theorem with parameters $h,s_h$
provides solutions converging to the original strictly ordered positive nodes.
Both macroscopic coordinates remain positive. The constructed spectra have the
required traces and equal moments at orders $2,\ldots,n$. Their remaining
coordinates in moment space have the limits (10), attaining (9).

## 5. Normalization and the two constants

For a fixed trace gap $h$, one of the two smaller branch traces is at least
$(1-h)/2$. Along any sequence of minimizing pairs, take a subsequence where
that larger base tends to $s\ge1/2$. Equation (9) and the monotonicity
of $g_D$ give $\liminf G_D(h)/h^D\ge K_n g_D(1/2)$. Taking both
smaller branch traces equal to $(1-h)/2$ makes the two branch distances
equal and attains the upper bound in (2). Thus

$$
G_D(h)\sim C_D h^D,\qquad C_D=K_n g_D(1/2)=K_n\frac{D+1}{3D+1}.
$$

Inverting this asymptotic in (1) is valid since (4) excludes any trace gap
bounded away from zero. More explicitly, bounding $G_D(h)/h^D$ between
$C_D-\eta$ and $C_D+\eta$ gives matching upper and lower bounds on the
largest feasible $h$ as $\eta\downarrow0$.

For the promise, take $q=1/2,\ q'=1/2+\gamma$. The two branches in (2)
have smaller traces $1/2$ and $1/2-\gamma$, so (9) gives
$\limsup H_D(\gamma)/\gamma^D\le C_D$.
For a minimizing promised pair its gap $h\ge\gamma$ satisfies
$G_D(h)\le H_D(\gamma)=O(\gamma^D)$. By (4), $h=O(\gamma)$.
The asymptotic for $G_D$ thus gives the matching lower bound.
This proves the theorem.

## 6. Exact low-rank evaluations

At rank one $P(q)=(q^2,(1-q)^2)$. For $q'=q+h$ the moment distance is
$h\max(2q+h,2-2q-h)$, minimized at $q=(1-h)/2$, giving $G_1(h)=h$.
For the promise, the first coordinate alone differs by at least
$(1/2+\gamma)^2-(1/2)^2=\gamma(1+\gamma)$, and the two promise endpoints
attain this bound. For example, at $\gamma=1/4$ the estimation criterion
$\omega_1<\gamma/2$ requires $\varepsilon<1/8$, while exact decision
is possible for every $\varepsilon<5/32$.

At rank two, write $t=s+h$. The full single-branch distance is

$$
d_2(s,t)=
\max\left\{\frac{h^2(3s+h)}{2+3t},\,\frac{t^2}{2}-s^2\right\}.
\tag{12}
$$

Indeed, if $U=p_2(x)$ at trace $s$, then
$s^2/2\le U\le s^2$ and $p_3(x)=(3sU-s^3)/2$. Write
$\Delta_j=p_j(y)-p_j(x)$. Then
$3t\Delta_2-2\Delta_3=h(t^2+ts+s^2-3U)\ge h^2(3s+h)$.
The ranges of the second moments supply the other lower bound in (12).
Choose $U=s^2$, and let the upper branch have second moment
$s^2+d$, where $d$ is the right hand side of (12). This lies in
$[t^2/2,t^2]$, since $h^2(3s+h)\le(2+3t)(t^2-s^2)$.
If the first term wins, then $\Delta_3=-d$. Otherwise the upper pair is
$(t/2,t/2)$. In this case $\Delta_3\ge-d$ by the displayed identity.
For $\Delta_3\le d$ write $k=s/t\le1/\sqrt2$, for $t>0$.
The required inequality is $t(1/4-k^3)\le1/2-k^2$.
If its left side is positive, it follows from
$1/4-k^2+k^3\ge1/4-4/27>0$ and $t\le1$. Otherwise it follows from
the nonnegative right side.

Both terms of (12) increase under enlarging the trace interval. For the
first term, at fixed upper trace its numerator is $h^2(3t-2h)$ with
derivative $6h(t-h)\ge0$. At fixed lower trace the first term increases
with $h$ by direct differentiation. Thus the promised endpoints minimize
both distances in (2), and for all $0<\gamma\le1/2$,

$$
2\varepsilon_2^*(\gamma)=\max\left\{
 \frac{\gamma^2(3+2\gamma)}{7+6\gamma},\quad
 -\frac18+\frac{\gamma}{2}+\frac{\gamma^2}{2},\quad
 -\frac18+\gamma-\gamma^2\right\}.
$$

For small $h$, the first term of (12) increases in $s$ at fixed $h$
and attains (2) at the centered pair. This gives
$G_2(h)=h^2(3-h)/(7+3h)$ whenever the second term is inactive there,
in particular for $0\le h\le3-2\sqrt2$.
Consequently $\omega_2(\varepsilon)\sim\sqrt{7/6}\,\sqrt{\varepsilon}$
and $\varepsilon_2^*(\gamma)\sim3\gamma^2/14$.
At the finite gap $h=1/3$, centering forces a second-moment difference
of at least $1/9$. The channel pair with $a=(0,0), b=(1/2,1/2)$ and
$a'=(1/6,1/6), b'=(2/3,0)$ has the same trace gap and moment distance
$1/18$. This exhibits the effect of optimizing the trace location at
finite noise.

## Reproduction

The standard-library checker compares (12) against an independent exact
segment-distance computation and evaluates explicit rank-three witnesses
approaching the coefficient $C_3=(2/5)(2+3\sqrt2/2)$.
Run the following from this directory. [Checker](check_moments.py) · [Recorded output](output.txt)

~~~sh
python3 -B check_moments.py
~~~

The pinned baseline checker constructs rational indistinguishable-channel
fixtures for copy orders two through ten. Its first spectra are
$(1/96)^{\times64},1/12$ and $(1/24)^{\times4},1/12$. Their traces are
$3/4,1/4$, their common second moment is $1/72$, and their third moments are
$1/1536,1/1152$. The baseline proof preserves $p_2,\ldots,p_D$ at a positive
simple $D$-tuple while varying $p_1$ along the Vandermonde fiber. Swapping
the two spectra between the normalized branches gives a positive-capacity
channel and a zero-capacity channel with matching data through copy order
$D$. [Pinned baseline checker and proof](https://github.com/JHollenb/physics-commons-results/tree/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/quantum/replica-capacity)
