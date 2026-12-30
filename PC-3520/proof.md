# An energy estimate for a weighted Fourier ball on the periodic three-torus

Jacob Hollenbeck · analytic argument for expert review · December 2026

**Claim for review.** On $(\mathbb R/2\pi\mathbb Z)^3$ take unforced incompressible Navier–Stokes at viscosity one, with real mean-zero divergence-free data. Use normalized volume and Fourier coefficients. For every member of the weighted Fourier ball

$$
K_5=\left\{u_0:\sum_{k\ne0}2^{\lfloor |k|_\infty/5\rfloor}
\sum_{j=1}^3\left(|\Re\widehat u_{0,j}(k)|+|\Im\widehat u_{0,j}(k)|\right)\le5\right\},
$$

the solution continues smoothly for all forward time and satisfies

$$
\boxed{Z(t)<4\,000\,000,\qquad |g(t)|<4\cdot10^{24}<2^{82}.}
$$

Here $Z$ is the mean squared gradient and $g$ is the production in $\tfrac12 Z'=-P+g$. The constants were chosen for a short verification. This establishes no claim about all larger balls.

The main estimates have the following roles.

1. An average over the two signs of a Fourier line gives a lower bound of $0.237$ on the first time the proposed enstrophy ceiling could be reached.
2. A determinant for the three members of a Fourier triad and a lattice sum imply that reaching the ceiling that late would require initial energy greater than $7.088$.
3. Under the fifth box constraint, that much energy forces a single conjugate pair of amplitude greater than $3.4$. Its heat flow is exact. The energy available to the remaining field is too small for it to reach the required enstrophy during the final $0.15$ time units.

All three steps allow arbitrary phases, both polarizations, infinitely many initial frequencies and unrestricted subsequent interactions. The numerical part consists of inequalities between rational numbers. There is no simulated flow in the proof.

## How early could enstrophy reach the ceiling?

Write $a_p=|\widehat u(p)|_2$, $A_j=\sum_{p\ne0}|p|^j a_p$ and

$$
E=\sum a_p^2,\qquad Z=\sum |p|^2 a_p^2,\qquad P=\sum |p|^4 a_p^2.
$$

All estimates are on compact smooth intervals before the maximal time. The input weights give smooth initial data. We have $E'=-2Z$, $A_0(0)\le5$ and $A_1(0)\le45\sqrt2/2<32$. For the last inequality use transversality to write $|p|a_p=|p\times\widehat u(p)|$ and bound the norm of each column of the cross product by $\sqrt2 |p|_\infty$. In block $j=\lfloor |p|_\infty/5\rfloor$ we have $|p|_\infty\le5j+4\le (9/2)2^j$.

We need a sharper time bound than the one obtained by replacing each projected interaction by the output length. For unit transverse polarizations $U,V$ at $p,q$, define

$$
S_+=|\mathbb P_{p+q}((q\cdot U)V+(p\cdot V)U)|,
$$

where $\mathbb P_k$ projects orthogonally off $k$, with zero output at $k=0$. Use $-q,\overline V$ for $S_-$. For $a=|p|\le b=|q|$ we claim

$$
\tfrac12(S_++S_-)\le b. \tag{1}
$$

Here is the calculation, including the polarization dependence. Set $c=|p\cdot q|/(ab)$, $d^2=1-c^2$, and label the two squared output lengths $\kappa_\pm^2=a^2+b^2\pm2abc$. Parallel inputs give zero. For the others let $x,y$ be the absolute lengths of the in-plane components of $U,V$. For either sign the in-plane part of the output after projection has magnitude $d|b^2-a^2|xy/\kappa_\pm$. This follows by resolving both in-plane vectors along their transverse unit directions and taking the dot product with the unit direction perpendicular to the output in that plane. The normal part is bounded by $d(bx\sqrt{1-y^2}+ay\sqrt{1-x^2})$.

The same $x,y$ work for both signs. On averaging the squares, the coefficient of $x^2y^2$ inside the factor $d^2$ becomes $C=(b^2-a^2)^2(a^2+b^2)/(\kappa_+^2\kappa_-^2)$. The other square is at most $b^2(1-y^2)+a^2y^2$ by Cauchy. Hence the mean square is at most $d^2\max(b^2,a^2+C)$. With $r=a^2/b^2$ and $s=d^2$, the second alternative divided by $b^2$ is

$$
sr+\frac{s(1-r)^2(1+r)}{(1-r)^2+4rs}
\le r+\frac{(1-r)^2}{1+r}\le1.
$$

The first inequality uses monotonicity in $s$. This proves (1).

The Fourier equation, symmetrized in the two input orders, now gives

$$
A_0'\le -A_2+\tfrac12\sum_{p,q}a_pa_q\max(|p|,|q|).
$$

The sign average uses reality. One can integrate the norm inequality mode by mode before summing to treat zero coefficients. Draw two independent lengths with probabilities $a_p/A_0$, and write $Q$ for the increasing quantile of one draw. The expected maximum equals $\int_0^1 2sQ(s)\,ds\le(2/\sqrt3)\sqrt{A_2/A_0}$, including for atomic laws. The zero solution is immediate. Thus

$$
A_0'\le -A_2+\sqrt{A_0^3 A_2/3}\le A_0^3/12. \tag{2}
$$

For $A_1$ we use $S_\pm\le\kappa_\pm$. Indeed if the absolute longitudinal components along the output are $h,j$, the projected length divided by the output length is at most $h\sqrt{1-j^2}+j\sqrt{1-h^2}\le1$. Averaging the squared output lengths gives

$$
A_1'\le-A_3+A_0 A_2,\qquad
A_1(t)\le\max\left(A_1(0),\sup_{s\le t}A_0(s)^2\right). \tag{3}
$$

For the second inequality use $A_2^2\le A_1A_3$ and $A_3\ge A_1^3/A_0^2$. When $A_1\ge A_0^2$ the right side is nonpositive.

Suppose $Z$ first reaches $H=4\,000\,000$ at time $T$. We have $Z(0)\le A_1(0)^2<H$. Since $A_1(T)\ge\sqrt H=2000$, (3) requires $A_0$ to have reached $\sqrt{2000}$ by $T$. Integrating (2) gives

$$
T\ge 6(1/25-1/2000)=0.237=:T_0. \tag{4}
$$


## A bound on how little energy a large gradient can cost

For a field $f$ use its own $E,Z,P$. Let $S=(\nabla f+\nabla f^\top)/2$, and use $\langle\cdot\rangle$ for normalized integration. We first prove the cubic estimate

$$
|g(f)|\le C_* (ZP)^{3/4},\qquad
C_*=\frac{2\sqrt2\,\pi}{6\cdot27^{1/4}}. \tag{5}
$$

### Keep the three signs together

The strain identity is $g(f)=-\tfrac43\langle\operatorname{tr}(S^3)\rangle$. For completeness, write $G=\nabla f=S+W$ with $W$ skew. Differentiating the transport term and integrating by parts gives $g=-\langle\operatorname{tr}(G^\top S G)\rangle=-\langle\operatorname{tr}(S^3)-\operatorname{tr}(SW^2)\rangle$. Since $\operatorname{tr}G=0$, $\operatorname{tr}(G^3)=3\det G$, and $\det G=\operatorname{div}(f_1\nabla f_2\times\nabla f_3)$ integrates to zero. Expanding $\operatorname{tr}(G^3)$ eliminates $\langle\operatorname{tr}(SW^2)\rangle$. See [Miller’s treatment of enstrophy through the strain](https://arxiv.org/abs/1710.05569).

Fix an ordered triple $p_1+p_2+p_3=0$ of nonzero wave vectors. Set $e_i=p_i/|p_i|$ and let $u_i$ be a unit transverse velocity, possibly complex. Put $D_i=e_i u_i^\top+u_i e_i^\top$ with ordinary transpose. We claim

$$
|\operatorname{tr}(D_1 D_2 D_3)|\le1. \tag{6}
$$

Collinear addresses give zero since each matrix interchanges the line and its orthogonal plane. Otherwise orient the common plane by $n$ along $p_1\times p_2$ and write $u_i=x_i(n\times e_i)+y_i n$. Thus $|x_i|^2+|y_i|^2=1$. Let $\alpha_i$ be the interior angle opposite side $|p_i|$ in the triangle of the three lengths.

An odd number of normal polarizations gives zero trace. Three in-plane polarizations also give zero because the product of two symmetric traceless two-by-two matrices is a scalar matrix plus a skew matrix. With only the first polarization in plane, the trace coefficient of $x_1 y_2 y_3$ is

$$
(e_1\cdot e_2)((n\times e_1)\cdot e_3)+
(e_1\cdot e_3)((n\times e_1)\cdot e_2)
=\sin(\alpha_2-\alpha_3).
$$

Indeed, measured from $e_1$, the two directions have angles $\pi-\alpha_3$ and $\pi+\alpha_2$. Cyclic permutation gives the other two coefficients. The trace is therefore the determinant of the matrix with columns

$$
(x_i,\ y_i\cos\alpha_i,\ -y_i\sin\alpha_i)^\top,\qquad i=1,2,3.
$$

Each column has Hermitian length one. Hadamard's inequality proves (6). In particular the same estimate holds if the three inputs come from different divergence-free fields.

Let $z_p=|p|\,|\widehat f(p)|_2$ with $z_0=0$. The strain contributes a factor $i/2$ per Fourier gradient. Thus (6) gives

$$
|g(f)|\le\tfrac16\sum_{p+q+r=0}z_p z_q z_r. \tag{7}
$$

### Estimate the lattice sum

For $\sigma\ge1$ define $h_0=0$ and $h_p=(\sigma^2+|p|^2)^{-2}$ otherwise. The estimate we need is

$$
\sum_{p+q+r=0}h_p h_q h_r\le\frac{\pi^4}{27\sigma^6}. \tag{8}
$$

The Fourier series of $h$ equals

$$
H_\sigma(x)=\frac{\pi^2}{\sigma}\sum_{m\in\mathbb Z^3}
 e^{-\sigma|x+2\pi m|}-\sigma^{-4}.
$$

To check the normalization, integration in polar coordinates gives $\int_{\mathbb R^3} e^{-\sigma|x|}e^{-ip\cdot x}\,dx=8\pi\sigma/(\sigma^2+|p|^2)^2$. Unfold the periodized integral and divide by $(2\pi)^3$. The subtracted constant removes the zero Fourier mode.

On the cube $[-\pi,\pi]^3$, every noncentral distance $d_m=|x+2\pi m|$ is at least $\pi$. Consequently $\sigma^3 e^{-\sigma d_m}\le e^{-d_m}$ for $\sigma\ge1$. The first finite calculation below verifies $\pi^2\sum_{m\ne0}e^{-d_m}<1$ uniformly. Hence $H_\sigma(x)\le(\pi^2/\sigma)e^{-\sigma|x|}$. Cubing preserves this order even where $H_\sigma$ is negative. The average of $H_\sigma^3$ is the left side of (8) by absolute convergence. Integrating the positive upper bound over all of $\mathbb R^3$ with the same volume normalization proves (8).

Now set $b_p=(\sigma^2+|p|^2)^{1/2}z_p$. Apply Hölder with four exponents equal to four to the product

$$
(b_p^2b_q^2)^{1/4}(b_q^2b_r^2)^{1/4}(b_r^2b_p^2)^{1/4}(h_ph_qh_r)^{1/4}.
$$

On summing over triples, each pair fixes the third address. This gives

$$
\sum_{p+q+r=0}z_pz_qz_r
\le (P+\sigma^2 Z)^{3/2}\frac{\pi}{27^{1/4}\sigma^{3/2}}.
$$

For nonzero $f$ choose $\sigma^2=P/Z\ge1$. This proves (5).

### Run the differential inequality backward from a finite level

Maximizing $-P+C_*Z^{3/4}P^{3/4}$ over $P\ge0$ yields

$$
Z'\le \frac{27}{128}C_*^4 Z^3
=\frac{Z^3}{2(36/\pi^2)^2}\le \frac{Z^3}{2B^2},
\qquad B=91/25=3.64.
$$

Integrating the inequality for $1/Z^2$ from $t$ to $T$ yields a **lower** bound at earlier times,

$$
Z(t)\ge\frac{B}{\sqrt{T-t+(B/H)^2}},\qquad
E(0)\ge2\int_0^T Z(t)\,dt\ge4B\sqrt T-4B^2/H. \tag{9}
$$

A solution reaching $H$ cannot have vanished at an earlier time. From (4) and (9) we obtain $E(0)>7.088$.


## The cost of the remaining field

Choose one representative $p$ from each pair $\pm p$ and give its line amplitude $a(p)=2|\widehat u_0(p)|_2$. Then $\sum a(p)\le5$ and $E(0)=\tfrac12\sum a(p)^2$. Let $a$ be the largest amplitude, attained since the list is summable. We have

$$
a\ge2E(0)/5>5/2,\qquad E(0)\le e(a):=\frac{a^2+(5-a)^2}{2}.
$$

The function $e$ increases for $a\ge5/2$, and $e(3.4)=7.06$. Thus $3.4<a\le5$. The address of this line satisfies $|p|_\infty\le4$ since otherwise its box cost would exceed five. Put $\lambda=|p|^2\in\{1,\ldots,48\}$. Equation (9) also gives

$$
T_0\le T\le U(a):=\left(\frac{e(a)+4B^2/H}{4B}\right)^2. \tag{10}
$$

The line's heat evolution $v$ is a solution by itself. All its velocities are perpendicular to $p$, even for a complex polarization. Write

$$
w=u-v,\quad F=\langle |w|^2\rangle,\quad Y=\langle |\nabla w|^2\rangle,\quad
L(t)=A_1(v)=a\sqrt\lambda e^{-\lambda t},\quad
I(t)=\int_0^t L(s)\,ds=\frac a{\sqrt\lambda}(1-e^{-\lambda t}).
$$

At time zero, $F_0:=F(0)\le(5-a)^2/2$. At time $T$, the gradient norm of $v$ is at most $\sqrt{48\cdot25/2}<25$, so

$$
Y(T)\ge(2000-25)^2>M:=3\,800\,000. \tag{11}
$$

No disjointness of the spectra at positive times is assumed.

### Energy and enstrophy after subtracting the heat flow

Let $N(b,c)=-\mathbb P(b\cdot\nabla c)$. The residual energy equation is

$$
F'/2=-Y+R,\qquad R=-\langle (w\cdot\nabla v)\cdot w\rangle,\qquad |R|\le LF/2.
$$

Indeed $\nabla v$ has the form $b(x)\otimes p$ with $b\perp p$ and $|b||p|\le L$. The product of the two orthogonal components of $w$ is at most $|w|^2/2$. In particular, since $Y\ge F$,

$$
e^{-I(t)}F(t)\le F_0 e^{-2t},\qquad
2\int_0^T e^{-I(t)}Y(t)\,dt\le F_0. \tag{12}
$$

In the production $g(v+w)$ let $g_{vww}$ denote the part linear in $v$ and quadratic in $w$. From (6)–(7) the three placements give

$$
|g_{vww}|\le\tfrac12 L Y,
$$

because for fixed $p$ the convolution of the two gradient amplitude lists for $w$ at $-p$ is at most $Y$ by Cauchy. The mixed production includes the pairing of $N(w,w)$ with $-\Delta v=\lambda v$. That pairing is $-\lambda R$ by integration by parts. It must be removed to compute the enstrophy of $w$ alone. Therefore

$$
\begin{aligned}
Y'/2&=-P(w)+g(w)+g_{vww}+\lambda R,\\
Y'&\le Y^3/(2B^2)+L Y+\lambda L F. \tag{13}
\end{aligned}
$$

This use of the full triad is important. Estimating the separate transport terms before recombining them loses the mixed coefficient.

### A contradiction on the last interval

Put $y=e^{-I}Y$ and add the remaining upper bound on the forcing to obtain

$$
h(t)=y(t)+\lambda F_0\int_t^T L(s)e^{-2s}\,ds.
$$

Equations (12) and (13) imply $h'\le e^{2I(T)}h^3/(2B^2)$ and $h(T)=e^{-I(T)}Y(T)$. The same backward integration as in (9) gives

$$
h(t)\ge \frac{e^{-I(T)} B}{\sqrt{T-t+(B/Y(T))^2}}.
$$

The estimate extends all the way back since a positive value at $T$ precludes an earlier zero of the nonnegative $h$ under this differential inequality. Integrate twice the displayed lower bound over the final $\delta=3/20$ time units, allowed by (4). Apply (11) and (12) to the two terms in $h$ and exchange the order of the forcing integral. The following inequality would be necessary,

$$
e^{-I(T)}(4B\sqrt\delta-4B^2/M)
\le F_0(1+J),\qquad
J=2\lambda\int_{T-\delta}^T(s-T+\delta)L(s)e^{-2s}\,ds. \tag{14}
$$

For $c=\lambda+2$ the integral equals

$$
J=\frac{2a\lambda^{3/2}}{c^2}
 e^{-c(T-\delta)}[1-(1+c\delta)e^{-c\delta}].
$$

The second finite calculation below shows that the left side of (14) exceeds the right side everywhere allowed by (10). This contradicts the assumed first time $T$.

## The two finite calculations

[The primary checker](source/proof.py) uses rational arithmetic, integer square roots and outward rounding. Bounds on exponentials follow by evaluating the degree 10 and 11 alternating Taylor polynomials for $e^{-q/64}$ and squaring six times with outward rounding. The checker verifies $0\le q\le64$ for every call. We use $3.14<\pi<22/7$.

**Periodization in (8).** By reflection and permutation it suffices to take the 20 sorted triples of intervals $[i\pi/4,(i+1)\pi/4]$, $0\le i<4$. For each $0<|m|_\infty\le2$ the distance is bounded below by $\pi/4$ times the Euclidean norm of the vector with coordinates $\max(0,i+8m_j,-i-1-8m_j)$, using the appropriate interval index $i$ for coordinate $j$. At shell $j\ge3$ there are $24j^2+2$ images at distance at least $(2j-1)\pi$. The ratio of successive upper bounds is at most $2e^{-2\pi}$. The [record](review/proof.txt) bounds ten times the combined image sum by $0.59588996752$.

**Separation in (14).** For every interval $[a_-,a_+]=[j/20,(j+1)/20]$ with $68\le j<100$, check all integers $1\le\lambda\le48$. The following expression is a lower bound for the left side of (14) minus its right side,

$$
\exp\!\left[-\frac{a_+}{\sqrt\lambda}(1-e^{-\lambda U(a_+)})\right]
(4B\sqrt\delta-4B^2/M)
-\frac{(5-a_-)^2}{2}\left[1+J(a_+,\lambda,T_0)\right].
$$

This uses monotonicity of $I$ in amplitude and time, and the decrease of $J$ with time. The [smallest of 1,536 lower bounds](review/proof.txt) is $0.298853272272$ on $[3.4,3.45]$ at $\lambda=6$. The list includes squared frequencies that need never occur. No bin assumes a sampled representative.

[The second checker](source/audit.py) uses the inequalities $(1-q/N)^N\le e^{-q}\le(1+q/N)^{-N}$ with $N=2^{19}$. It uses eight octant boxes with images through shell three, amplitude bands of width $1/5$, and 128 subintervals for (14), bounding the exponential by its left value while integrating the linear factor exactly. Its [record](review/audit.txt) gives an image bound below $0.985$ after multiplying by ten, and a minimum gap of at least $0.120427$. It also compares the direct Euler sum against the trace on 4,086 nonzero real triads. These spot checks help detect implementation errors. Equation (6) supplies the proof for arbitrary complex data.


## Continuation and the production budget

We have excluded $Z=H$ everywhere on the smooth interval. To make continuation and the production budget explicit, suppose $A_1$ first reaches $10^{18}$. At any time up to and including that event, split the Fourier sum at $|p|_\infty=R_*=2\cdot10^9$. Cauchy and the cubic shell counts give

$$
A_0\le\sqrt{26 R_* Z}+ A_1/R_* <10^9.
$$

Indeed the sum of $1/|p|^2$ over shell $j$ is at most $(24j^2+2)/j^2\le26$. Equation (3) rules out that first event. Hence $A_1<10^{18}$ and $A_0<10^9$ throughout. Pointwise the velocity gradient has operator norm at most $A_1$, so $|g|\le A_1 Z<4\cdot10^{24}$.

For clarity, one can restart the heat integral in Fourier $\ell^1$ with a lifetime depending only on the $A_0$ bound. The bilinear integral has norm bounded by a constant times $\sqrt{\tau}$ times the two supremum norms on a time interval of length $\tau$, since $\sup_k |k|e^{-s|k|^2}\le C/\sqrt{s}$. The same estimate holds with weights $e^{\sqrt t |k|}$ measured from the restart time, using $\sqrt t-\sqrt s\le\sqrt{t-s}$ and absorbing $e^{\sqrt{t-s}|k|}$ into the heat bound. The linear heat evolution in this norm is bounded by $e^{1/4} A_0$ at restart. Contraction on a sufficiently short common interval therefore gives a solution smooth at every positive time from restart, unique also in the unweighted class. Restarting sufficiently close to a hypothetical finite endpoint extends past it. This closes the claim.

## Reproduction and scope

Run `python3 -B reproduce.py` in this directory. It verifies the recorded hashes and compares the output of both checkers byte for byte with the December 21 records. Both checkers originated in the same investigation. The finite arithmetic and the analytic implications have different verification scopes. [Unit-torus theorem, comparison and audit](README.md)
