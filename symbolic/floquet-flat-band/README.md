# Sharp recovery of a flat-band Floquet winding from noisy finite snapshots

Jacob Hollenbeck | Independent researcher

For a two-band static Hamiltonian with fixed band energies and unknown Bloch eigenprojectors, we determine the critical snapshot error for universal recovery of the winding in the gap at $-1$. The threshold is a product of a time-sampling factor and a momentum-sampling factor. At equality we give two Hamiltonians with windings $0$ and $1$, the same noisy finite record, and the prescribed endpoint gap. This solves a restricted case of the time-dependent problem in [Physics Commons proposal #727](https://github.com/OpenRSI-Foundation/physics-commons/issues/727).

## Model and theorem

Let $k=(x,y)$ lie in $(\mathbb R/2\pi\mathbb Z)^2$ with its flat Euclidean quotient distance $d$. Fix $T>0$, $0<\gamma\le\pi$, $L\ge0$, and the Pauli matrices $\sigma=(\sigma_x,\sigma_y,\sigma_z)$. The family is

$$
\frac{T}{\hbar}H_n(k)=\pi I+\gamma n(k)\cdot\sigma,\qquad n:\mathbb T^2\longrightarrow S^2,\qquad
\frac{\|H_n(k)-H_n(k')\|_{\rm op}}{\hbar}\le Ld(k,k').
$$

Here $\|\cdot\|_{\rm op}$ is the spectral norm. The matrices $H_n$ are time independent and therefore $T$-periodic. Their exact speed bound is $\|H_n\|_{\rm op}/\hbar=(\pi+\gamma)/T$. Thus the family is admissible for a prescribed bound $\Omega$ precisely when $\Omega T\ge\pi+\gamma$. Its propagator starts at $I$, and its two endpoint eigenvalues have angular distance exactly $\gamma$ from $-1$.

Fix $\delta,\Delta>0$ and $\varepsilon\ge0$. Quantify over **every** finite set $G$ with $\sup_k\min_{q\in G}d(k,q)\le\delta$ and **every** schedule $0=t_0<\cdots<t_m=T$ with gaps at most $\Delta$. A zero-radius net on this torus would require all momenta. Two drives share a record if, at every sampled pair $(q,t_j)$, one complex $2\times2$ matrix $Y(q,t_j)$ lies within $\varepsilon$ of both propagators in spectral norm. The matrices $Y$ may be arbitrary. Universal identification means that every pair sharing such a record has the same winding.

Set $\ell=LT/\gamma$ and $D=\min(\Delta,T)$. Define

$$
s_*=
\begin{cases}
\sin\gamma,&0<\gamma\le\pi/2,\\[2pt]
\max\{\sin\gamma,\ \cos(\gamma D/(2T))\},&\pi/2<\gamma\le\pi.
\end{cases}
$$

**Theorem.** If $\ell<1$, every admissible texture has winding zero. If $\ell\ge1$, universal identification holds exactly when

$$
\boxed{\quad \varepsilon<\varepsilon_{\rm crit}
=s_*\cos\!\big(\min\{\ell\delta,\pi/2\}\big).\quad}
$$

The boundary belongs to the ambiguity region, including $\varepsilon_{\rm crit}=0$. For example, when $\ell\delta\ge\pi/2$, two different windings can agree exactly at every sampled momentum for the entire period. When $\gamma=\pi$ and $\Delta\ge T$, the endpoint-only schedule can conceal their difference at every momentum.

## Winding and the measured discrepancy

Write $\tau=t/T$ and $P_\pm=(I\pm n\cdot\sigma)/2$. The propagator is

$$
U_n(k,t)=e^{-i\pi\tau}\big(\cos(\gamma\tau)I-i\sin(\gamma\tau)n(k)\cdot\sigma\big).
$$

For the principal logarithm with cut at $-1$, put $K_\pi=(i/T)\log U_n(k,T)$. Its eigenvalues on $P_+$ and $P_-$ are $(-\pi+\gamma)/T$ and $(\pi-\gamma)/T$. The periodized loop is therefore $V_n(k,t)=U_n(k,t)\exp(itK_\pi)=\exp(-2\pi i\tau P_+)$. This also holds at $\gamma=\pi$, when $K_\pi=0$.

Use the orientation $dt\wedge dx\wedge dy$ and write $A_j=V^{-1}\partial_j V$. The winding in the chosen gap is the integer of the periodized loop,

$$
W[V]=\frac{1}{8\pi^2}\int_0^T\!\int_{\mathbb T^2}{\rm tr}\big(A_t[A_x,A_y]\big)\,dx\,dy\,dt.
$$

This is Eq. (4) of Rudner et al. Their Appendix C gives $W[\exp(2\pi i\tau P)]=C(P)$ with the convention below. Reversing the time on that loop gives

$$
W[V_n]=-C(P_+)=-\deg n,\qquad
C(P_+)=\frac1{2\pi i}\int_{\mathbb T^2}{\rm tr}\,P_+[\partial_xP_+,\partial_yP_+]\,dx\,dy
=\frac1{4\pi}\int_{\mathbb T^2}n\cdot(\partial_x n\times\partial_y n)\,dx\,dy.
$$

The last identity is the Pauli commutator identity. For Lipschitz textures the degree is the topological degree, equivalently the integral of the pulled-back spherical area form using almost-everywhere derivatives. The winding identity also follows by a uniform smooth approximation and homotopy on $S^2$. [Rudner, Lindner, Berg and Levin, Eqs. (4), (13) and Appendix C](https://arxiv.org/pdf/1212.3324)

Let $\theta(k)=d_{S^2}(n_1(k),n_2(k))$, with $d_{S^2}$ the unit-sphere angle. Arbitrary complex copies are essential here. The two spectral-norm balls meet exactly when their centers are at distance at most $2\varepsilon$, and their arithmetic midpoint attains half that distance. Since $\|v\cdot\sigma\|_{\rm op}=|v|$, the least common error at $(k,t)$ is

$$
\frac12\|U_{n_1}(k,t)-U_{n_2}(k,t)\|_{\rm op}
=\sin(\gamma t/T)\sin\!\big(\theta(k)/2\big).
$$

## Minimizing the largest sampled sine

For $\gamma\le\pi/2$ the largest sampled value always occurs at $T$. For $\gamma>\pi/2$ the endpoint already requires a maximum of at least $\sin\gamma$. For a proposed bound $s\in[\sin\gamma,1]$, the times at which $\sin(\gamma t/T)>s$ form the open interval with ends

$$
t_-=\frac{T}{\gamma}\arcsin s,\qquad
t_+=\frac{T}{\gamma}(\pi-\arcsin s).
$$

Its width is $2T\arccos(s)/\gamma$. A schedule can avoid the open interval exactly when this width is at most $D$. To attain the bound, sample its two ends, include $0,T$, and subdivide the two outside intervals to respect $\Delta$. Coincident endpoints are included once. This proves that the minimum, over all admissible schedules, of $\max_j\sin(\gamma t_j/T)$ is $s_*$ and that a finite schedule attains it.

## Universal recovery

The Hamiltonian bound gives $|n(k)-n(k')|\le\ell d(k,k')$. It also gives $d_{S^2}(n(k),n(k'))\le\ell d(k,k')$ by mapping a shortest torus geodesic and bounding its spherical arc length. If $\ell<1$, then $d_{S^2}(n(x,y),n(0,y))\le\pi\ell<\pi$. The unique short great-circle arcs deform $n$ to a map depending only on $y$, which has degree zero.

Suppose a pair has different degrees. There must be a momentum $k_*$ with $n_1(k_*)=-n_2(k_*)$, since otherwise the same short-arc homotopy joins the two maps everywhere. Choose $q\in G$ within $\delta$ of $k_*$. The spherical triangle inequality gives $\theta(q)\ge\max\{0,\pi-2\ell\delta\}$. At the time of the largest sampled sine, the least common error at this $q$ is therefore at least $\varepsilon_{\rm crit}$. This proves identification for every $\varepsilon<\varepsilon_{\rm crit}$.

## Boundary construction

Assume $\ell\ge1$ and set $R=\pi/(2\ell)$. In the open disk of radius $2R\le\pi$ about the origin, use polar coordinates $(r,\varphi)$ and write a texture of polar angle $f$ as $(\sin f\cos\varphi,\sin f\sin\varphi,\cos f)$. Define the two polar angles by

| Radius | $f_1(r)$ | $f_2(r)$ |
| --- | --- | --- |
| $0\le r\le R$ | $\ell r$ | $\pi-\ell r$ |
| $R\le r\le 2R$ | $\pi-\ell r$ | $\pi-\ell r$ |
| $r\ge 2R$ | $0$ | $0$ |

Both textures extend continuously over the origin and are constant north on and beyond the outer circle. This also identifies the boundary consistently when $2R=\pi$, the torus injectivity radius. Their differential in the orthonormal radial and angular directions has orthogonal images of lengths $|f_j'(r)|$ and $|\sin f_j(r)|/r$. On the disk those lengths are bounded by $\ell$, since $|\sin f_j|=|\sin(\ell r)|\le\ell r$, and outside the disk both are zero. Integrating along straight segments in the periodic lift, split at circle crossings, gives the global spherical Lipschitz bound $\ell$ even across the seams. The center values follow by continuity. Both Hamiltonians thus obey the prescribed $L$.

Integrating the area form in these coordinates gives $\deg n_j=(\cos f_j(0)-\cos f_j(2R))/2$. The degrees are $0,-1$, respectively, so the windings are $0,1$. Their spherical separation equals $\pi-2\ell r$ for $r\le R$ and zero elsewhere.

For an explicit finite sampling set let $h=\min\{\delta,R\}$. Add six equally spaced vertices on the circle $r=h$. They cover the closed disk of radius $h$ to distance at most $h$. Indeed a point of radius $r\le h$ differs in azimuth from one vertex by at most $\pi/6$, so its squared Euclidean distance is at most $r^2+h^2-2rh\cos(\pi/6)\le h^2$. Next take a square $N\times N$ periodic grid, with $N=\lceil2\sqrt2\,\pi/\delta\rceil$. Project every grid point strictly inside this disk radially onto its boundary, sending the origin to $(h,0)$. Adjoin the resulting grid to the six vertices.

The original grid has covering radius $\sqrt2\pi/N\le\delta/2$. For a point $p$ outside the open disk, take a nearest original grid point $z$. If $z$ was projected, its displacement $h-d(0,z)$ is at most $d(p,z)$ by the reverse triangle inequality. Hence the new grid covers $p$ to distance at most $\delta$. All samples are at radius at least $h$, and the six vertices attain $h$.

For this net the largest sampled $\sin(\theta/2)$ is exactly $\cos(\ell h)$. Take an attaining schedule from the sine calculation and use the arithmetic midpoint at every sample. The largest error to either drive is exactly $s_*\cos(\ell h)=\varepsilon_{\rm crit}$. This pair works for every larger allowed error with the same gap, winding values, grid, and schedule.

## A sufficient bound for general time-dependent drives

For comparison, let the $T$-periodic Hermitian generators in proposal #727 have time-measurable $H/\hbar$ of norm at most $\Omega$ and spatial Lipschitz constant at most $L$, with propagators solving the equation almost everywhere. Assume angular endpoint gap at least $\gamma$ for both drives and keep the finite-net, schedule and copy conventions above. Set

$$
\beta=2\arcsin(\min\{\varepsilon,1\}),\qquad A=\beta+2LT\delta.
$$

Either $\Omega T<\pi+\gamma$, or the two inequalities $A<2\gamma$ and $A+\Omega D<\pi$ together, suffice for equal winding. Optimality of these bounds for general drives with finite momentum sampling is an open part of the proposal. [Original sufficient bound](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/observation/floquet-noisy-sampling/baseline.md)

To see this, use the bi-invariant angular distance $d_{\rm ang}(U,V)$, the maximum absolute principal eigenangle of $U^\dagger V$. It obeys $\|U-V\|_{\rm op}=2\sin(d_{\rm ang}(U,V)/2)$. The integral of the generator norm bounds this distance along a unitary path. Indeed, apply the path to an eigenvector of the relative unitary for a maximal absolute eigenangle. The path of that vector on the real unit sphere has length at least this angle and at most the generator integral. The exponential path given by the relative eigenangles attains the bound. If a unitary $F$ has eigenvector $v$ of eigenvalue $-1$ with $\|v\|=1$, then for a unitary $U$ with margin $\gamma$,

$$
\|U-F\|_{\rm op}\ge\|(U+I)v\|\ge 2\sin(\gamma/2).
$$

Thus visiting the cut requires angular travel at least $\pi$ from $I$ and at least $\gamma$ from the visit to the terminal unitary. If $\Omega T<\pi+\gamma$, each drive avoids the cut at every time and contracts with its principal logarithm to the identity evolution through gapped endpoints.

At a sampled time and sampled momentum the pairwise angular distance is at most $\beta$. Comparing one drive at $k$ and a neighboring $q$ in the interaction picture gives a relative generator of norm at most $Ld(k,q)$, hence angular distance at most $Ltd(k,q)$. Two such comparisons bound the distance between drives at every momentum at sampled times by $A$. Each drive travels at most $\Omega D/2$ to the nearer sampled time, giving the global bound $A+\Omega D$. Below $\pi$ the principal geodesic interpolating between drives is continuous in $(k,t)$ and fixed at $t=0$. At $T$, that geodesic has length at most $A$. A crossing of the cut would require each subarc from its respective endpoint to have length at least $\gamma$. The strict bound $A<2\gamma$ excludes that crossing, so the endpoint gap stays open during the homotopy.

## Numerical reproduction

From this directory run

    python3 -I check.py

The check evaluates the matrices at the constructed finite samples for $T=1$, $\gamma=3\pi/4$, $\Delta=1/3$, $\ell=2$ and $\delta=\pi/8$. It compares the largest midpoint error with $\cos(\pi/8)\cos(\pi/4)$ and independently computes both texture degrees by oriented spherical triangles. The measured midpoint error was $0.653281482438188$. [Recorded output](output.txt)
