# PC-3520 · Global continuation on a weighted Fourier ball

Jacob Hollenbeck · proposed partial result for expert review · December 30, 2026

## Statement on the registered unit torus

Let the unforced incompressible Navier–Stokes equation on $\mathbb R^3/\mathbb Z^3$ have kinematic viscosity $\nu>0$. Fix the coordinate axes and origin. For real, smooth, divergence-free initial velocity $u_0$, write $m=\int_{[0,1]^3}u_0(x)\,dx$ and
$$
b_k=\int_{[0,1]^3}(u_0(x)-m)e^{-2\pi i k\cdot x}\,dx,
\qquad |b|_{\rm box}=\sum_{j=1}^3(|\Re b_j|+|\Im b_j|).
$$
**Claim.** If $\sum_{k\ne0}2^{\lfloor |k|_\infty/5\rfloor}|b_k|_{\rm box}\le10\pi\nu$, the unique smooth solution continues globally in forward time, and
$$
\int_{[0,1]^3}|\nabla u(x,t)|^2\,dx<4{,}000{,}000\,(2\pi)^4\nu^2
\qquad(t\ge0).
$$
Conventional enstrophy is half this integral for periodic divergence-free fields. The mean velocity is arbitrary. The hypothesis allows infinitely many modes, arbitrary phases within the specified budget, and both transverse polarizations. The real-and-imaginary box is defined in the stated Fourier coordinates.

### Conversion

Put $\kappa=2\pi$, $y=\kappa(x-mt)$, $s=\kappa^2\nu t$, and $u=m+\kappa\nu v(y,s)$. Set $p(x,t)=(\kappa\nu)^2q(y,s)$, with an arbitrary function of time available to fix the pressure mean. The two mean-advection terms cancel. The remaining acceleration, convection, pressure gradient and viscous term have the same factor $\kappa^3\nu^2$. Thus $v$ solves the viscosity-one, mean-zero equation on the $2\pi$-torus. Its initial normalized Fourier coefficients are $b_k/(\kappa\nu)$. The condition above becomes the radius-five condition in the [proof](proof.md). Normalized integration is preserved by the coordinate change. The gradient is multiplied by $\kappa^2\nu$, and the cubic gradient production by $\kappa^6\nu^3$. In particular the additional bound in the proof translates to $|g_u(t)|<4\cdot10^{24}\kappa^6\nu^3$ for $\tfrac12 Z_u'=-\nu P_u+g_u$, $Z_u=\int|\nabla u|^2$, $P_u=\int|\Delta u|^2$.

## Comparison with existing results

**Fourier small data.** Ambrose, Lopes Filho and Nussenzveig Lopes, Theorem 1 and Remark 1, prove periodic global existence for sufficiently small reciprocal-frequency norm $X=\sum_{k\ne0}|\widehat v(k)|_2/|k|$. Membership in $K_5$ alone gives $X\le5$. A concrete comparison in the present conventions uses the projected symmetric multiplier bound $S\le|p+q|$ in the proof. It gives $X'\le-A_1+A_0^2/2\le-(1-X/2)A_1$. This sufficient small-data estimate covers $X<2$. The earlier project estimate uses $X\le3\sqrt3/2$. Neither numerical cutoff includes the example below. The two constants here are project comparisons, not constants attributed to Theorem 1. [Periodic Fourier theory](https://arxiv.org/abs/2205.12383)

**A datum that distinguishes the tests.** In the viscosity-one coordinates set
$$
v_0(y)=4\sin(y_3)e_1+\tfrac12\sin(4y_1)e_2+\tfrac12\sin(4y_2)e_3.
$$
Each sine contributes a conjugate pair, and each weight is one. The box budget is exactly $5$, $X=17/4$, $E_0=33/4$, and $Z_0=12$. The three wavevectors span space. For example, advection of the second sine by the first has a nonzero transverse component at $(4,0,1)$. The same datum also misses the elementary energy-product guarantee from Eq. (9) of our proof: integrating $Z'\le Z^3/(2B^2)$ against $E'=-2Z$ gives an all-time bound when $E_0 Z_0<4B^2$; here $E_0Z_0=99$ and $4B^2<54$. This example distinguishes sufficient criteria. It does not establish that its own regularity was previously unknown. Conversely, a sufficiently high-frequency shear can have arbitrarily small $X$ while exceeding the box budget.

**Energy, enstrophy and stability.** The strain production identity is established background. Miller develops the strain approach on $\mathbb R^3$. Kang, Yun and Protas give the periodic energy–enstrophy convention and report the standard cubic differential estimate in Eqs. (3)–(11); integrating that scalar estimate alone gives a finite time interval in general. In their unit-torus convention, Eq. (10) together with Eq. (8a) gives global control if $K(0)\mathcal E(0)<16\pi^4\nu^4/27$. The example above has $K(0)\mathcal E(0)=99(2\pi)^6\nu^4/4$. Morosi and Pizzocchero give a general periodic framework for certifying approximate solutions. Stability of exact periodic backgrounds is also known. Here the background is selected from each putative first-hit datum and the leftover energy is bounded uniformly over all admissible amplitudes and addresses. The proposed contribution is this explicit whole-ball estimate. A stronger previously published inclusion has not been excluded. [Miller](https://arxiv.org/abs/1710.05569) · [Kang, Yun and Protas](https://arxiv.org/abs/1909.00041) · [Morosi and Pizzocchero](https://arxiv.org/abs/1104.3832) · [Stability of smooth periodic solutions](https://www.sciencedirect.com/science/article/pii/S0893965920304997)

**Registered scope.** PC-3520 asks about every smooth periodic datum with zero forcing. Its card lists the broad question as disputed and assigns expert review. The periodic Navier–Stokes result described in the cited OpenAI repository allows forcing. Neither result decides the all-data, zero-forcing question posed on this card. The submission makes no priority, optimal-radius, or unrestricted regularity claim. [PC-3520](https://openrsi.foundation/openrsi-physics/commons/p/PC-003520/) · [Clay formulation](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf) · [Scope of the cited certificates](https://github.com/openai/NavierStokesAndEuler)

## Verification and proof review

Run from this directory with Python 3.10 or later, using only the standard library:

```sh
python3 -B reproduce.py
```

The replay verifies the pinned hashes, executes two rational checkers, and compares stdout with the two original records. The primary calculation covers all 1,536 amplitude/frequency slabs with a minimum certified gap of 0.298853272272. The second implementation uses different exponential enclosures and a different partition, with a minimum certified gap of 0.120427 or greater. Its 4,086 real-triad spot checks supplement the written complex-polarization proof. The historical fleet wrapper in source/run_proof.py is included for hash verification; the replay does not execute it. [Primary record](review/proof.txt) · [Second record](review/audit.txt)

**Analytic steps for a referee.** The following implications connect the finite arithmetic to the PDE.

1. In (1)–(4), reality permits pairing $q$ with $-q$ and conjugating its polarization. The bound on each symmetrized output uses its complex transverse norm. The quantile bound on the mean maximum yields $A_0'\le A_0^3/12$. Any first hit of $Z=4{,}000{,}000$ must occur after time 0.237.
2. In (5)–(9), ordinary transpose enters the Fourier trace, while Hadamard bounds its absolute determinant using Hermitian column norms. The periodized lattice kernel omits the zero mode. With normalized volume this gives $36/\pi^2>B=91/25$ and $Z'\le Z^3/(2B^2)$. Backward integration to a finite level forces $E_0>7.088$.
3. This energy forces a conjugate pair of total amplitude $a>3.4$. Reality supplies the factor $1/2$ in $E_0=\frac12\sum a(p)^2$. The box budget forces its squared wave number into $1,\ldots,48$. Its isolated heat evolution is an exact solution. In (13), the mixed cubic includes $\langle-\Delta v,N(w,w)\rangle=-\lambda R$, so removing that pairing gives the displayed $+\lambda R$.
4. The necessary last-interval inequality (14) uses both residual energy dissipation and the backward enstrophy estimate. Its interval upper and lower bounds contradict one another on the entire admissible set. The argument allows frequency overlap after time zero. Excluding a finite-level hit bounds the gradient throughout the smooth lifespan; the final Fourier restart extends past any hypothetical finite endpoint.

The December 21 source records came from one investigation. This December 30 preparation checked the scaling, constants, comparison datum, and analytic chain, and replayed the finite inequalities. The package contains a written proof and arithmetic checks; independent PDE review is requested.
