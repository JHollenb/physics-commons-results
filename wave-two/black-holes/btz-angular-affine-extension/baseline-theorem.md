# BTZ stress baseline and open boundary

## Fixed setup

Use units $\hbar=c=\ell=1$ and the right nonrotating BTZ exterior with $r_+=1$. The bulk scalar is free with $m^2=\Delta(\Delta-2)$ in alternate quantization, and the right state is Hartle--Hawking. The left system is a thermal copy in the thermofield-double case. A real compact switch $\chi$ is supported in $[t_0,t_1]$, and $U$ is affine on the right future horizon. The post-switch region is $U>e^{t_1}$.

Let $E^{(n)}(U;\lambda)$ be the angular-mode contribution to the vacuum-subtracted null stress and

$$
E^{(n)}_{\rm even}(U;\lambda)
=\frac12\left(E^{(n)}(U;\lambda)+E^{(n)}(U;-\lambda)\right).
$$

The full rotationally invariant sum is

$$
E_{\rm even}(U;\lambda)
=E^{(0)}_{\rm even}(U;\lambda)
+2\sum_{n\ge1}E^{(n)}_{\rm even}(U;\lambda).
$$

## Proved baseline

At $\Delta=\tfrac12$, with a single-sign switch and the generalized-free left-kernel hypotheses, the mode-0 series converges for every real $\lambda$ and

$$
E^{(0)}_{\rm even}(U;\lambda)
=\sum_{k\ge1}\mu^{2k}e_k(U)>0,\qquad \mu=4\pi\lambda,
$$

for every post-switch $U$ and nonzero $\lambda$; the order-$\mu^2$ coefficient is already positive.

For $\tfrac12\le\Delta<1$ and a thermal left/right copy, the order-$\lambda^2$ mode-0 coefficient is positive for every single-sign switch exactly through $\Delta\le\tfrac23$. Above $\tfrac23$ there are single-sign late-time negatives, and from $\Delta\ge\tfrac34$ every switch has a late-time negative mode-0 coefficient. At order $\lambda^2$, the KMS commutator representation proves finiteness of the point-split even stress during the switch at $\Delta=\tfrac12$, mode by mode. Passivity plus energy balance gives, mode by mode,

$$
\int_0^\infty U\,\mathcal E_n(U;\lambda)\,dU\ge0,
$$

and hence the Killing-weighted full sum is nonnegative.

## What is already negative and what remains open

The source records a measured, non-interval-certified full-angular pointwise pocket for the $w=2\ln2$ bump at

$$
U_*=2\cdot109^{77/216}=11.616\ldots.
$$

At order $\mu^2$, the mode-0 value is $+7.8013\times10^{-5}$, while modes $1,\ldots,7$ are respectively

$$
-1.095,-2.296,-3.136,-2.981,-2.085,-1.060,-0.3217
\quad\times10^{-5},
$$

and the full sum is $-1.7750\times10^{-4}$ through $n\le14$ and $-1.774\times10^{-4}$ through $n\le110$. At this $U_*$, the all-order even stress remains negative in the measured runs $\mu=0.1,0.236,1,3$ and turns positive only near $\mu\approx3.2$. These are trends, not a proof.

The primary open quantity is the order-$\mu^2$ post-switch affine integral. If $e_1^{(n)}(U)$ denotes the coefficient of $\mu^2$ in $E^{(n)}_{\rm even}(U;\lambda)$, set

$$
A_2(\chi)
=\lim_{N\to\infty}\int_{e^{t_1}}^\infty
\left(e_1^{(0)}(U)+2\sum_{n=1}^N e_1^{(n)}(U)\right)dU.
$$

The genuinely open finite-coupling extension is the analogous quantity

$$
A(\chi,\lambda)
=\lim_{N\to\infty}\int_{e^{t_1}}^\infty
\left(E^{(0)}_{\rm even}(U;\lambda)
+2\sum_{n=1}^N E^{(n)}_{\rm even}(U;\lambda)\right)dU,
$$

with the limit, point-splitting, and any necessary tail subtraction specified. The source reports the finite-coupling $A>0$ for tested bump widths $0.1$ through $3$ but explicitly states that no proof exists for this affine average. The order-$\lambda^2$ problem is the smallest precise target; the all-order version should not be used to obscure it.
