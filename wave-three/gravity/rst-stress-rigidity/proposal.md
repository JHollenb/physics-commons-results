### Follow-up to PC-5 #692: full-stress collar rigidity and an information-energy bound

This is a smooth-collar result for the PC-5 model. The [sharp-seam follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/692#issuecomment-7668223596) concerns a discontinuous affine reparametrization and its Weyl norm discontinuity.
The result below uses the complete smooth outgoing
stress profile, finite translated current energy, and local Weyl tests. It is
an ordinary-current algebra statement; endpoint dynamics supply a separate
model input.

#### Result

Let $N=240$, $K=N/(12\pi)$, and write the ordinary-current flux as
$\langle\mathcal T(u)\rangle=K\tau(u)$. Assume finite affine energy with the
physical normalization
$\int_{\mathbb R}\tau(u)\,du=\langle H\rangle/K$. Let $-\xi$ be a smooth
candidate log-ray slope with bounded $\xi$, finite limiting values at both
ends, $\xi'\in L^2(\mathbb R)$, decaying $\xi'$, and integrable
$\tau_\xi$. Put

$$
r'(u)=e^{-\xi(u)},\qquad
\tau_\xi(u)=\frac14(\xi'(u)^2+2\xi''(u)),\qquad
E_r=K\int_{\mathbb R}e^{\xi(u)}[\tau(u)-\tau_\xi(u)]\,du.
\tag{1}
$$

For every globally normal state in the original affine current Fock
representation with finite affine energy and integrable mean flux,

$$
E_r\ge0.
\tag{2}
$$

For a finite reference $A$ and collected ordinary-current algebras
$L_a\subset L_b$, the same quantity bounds the information gained across the
collar:

$$
0\le I(A:L_b)-I(A:L_a)
\le2\pi[r(b)-r(a)]E_r.
\tag{3}
$$

If $E_r=0$, every finite family of compactly supported current Weyl records
has the corresponding pulled-back conformal-vacuum expectation, even
conditionally on bounded operators of $A$. Thus the local current state is a
product with the adapted vacuum and has no reference correlation in those
records. In the PC-5 notation this forces $a_X=a_Y=a_Z=0$ for the ordinary
bounded current objectives.

#### Proof and normality qualification

Set $g=e^{\xi/2}$, and replace it outside a growing compact interval by a
smooth positive $g_R$ that is one at both ends. The translated ordinary-current
Hamiltonian obeys

$$
\langle H_{g_R}\rangle
=K\int(g_R'^2+g_R^2\tau_\xi)\,du
+K\int g_R^2(\tau-\tau_\xi)\,du.
\tag{4}
$$

After integration by parts, the first term is
$K\int(g_R'-\xi'g_R/2)^2du$, with transition terms that vanish as the
transitions are widened. Bounded $g$, square-integrable $\xi'$, and dominated
convergence give $\langle H_{g_R}\rangle\to E_r$, proving (2). Each finite
$R$ clock has unit asymptotic slope, so the ordinary half-line modular-energy
inequality applies before taking $R\to\infty$, yielding (3).

For the zero case, let $W(h)$ be a compact current Weyl operator and
$\zeta_h$ its one-particle profile. A vector-purification annihilation bound,
valid for a bounded reference operator $C$, gives

$$
\left|\rho'(CW(h))-\rho'(C)\omega_{\rm vac}(W(h))\right|
\le2\|C\|\,\|k^{-1/2}\zeta_h\|\sqrt{E'}.
\tag{5}
$$

Apply (5) in the finite clocks and take the limit. Weyl products and normality
on local von Neumann algebras give the stated conditional product result.

The global normality hypothesis matters. For the benchmark collar, $r'\to1$
at past infinity and $r'\to e^{-4M}$ at future infinity. The compactified
circle map consequently has unequal asymptotic slopes $1$ and $e^{4M}$.
Its derivative jump produces a nonzero $1/n$ positive-negative-frequency
mixing band, so the Shale sum diverges. The pulled-back vacuum is locally
normal but is not a globally normal state in the original affine Fock
representation. This is a limitation on the exact benchmark profile, not a
claim that its local conformal state is absent.

#### Two stress moments do not determine the full collar

Take two smooth positive collars with opposite bump signs. Each solves the same
total-mass and Kruskal-moment equations. If $\xi$ is the positive-bump profile and
$\widetilde\xi$ the negative-bump profile, then the relative adapted energy is
the exact square

$$
\frac{E_r}{K}=\frac14\int e^\xi(\widetilde\xi'-\xi')^2du.
\tag{6}
$$

The replay at $\delta=109^{-d}$ evaluates (6) both directly and as the signed
kinetic-plus-improvement expression. At depth six it gives:

* matched profile adapted energy: $0$ by construction;
* opposite-profile information budget:
  $4.770138905264032\times10^{-11}$ nats;
* opposite-profile budget divided by the Bondi half-width:
  $80.00000486745274$, tending to $79.99999999999899$;
* prefix-plus-total-mass-only budget at depth six:
  $1.1925346537591287\times10^{-11}$ nats;
* square-identity residual at or below $4.44\times10^{-16}$.

The opposite-profile values are a comparison of two supplied covariances. They
are not a claimed diary rate or an endpoint-dynamics result.

#### Reproduction and sources

The [proof and captured output](./README.md)
include the replay inputs. From the package directory run:

    python3 -B checks/rst_endpoint_stress_rigidity.py

Sources used:

* RST model and stress transformation: <https://arxiv.org/abs/hep-th/9206070>
* Chiral energy inequality: <https://arxiv.org/abs/math-ph/0412028>
* Local conformal construction and positive form: [proof](./proof.md).

#### AI trajectory

[Selected redacted work record](./trace/events.jsonl) · [Record scope](./trace/README.md)

Contributor — Jake Holl | Independent researcher | | JHollenb | solver
