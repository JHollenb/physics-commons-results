# Proof and evidence excerpt

This is a self-contained excerpt of the candidate result. The canonical source is the file
quantum/papers/quantum-clock-maxwell-continuum.md in the immutable jacobs-notebook revision
listed in ../source-map.md.

## Model

Use optical units $\hbar=c=k_0=1$. The transverse Maxwell modes on the torus have
$D=\operatorname{diag}(\omega_i)$, $\omega_i=|n_i|\geq1$, with the zero-flux sector removed.
For a smooth aperture $w$, let $M^0$ and $B^0$ be the number and pair kernels. At cutoff $K$, put
$$
A_K(q)=D+f(q)M_K^0,\qquad B_K(q)=f(q)B_K^0,
$$
$$
H_{F,K}(q)=d\Gamma(A_K(q))+\frac12(a^\dagger B_K(q)a^\dagger+aB_K(q)a).
$$
The clock lives on $I=(-a,a)$ with Dirichlet conditions and bounded physical potential. The
calibrated joint operator is
$$
H_K=-\frac{1}{2M_{\rm eff}}\partial_q^2+V_{\rm phys}(q)+H_{F,K}(q)-e_K(q).
\tag{1}
$$

At fixed $q$, the small symmetric Riccati solution $X_K$ satisfies
$$
A_KX_K+X_KA_K+B_K+X_KB_KX_K=0,
\tag{2}
$$
and the normal-ordered ground energy is $e_K(q)=\tfrac12\operatorname{Tr}(B_KX_K)$.

## Hypotheses and renormalization obstruction

Write $f_*=\sup_{q\in I}|f(q)|$, $m=\|M^0D^{-1}\|$, $b=\|B^0\|$, and
$a_0=1-f_*\|w\|_\infty$. The source uses
$$
a_0>0,\qquad 2f_*m<1,\qquad
\theta=\frac{f_*b}{2a_0}<\frac14.
$$
The Maxwell cancellation makes $DB^0$ bounded; in three dimensions this gives a Hilbert–Schmidt
seed because the pair denominator contributes enough inverse powers of $\omega_i+\omega_j$.
The Riccati map is a contraction on a fixed operator-norm ball and its $q$-derivative is
controlled by the inverse linearization.

Expanding at fixed cutoff in $f$, with $X_{0,K}=\mathscr L_D^{-1}B_K^0$, gives
$$
e_K(f)=-f^2J_K+f^3C_{3,K}+O_K(f^4),
$$
$$
J_K=\tfrac12\langle B_K^0,X_{0,K}\rangle_{\rm HS},\qquad
C_{3,K}=\tfrac12\langle X_{0,K},\mathscr L_{M_K^0}X_{0,K}\rangle_{\rm HS}.
$$
For a strictly positive aperture $M^0\ge w_{\min}D$ in form sense,
$C_{3,K}\ge w_{\min}J_K$. The chronological contact estimate makes $J_K$ grow logarithmically,
so a quadratic/stiffness-only counterterm cannot remove the odd cubic part. The full
$q\mapsto e_K(q)$ subtraction in (1) is the candidate minimal calibration for this model.

## Candidate convergence argument

1. The contraction estimates give uniform Hilbert–Schmidt convergence of $X_K$ and
   $\partial_qX_K$. The associated symplectic squeeze $\mathcal S_K$, its implementer
   $U_K(q)$, and the positive one-particle block $E_K(q)$ converge in the corresponding energy
   norms.
2. In the dressed representation, the clock derivative is covariant:
   $$
   \nabla_{q,K}=\partial_q+\mathcal A_K(q),\qquad
   \mathcal A_K=U_K^\dagger\partial_qU_K.
   $$
   Hilbert–Schmidt estimates on the squeeze and its derivative give uniform number-relative
   bounds on $\mathcal A_K$, and convergence on bounded particle-number sectors.
3. The closed nonnegative forms are
   $$
   \mathfrak h_K[\phi]=\frac{\|\nabla_{q,K}\phi\|^2}{2M_{\rm eff}}+
   \int_I\langle\phi(q),d\Gamma(E_K(q))\phi(q)\rangle\,dq+
   \int_I V_{\rm phys}(q)\|\phi(q)\|^2dq.
   \tag{3}
   $$
   A finite-particle/mode core gives the recovery sequence; lower semicontinuity follows from the
   strong convergence of the dressed forms and the uniform field-energy bound. This yields strong
   resolvent convergence.
4. The source then uses finite free-energy projections, the uniform number-relative connection
   bound, and Rellich compactness on the finite clock interval to obtain collective compactness of
   resolvents. Together with self-adjointness and strong convergence this is the claimed
   norm-resolvent convergence. Strong fixed-time dynamics follow from the spectral theorem; a
   bounded drive follows from a finite-interval interaction-picture Dyson expansion, and fixed-input
   trace-norm channel convergence follows by density.

The last compactness implication is the main proof obligation for independent review in the
proposed Commons problem: the uniformity must be stated in the continuum domains, not inferred only
from finite-cutoff numerics. The proposed polynomial-counterterm question is separate from
optimizing or removing the small-gain hypotheses.

## Finite replay (not a continuum proof)

At $f_*=0.06$, the source replay finds $m<3.92439$, $b<4.56702$, Neumann parameter
$0.4709267$, and Riccati parameter $0.1391648$. At time $0.75$, the signed clock contrast is
$6.3468876\times10^{-6}$ at a 25-point clock grid, and $6.3799036\times10^{-6}$ at 39 points;
the zero-coupling orientation control is below $10^{-14}$, and the maximum energy drift is
$2.19\times10^{-13}$. The independent overlap metric at cutoff 2 is
$1.86607819\times10^{-6}$, agreeing with the tangent value $1.86607809\times10^{-6}$ at step
0.05. These numbers are finite discretization observations only.

## Scope boundary

Nothing here proves a nonlinear Einstein–Maxwell or interacting-QED continuum. The source is a fixed
spatial torus, linearized reciprocal coupling, finite clock interval, bounded drive, and explicitly
calibrated static vacuum. Removing the field gap, small-gain bounds, positivity of the aperture, or
finite interval changes the problem.
