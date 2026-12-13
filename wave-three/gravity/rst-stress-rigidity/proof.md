# Full-stress collar rigidity for the RST ordinary current

This note is the proof companion for the PC-5 follow-up comment. It is a
separate smooth-collar result. The existing sharp-seam obstruction studies a
discontinuous affine reparametrization and its Weyl norm discontinuity. Here
the collar is smooth and the conclusion comes from the full measured stress
profile, positive translated energy, and local Weyl tests.

## Statement

Let \(N=240\), \(K=N/(12\pi)\), and write the outgoing ordinary-current flux
as \(\langle\mathcal T(u)\rangle=K\tau(u)\). Assume a state is globally normal in
the original affine current Fock representation, has finite affine energy, and
has integrable mean flux with the physical normalization
\(\int_{\mathbb R}\tau(u)\,du=\langle H\rangle/K\). Let \(-\xi\) be a smooth
candidate log ray slope with bounded \(\xi\), finite limits at both ends,
\(\xi'\in L^2(\mathbb R)\), decaying derivative, and integrable
\(\tau_\xi\). Set

\[
r'(u)=e^{-\xi(u)}, \qquad
\tau_\xi(u)=\frac14(\xi'(u)^2+2\xi''(u)),
\]

\[
E_r=K\int_{\mathbb R}e^{\xi(u)}[\tau(u)-\tau_\xi(u)]\,du.
\tag{1}
\]

Then \(E_r\ge0\). For every finite reference \(A\) and collected current
algebras \(L_a\subset L_b\),

\[
0\le I(A:L_b)-I(A:L_a)
\le 2\pi[r(b)-r(a)]E_r.
\tag{2}
\]

If \(E_r=0\), every finite family of compactly supported current Weyl records
has the corresponding pulled-back vacuum expectation, even conditionally on
bounded operators of \(A\). The local current state is therefore a product with
the adapted vacuum on those algebras.

## Positive-form proof

Put \(g=e^{\xi/2}\) and replace it outside a growing compact interval by a
smooth positive \(g_R\) that is one at both ends. The ordinary-current
translated Hamiltonian has mean

\[
\langle H_{g_R}\rangle
=K\int(g_R'^2+g_R^2\tau_\xi)\,du
+K\int g_R^2(\tau-\tau_\xi)\,du.
\tag{3}
\]

Integration by parts turns the first term into
\(K\int(g_R'-\xi'g_R/2)^2du\), up to transition terms. The transitions can be
widened so their extra cost tends to zero because \(g\) is bounded and
\(\xi'\in L^2\). Dominated convergence gives
\(\langle H_{g_R}\rangle\to E_r\), proving positivity. Each finite clock has
unit asymptotic slope, so the ordinary half-line modular-energy inequality
applies before taking \(R\to\infty\), which gives (2).

For the zero case, let \(W(h)\) be a compact current Weyl operator with
one-particle profile \(\zeta_h\). A vector-purification annihilation bound,
valid for a bounded reference operator \(C\), is

\[
\left|\rho'(CW(h))-\rho'(C)\omega_{\rm vac}(W(h))\right|
\le2\|C\|\,\|k^{-1/2}\zeta_h\|\sqrt{E'}.
\tag{4}
\]

Apply this in each finite clock and take the limit. Products of Weyl tests and
normality on local von Neumann algebras give the conditional product result.

## Benchmark representation qualification

For the benchmark collar, \(r'\) approaches \(1\) at past infinity and
\(e^{-4M}\) at future infinity. In a compactified circle coordinate the
asymptotic slopes are consequently \(1\) and \(e^{4M}\). The limiting map is
bi-Lipschitz but has a derivative jump. Its positive/negative-frequency mixing
has a nonzero \(1/n\) band, so the Shale sum diverges. The pulled-back vacuum is
locally normal but cannot be a globally normal state in the original affine
Fock representation.

## Independent moment-matched profiles

Take smooth positive collars with opposite bump signs. Each solves the same
total-mass and Kruskal-moment equations. If \(\xi\) is the positive-bump
profile and \(\widetilde\xi\) the negative-bump profile, their relative adapted
energy is the exact square

\[
\frac{E_r}{K}=\frac14\int e^\xi(\widetilde\xi'-\xi')^2du.
\tag{5}
\]

The self-contained replay checks (5) against the signed kinetic and improvement
terms at \(\delta=109^{-d}\). At depth six the opposite-profile information
budget is \(4.770138905264032\times10^{-11}\) nats and its ratio to the Bondi
half-width is \(80.00000486745274\), tending to
\(79.99999999999899\). The matched profile has adapted energy zero by
construction. The square-identity residual is at machine precision. These
numbers compare supplied profiles; they do not establish an achievable diary
rate.
