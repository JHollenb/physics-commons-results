# A spin-two edge in the stress tensor forces a mass gap

## Abstract

Consider a bosonic Wightman quantum field theory in four spacetime dimensions with a unique vacuum and a symmetric, conserved stress tensor $T_{\mu\nu}$ that generates time translations through its Ward identity. Suppose the spin-two part of the Källén–Lehmann spectral measure of $T$ starts at mass $\Delta_2>0$. We prove that the Hamiltonian then has no spectrum in $(0,c_*\Delta_2)$, where $c_*=a_*/(2\pi)=0.2528467720680\ldots$ and $a_*$ is the unique positive solution of $a=2\int_0^\infty t\,dt/(\sqrt{a^2+t^2}\,(e^t-1))$. In particular the mass gap is at least $\Delta_2/4$. No assumption is made about the scalar part of $T$, about massless contributions, or about which states $T$ can create. The free massive scalar field satisfies all hypotheses with ratio gap$/\Delta_2=1/2$, so the optimal constant lies in $[c_*,1/2]$; we conjecture that it is $1/2$. We also record an elementary conditional statement for lattice approximations: a uniform transfer-matrix contraction $q<1$ over a fixed physical time $\tau$ gives a gap of at least $-\ln q/\tau$ in the limit.

## Problem

A mass gap is a statement about all states of a theory. A spectral edge in one two-point function, such as the stress-tensor correlator, is a statement about the states that one field creates from the vacuum. The second does not imply the first in general: a field can be blind to light states. The question addressed here is whether the stress tensor is special. Because $T$ generates translations, the energy of every state is expressible through $T$, so one may hope that a gap in part of the spectral measure of $T$ forces a gap in the full Hamiltonian. We prove such a statement with an explicit constant, assuming only the Wightman axioms, a unique vacuum, a conserved symmetric $T$ with its Ward identity, and a gap in the spin-two channel of $T$.

## Main result

Throughout, $\eta=\operatorname{diag}(1,-1,-1,-1)$, $V_+=\{p:p^0>|\mathbf p|\}$, $\overline V_+$ is its closure, and $u=p^2=p_\mu p^\mu$.

**Hypotheses.**

- **(W1)** A Wightman theory of finitely many hermitian bosonic tensor fields on $\mathbb R^4$ [SW64]: tempered operator-valued distributions on a dense invariant domain, a unitary representation $U$ of the Poincaré group under which the fields are covariant, the spectral condition (the joint spectrum of the energy-momentum $P^\mu$ lies in $\overline V_+$), locality, and cyclicity of the vacuum $\Omega$. Write $H=P^0$.
- **(W2)** The translation-invariant vectors are exactly $\mathbb C\Omega$.
- **(T1)** One of the fields is a symmetric tensor $T_{\mu\nu}$ with $\partial^\mu T_{\mu\nu}=0$.
- **(T2) Ward identity.** There is a constant $\kappa\neq0$ such that the Euclidean identity (2) below holds for every word $F$, every $s>2$, and every $\chi\in C_c^\infty(\mathbb R^4)$ with $\chi=1$ near the support of $F_+$ and $\chi=0$ near the support of $F_-$.
- **(Δ₂)** The spin-two spectral measure $\sigma_2$ of $T$ (defined in Lemma 1) vanishes on $\{p\in V_+:p^2<\Delta_2^2\}$, for some $\Delta_2>0$.

**Theorem 1.** Under (W1), (W2), (T1), (T2) and (Δ₂),

$$\operatorname{spec}(H)\cap(0,c_*\Delta_2)=\emptyset,\qquad c_*=\frac{a_*}{2\pi}=0.25284677206803\ldots,$$

where $a_*=1.58868312322565\ldots$ is the unique solution in $(0,\infty)$ of

$$a=2\int_0^\infty\frac{t\,dt}{\sqrt{a^2+t^2}\,(e^t-1)} .\tag{1}$$

Moreover $a_*>11/7>\pi/2$, so $c_*>1/4$.

**Proposition 2 (lattice contraction at fixed physical time).** Let $\mathcal H_k$ be Hilbert spaces with vectors $\Omega_k$ and self-adjoint operators $0\le T_k\le1$ with $T_k\Omega_k=\Omega_k$, and let $a_k\downarrow0$. Let $\mathcal H$ be a Hilbert space with a vector $\Omega$ and a self-adjoint $H\ge0$ with $H\Omega=0$. Suppose there is a family $\mathcal W$ of indices $F$ with vectors $\psi^k_F\in\mathcal H_k$, $\psi_F\in\mathcal H$, all orthogonal to the respective $\Omega_k$, $\Omega$, such that $\{\psi_F\}$ is total in $\Omega^\perp$ and $\langle\psi^k_F,T_k^{n_k}\psi^k_F\rangle\to\langle\psi_F,e^{-tH}\psi_F\rangle$ whenever $n_ka_k\to t>0$. If for some $\tau>0$ and $q<1$, $\lVert T_k^{\lceil\tau/a_k\rceil}|_{\Omega_k^\perp}\rVert\le q$ for all $k$, then $\ker H=\mathbb C\Omega$ and $\operatorname{spec}(H)\cap(0,-\ln q/\tau)=\emptyset$.

**Conjecture 3.** Under the hypotheses of Theorem 1 the optimal constant is $1/2$: $\operatorname{spec}(H)\cap(0,\Delta_2/2)=\emptyset$.

## Setup and notation

**Euclidean side.** Points of $\mathbb R^4$ are $y=(y_0,\mathbf x)$ with Euclidean time $y_0$. Let $\Theta(y_0,\mathbf x)=(-y_0,\mathbf x)$ and $\tau_s(y_0,\mathbf x)=(y_0+s,\mathbf x)$. The Schwinger functions $S$ of the theory are the Wightman functions analytically continued to Euclidean points.

**Standard inputs.** We use the following facts about Wightman theories without reproving them.

- **(I1)** [OS73; SW64, Ch. 3] The Schwinger functions are real-analytic, symmetric under permutations (the fields are bosonic) and covariant under Euclidean motions on the set of non-coincident configurations. For real test functions $g,g'$ supported in compact subsets of the time-ordered positive-time region $\{0<y_{1,0}<\dots<y_{n,0}\}$ there are vectors $\psi_g\in\mathcal H$ with $S(\Theta g\otimes\tau_sg')=\langle\psi_g,e^{-sH}\psi_{g'}\rangle$ for $s\ge0$, and these vectors are total in $\mathcal H$.
- **(I2)** [OS73; SW64, Chs. 2–3] Laplace representation with spectral support, stated precisely before Lemma 7. Only the Laplace representation of Schwinger functions at time-ordered points, fact (b) there, is cited; the rest of (I2) is derived there.
- **(I3)** [RS75, Thm. IX.33] Every Lorentz-invariant Radon measure on $V_+$ has the form $\int_{(0,\infty)}d\varrho(u)\,\Omega_u$, where $\Omega_u=d^3\mathbf p/(2\sqrt{u+|\mathbf p|^2})$ is the invariant measure on the hyperboloid $\{p^2=u,p^0>0\}$. Every Lorentz-invariant Radon measure on the punctured null cone $C_0=\{p^2=0,p^0>0\}$ is a multiple of $d^3\mathbf p/|\mathbf p|$.

**Words.** A word $F$ is a real test function, attached to an ordered list of field components, supported in a compact subset of the time-ordered positive-time region, with time support in $(0,b)$ and spatial support in $\{|\mathbf x|<b\}$. Let $F^c$ denote $F$ minus its vacuum expectation, so $\psi_{F^c}=\psi_F-\langle\Omega,\psi_F\rangle\Omega\perp\Omega$. For $s>0$ put $F_+=\tau_{s/2}F$ and $F_-=\Theta F_+$. Then $C_F(s):=S(F^c_-\otimes F^c_+)=\langle\psi_{F^c},e^{-sH}\psi_{F^c}\rangle$. Let $\mu_F$ be the spectral measure of $H$ for $\psi_{F^c}$. By (W2), $\mu_F(\{0\})=0$. Put

$$Q_F(s)=-C_F'(s)=\int_{(0,\infty)}E\,e^{-sE}\,d\mu_F(E),\qquad m_F=\inf\operatorname{supp}\mu_F .$$

Then $s^{-1}\ln Q_F(s)\to-m_F$ as $s\to\infty$ (or $Q_F\equiv0$ and $m_F=\infty$).

**Insertions.** For a field component $A$ and a point $y$ off the supports of $F_\pm$, put $f_{A,s}(y)=S(F_-^c,A(y),F_+^c)$ and $f^c_{A,s}(y)=f_{A,s}(y)-\langle A\rangle C_F(s)$, where $\langle A\rangle$ is the vacuum expectation of $A$. Fix $\eta\in C_c^\infty((-1,1))$ with $\eta\ge0$ and $\int\eta=1$, and put $f_{A,s}(\eta,\mathbf x)=\int\eta(y_0)f_{A,s}(y_0,\mathbf x)\,dy_0$. We take $s\ge4+2b$ throughout, so the slab $|y_0|<1$ is at distance at least $s/2-1$ from the supports of $F_\pm$.

**Ward identity (T2).** With Euclidean components $T_{\mu\nu}$,

$$Q_F(s)=\kappa\sum_{\mu=0}^3\int_{\mathbb R^4}\partial_\mu\chi(y)\,f_{T_{\mu0},s}(y)\,dy .\tag{2}$$

This is the integrated form of the local Ward identity $\partial_\mu\langle T_{\mu\nu}(y)\cdots\rangle=-\sum_j\delta(y-y_j)\partial^{(j)}_\nu\langle\cdots\rangle$ (plus contact terms supported at the $y_j$, which do not contribute because $\partial\chi$ vanishes near the words), applied to the time translation of $F_+$; the constant $\kappa$ absorbs sign and normalization conventions. Since $\chi$ has compact support, $\int\partial_\mu\chi=0$, so (2) also holds with $f$ replaced by $f^c$.

**The tensor $K$.** In Minkowski components, with $\Theta_T=\eta^{\mu\nu}T_{\mu\nu}$, put

$$K_{\alpha\beta\gamma}=\partial_\alpha T_{\beta\gamma}-\partial_\beta T_{\alpha\gamma}-\tfrac13\bigl(\eta_{\beta\gamma}\partial_\alpha-\eta_{\alpha\gamma}\partial_\beta\bigr)\Theta_T .$$

Its Euclidean components are obtained by Wick rotation, which replaces $\eta$ by $\delta$ and each component by a multiple $\pm1$ or $\pm i$ of a Minkowski component. In Euclidean components, with $\Theta_T=\sum_\mu T_{\mu\mu}$ and the Euclidean conservation law $\sum_\mu\partial_\mu T_{\mu\nu}=0$,

$$K_{i00}=\partial_iT_{00}+\sum_j\partial_jT_{ji}-\tfrac13\partial_i\Theta_T .\tag{3}$$

**Spectral measures.** For a tuple of field components $A_1,\dots,A_r$, the two-point functions define a positive-matrix-valued tempered measure $dM_{ab}(p)$ on $\overline V_+$ with $\langle A_a(f)\Omega,A_b(g)\Omega\rangle=\int\overline{\hat f(p)}\hat g(p)\,dM_{ab}(p)$. The spectral support of a field is the support of its spectral measure. Let $\Sigma$ be the joint spectrum of $P$ on $\Omega^\perp$ and $m=\inf\operatorname{spec}(H|_{\Omega^\perp})$.

## Proof

### Lemma 0 (kinematics)

$\Sigma\subset\{p\in\overline V_+:p^2\ge m^2\}$, and for $p_L,p_R\in\Sigma$ with $\mathbf q=\mathbf p_L-\mathbf p_R$,

$$p_L^0+p_R^0\ \ge\ 2g_m(\mathbf q),\qquad g_m(\mathbf q)=\sqrt{m^2+|\mathbf q|^2/4} .$$

*Proof.* $\Omega^\perp$ is invariant under $U$, so $\Sigma$ is Lorentz invariant, and $\operatorname{spec}(H|_{\Omega^\perp})$ is the closure of $\{p^0:p\in\Sigma\}$. If $p\in\Sigma$ had $p^2<m^2$, a boost (to the rest frame if $p$ is timelike, a large boost along $-\mathbf p$ if $p$ is null) would give a point of $\Sigma$ with energy below $m$. For the inequality, $g(\mathbf p)=\sqrt{m^2+|\mathbf p|^2}$ is even and convex, so $p_L^0+p_R^0\ge g(\mathbf p_L)+g(-\mathbf p_R)\ge2g(\mathbf q/2)$. ∎

### Lemma 1 (structure of the spectral measure of $T$)

Let $dM$ be the spectral measure of the ten components of $T$, $\nu$ its trace in a fixed frame, and $M=m(p)\,\nu$ with $m(p)\ge0$. Then:

1. (conservation) $p^\mu m(p)_{\mu\nu,B}=0$ for $\nu$-almost every $p$ and all $B$;
2. (timelike part) for $\nu$-a.e. $p\in V_+$, $m(p)=\rho_0(p)\,\pi\otimes\pi+\rho_2(p)\,\Pi_2(p)$ with $\rho_0,\rho_2\ge0$, where $\pi_{\mu\nu}=\eta_{\mu\nu}-p_\mu p_\nu/p^2$ and $\Pi_2(p)$ is the Lorentz-covariant positive form which, in the rest frame of $p$, is the orthogonal projection onto traceless symmetric spatial tensors;
3. (null part) for $\nu$-a.e. $p\in C_0$, $m(p)=\sigma(p)\,p\otimes p$ with $\sigma\ge0$;
4. (zero) $M(\{0\})$ is the vacuum contribution $\langle T_A\rangle\langle T_B\rangle$.

The measures $\rho_0\nu|_{V_+}$, $\sigma_2:=\rho_2\nu|_{V_+}$ and $\sigma\nu|_{C_0}$ are Lorentz invariant. $\sigma_2$ is the spin-two spectral measure of hypothesis (Δ₂).

*Proof.* (1) $T_{\mu\nu}(\partial^\mu f)=0$ gives $p^\mu\,dM_{\mu\nu,B}=0$. (4) By (W2) the spectral projection of $P$ at $0$ is the projection onto $\mathbb C\Omega$.

Covariance: $U(\Lambda)T_A(f)\Omega=D(\Lambda)_A{}^{A'}T_{A'}(f\circ\Lambda^{-1})\Omega$ with $D$ the real tensor representation, so $M(\Lambda B)=D(\Lambda)M(B)D(\Lambda)^{\mathsf T}$ for Borel $B$. Hence the measure class of $\nu$ is invariant, and for each $\Lambda$ there is $c_\Lambda>0$ with $m(\Lambda p)\,c_\Lambda(p)=D(\Lambda)m(p)D(\Lambda)^{\mathsf T}$ for $\nu$-a.e. $p$. The set of pairs $(p,\Lambda)$ where $m(\Lambda p)$ is not a positive multiple of $D(\Lambda)m(p)D(\Lambda)^{\mathsf T}$ is Borel, and each $\Lambda$-section is $\nu$-null. By Fubini (Haar measure on the Lorentz group), for $\nu$-a.e. $p$ the set $G_p$ of good $\Lambda$ has full Haar measure. Fix such a $p$ with $m(p)\neq0$ and an element $h$ of its little group. Since the Lorentz group is unimodular, $G_p\cap G_ph^{-1}$ has full measure, so it contains some $\Lambda$. Then $D(\Lambda)m(p)D(\Lambda)^{\mathsf T}$ and $D(\Lambda h)m(p)D(\Lambda h)^{\mathsf T}$ are both positive multiples of $m(\Lambda p)$, so $D(h)m(p)D(h)^{\mathsf T}=\lambda(h)m(p)$ with $\lambda(h)>0$. The map $\lambda$ is a continuous homomorphism of the little group into $(0,\infty)$.

(2) For timelike $p$ the little group is $SO(3)$, which is compact, so $\lambda\equiv1$. In the rest frame, by (1), the range of $m(p)$ lies in the symmetric spatial tensors, which split under $SO(3)$ into the inequivalent irreducible pieces of spin $0$ (multiples of $\delta_{ij}$) and spin $2$ (traceless). An $SO(3)$-invariant positive form on this space is, by Schur's lemma, $\rho_0P_0+\rho_2P_2$. The spin-zero tensor $\delta_{ij}$ in the rest frame is $-\pi_{\mu\nu}$, so $P_0\propto\pi\otimes\pi$.

(3) For $p\in C_0$ the little group is generated by rotations about $\mathbf p$, which are compact, and the null rotations $N_{\mathbf b}$, $\mathbf b\in\mathbb R^2$. Since $\lambda$ is a homomorphism into an abelian group, $\lambda(RN_{\mathbf b}R^{-1})=\lambda(N_{\mathbf b})$, and $RN_{\mathbf b}R^{-1}=N_{R\mathbf b}$. So $\lambda(N_{\mathbf b})=e^{\ell\cdot\mathbf b}$ with $\ell$ rotation-invariant, hence $\ell=0$, and $\lambda\equiv1$. Let $A=m(p)=BB^*$ with $B$ injective. From $D A D^{\mathsf T}=A$ with $D=D(N_{\mathbf b})$ we get $DB=BV$ with $V$ unitary, so $D$ preserves $\operatorname{ran}A$ and acts there as a matrix similar to a unitary. But $D$ is unipotent, so it acts as the identity on $\operatorname{ran}A$. Take a basis $p,n,e_1,e_2$ with $p\cdot n=1$, $p\cdot e_i=n\cdot e_i=0$. By (1), elements of $\operatorname{ran}A$ have the form $\alpha\,p\otimes p+\beta_i(p\otimes e_i+e_i\otimes p)+\gamma_{ij}e_i\otimes e_j$. Under $N_{\mathbf b}$, $e_i\mapsto e_i+b_ip$, and this tensor becomes $(\alpha+2\beta\cdot\mathbf b+\mathbf b^{\mathsf T}\gamma\mathbf b)p\otimes p+(\beta+\gamma\mathbf b)_i(p\otimes e_i+e_i\otimes p)+\gamma_{ij}e_i\otimes e_j$. Invariance for all $\mathbf b$ forces $\gamma=0$ and then $\beta=0$.

Invariance of the three measures: $\pi\otimes\pi$, $\Pi_2$ and $p\otimes p$ transform covariantly, so the coefficient measures do not depend on the frame. ∎

### Lemma 2 ($K$ sees only spin two)

Every component of $K$, and every complex linear combination of components, has spectral support in $\{p:p^2\ge\Delta_2^2\}$. In particular $\langle K\rangle=0$, and for every $\epsilon>0$ the vector $e^{-\epsilon H}$ applied to (a time-smeared) $K$ at a point satisfies $H\ge\Delta_2$ on its spectral support.

*Proof.* The spectral measure of $K$ is $L(p)\,dM(p)\,L(p)^*$, where $L(p)$ is the linear map, of degree one in $p$, taking a $T$-amplitude $t_{\beta\gamma}$ to $p_\alpha t_{\beta\gamma}-p_\beta t_{\alpha\gamma}-\tfrac13(\eta_{\beta\gamma}p_\alpha-\eta_{\alpha\gamma}p_\beta)\eta^{\mu\nu}t_{\mu\nu}$ (up to a factor $-i$). For the scalar amplitude $t=p\otimes p-u\eta$, which is $-u\pi$, we get $p_\alpha t_{\beta\gamma}-p_\beta t_{\alpha\gamma}=-u(p_\alpha\eta_{\beta\gamma}-p_\beta\eta_{\alpha\gamma})$ and $\eta^{\mu\nu}t_{\mu\nu}=-3u$, so $L(p)t=0$. For the null amplitude $t=p\otimes p$ with $p^2=0$, the antisymmetrized part vanishes and the trace is $p^2=0$, so $L(p)t=0$. And $L(0)=0$. By Lemma 1 the only remaining part is $\rho_2\nu$, supported in $p^2\ge\Delta_2^2$ by (Δ₂). On that set $p^0\ge\sqrt{\Delta_2^2+|\mathbf p|^2}\ge\Delta_2$. ∎

### Lemma 3 (the centered stress-tensor vector decays like $L^{-3}$)

Let $\Phi=e^{-\epsilon H}T_A(0)\Omega-\langle T_A\rangle\Omega$ (the heat-damped point field; its norm is $\int e^{-2\epsilon p^0}dM_{AA}<\infty$). Then $\lVert e^{-LH}\Phi\rVert=O(L^{-3})$ as $L\to\infty$.

*Proof.* By Lemma 1, $\lVert e^{-LH}\Phi\rVert^2\le\int_{p\neq0}e^{-2Lp^0}dM_{AA}$, which we split into four parts.

*Spin-two part.* On the support of $\sigma_2$, $p^0\ge\Delta_2$, so this part is $O(e^{-L\Delta_2})$ by temperedness.

*Null part.* By (I3), $\sigma\nu=c\,d^3\mathbf p/|\mathbf p|$, and the entries of $p\otimes p\otimes p\otimes p$ are at most $|\mathbf p|^4$. This part is at most $c\int e^{-2L|\mathbf p|}|\mathbf p|^3d^3\mathbf p=O(L^{-6})$.

*Scalar part with $u\le1$.* By (I3), $\rho_0\nu=\int d\varrho_0(u)\Omega_u$. First, $\int_{(0,1]}u^{-2}d\varrho_0<\infty$. Indeed choose $f$ with $\hat f\ge1$ on $A=\{|p^0|\le3,|\mathbf p|\le2,|p_1|\ge1\}$. Then $\infty>\lVert T_{11}(f)\Omega\rVert^2\ge\int_A\rho_0|\pi_{11}|^2d\nu$, and $|\pi_{11}|=1+p_1^2/u\ge1/u$ on $A$. For $u\le1$, $\Omega_u(A)\ge c>0$ uniformly, which gives the claim. Second, the entries of $\pi\otimes\pi$ are bounded by $(1+E^2/u)^2\le4E^4/u^2$, where $E=p^0=\sqrt{u+r^2}$ and $r=|\mathbf p|$. Using $2E\ge\sqrt u+r$ and $E^3\le4(u^{3/2}+r^3)$,

$$\int e^{-2LE}E^4\,\frac{d^3\mathbf p}{2E}\le C\,e^{-L\sqrt u}\int_0^\infty(u^{3/2}+r^3)e^{-Lr}r^2\,dr\le C'L^{-6}\bigl(1+\sup_{x>0}x^3e^{-x}\bigr),$$

uniformly in $u\le1$. Integrating against $u^{-2}d\varrho_0$ gives $O(L^{-6})$.

*Scalar part with $u>1$.* This is $O(e^{-L})$ by temperedness. ∎

### Lemma 4 (positivity for non-ordered positive-time configurations)

Let $g,g'$ be real $L^1$ functions supported in a compact set $\mathcal K$ of non-coincident configurations with all times positive (not necessarily time-ordered). Then $Q(g,g'):=S(\Theta g\otimes g')$ is well defined. There are vectors $\psi_g,\psi_{g'}\in\mathcal H$ with $Q(g,\tau_sg')=\langle\psi_g,e^{-sH}\psi_{g'}\rangle$ for $s\ge0$, and in particular

$$|Q(g,\tau_sg')|\le Q(g,g)^{1/2}Q(g',g')^{1/2} .$$

*Proof.* Split $g$ by the indicator functions of the time orderings of its arguments; ties have measure zero. By permutation symmetry (I1), each piece may be relabeled so that its arguments are time-ordered, with support in a fixed compact neighbourhood $\mathcal K'$ of $\mathcal K$ that is still non-coincident and at positive times. Approximate each piece in $L^1$ by smooth functions supported in $\mathcal K'$ and in the open ordered region, and do the same for $g'$. For these, (I1) gives the identity with vectors $\psi_{g_k}$. For fixed $s$, $S$ is continuous, hence bounded, on the compact non-coincident set $\Theta\mathcal K'\times\tau_s\mathcal K'$ (one group has negative times, the other positive). So $Q(\cdot,\tau_s\,\cdot)$ is jointly continuous in $L^1$ on functions supported in $\mathcal K'$. In particular $\lVert\psi_{g_k}-\psi_{g_l}\rVert^2=Q(g_k-g_l,g_k-g_l)\le\sup|S|\,\lVert g_k-g_l\rVert_{L^1}^2$, so $\psi_{g_k}$ converges to a vector $\psi_g$, and the identity passes to the limit. Cauchy–Schwarz and $\lVert e^{-sH}\rVert\le1$ give the inequality. ∎

The same approximation, applied to a point insertion mollified at shrinking radius, shows that $S(\Theta g\otimes A(L e_0))=\langle\psi_g,e^{-(L-\epsilon)H}e^{-\epsilon H}A(0)\Omega\rangle$ for a point field $A$ at Euclidean time $L>0$, by dominated convergence in the spectral representation.

### Lemma 5 (stress-tensor insertions far away)

For fixed $s$, $\sup_{|y|=r}|f^c_{T_{\mu\nu},s}(y)|=o(r^{-3})$ as $r\to\infty$.

*Proof.* Fix a unit vector $e\in\mathbb R^4$ and let $R_e$ be a rotation taking $e$ to the time axis. By Euclidean covariance, $f^c_{T,s}(re)$ is a linear combination of the functions $S(R_e\{F^c_-,F^c_+\},T_{A}(re_0))$. The rotated pair $R_e\{F_-,F_+\}$ lies in the ball of radius $\beta=s+2b$. After translating by $-(\beta+1)e_0$ it lies at times in $[-2\beta-1,-1]$, so it is $\Theta G_e$ for a compact positive-time non-coincident configuration $G_e$, and the insertion is at time $L=r-\beta-1$. By Lemma 4,

$$f^c_{T,s}(re)=\langle\psi_{G_e,\perp},e^{-(L-\epsilon)H}\Phi\rangle$$

with $\psi_{G_e,\perp}=\psi_{G_e}-\langle\Omega,\psi_{G_e}\rangle\Omega$ and $\Phi$ as in Lemma 3 (the vacuum parts cancel because of the centering in $f^c$). Split $\psi_{G_e,\perp}$ at energy $\vartheta/L$. The low part has norm $\delta_e(\vartheta/L):=\lVert E_H((0,\vartheta/L])\psi_{G_e,\perp}\rVert$, which tends to $0$ as $L\to\infty$ because $\psi_{G_e,\perp}$ has no component in $\ker H=\mathbb C\Omega$. The map $e\mapsto\psi_{G_e}$ is norm-continuous (by the $L^1$ continuity in Lemma 4), so by compactness of the sphere the convergence is uniform in $e$. The high part contributes at most $e^{-\vartheta/3}\lVert\psi_{G_e}\rVert\,\lVert e^{-(L/3)H}\Phi\rVert$ for large $L$. With Lemma 3,

$$\sup_e|f^c_{T,s}(re)|\le C\bigl(\sup_e\delta_e(\vartheta/L)+e^{-\vartheta/3}\bigr)L^{-3},$$

and letting $L\to\infty$, then $\vartheta\to\infty$, gives $o(r^{-3})$. ∎

### Lemma 6 ($K$ insertions decay at rate $\Delta_2$, uniformly in $s$)

There are $A_F,c_F$, independent of $s$, such that for $\max_i|x_i|\ge c_F+1$ and every $s\ge4+2b$,

$$|f_{K_{\alpha\beta\gamma},s}(\eta,\mathbf x)|\le A_F\,e^{-\Delta_2\max_i|x_i|} .$$

*Proof.* Suppose $|x_1|=\max_i|x_i|$ and $x_1>0$ (other cases are symmetric). Let $c_F=b+1$ and let $\Theta_1$ be the reflection in the hyperplane $x_1=c_F$. Rotate the $x_1$ axis into the time axis, so that this hyperplane becomes $y_0=0$. The configuration $\{F_-,F_+\}$ lies in $x_1<c_F$, so it equals $\Theta_1G^{(s)}$ for a positive-time, non-coincident configuration $G^{(s)}=\Theta_1\{F_-,F_+\}$. The insertion, smeared by $\eta$ in the old time direction (now a spatial direction), sits at new time $x_1-c_F\ge1$. By Lemma 4 and its point-insertion remark,

$$f_{K,s}(\eta,\mathbf x)=\langle\psi_{G^{(s)}},e^{-(x_1-c_F-\epsilon)H}\Phi_K\rangle,$$

where $\Phi_K$ is the heat-damped, $\eta$-smeared $K$ vector of Lemma 2. Since $\langle K\rangle=0$ and $H\ge\Delta_2$ on its spectral support, $|f_{K,s}(\eta,\mathbf x)|\le\lVert\psi_{G^{(s)}}\rVert\,\lVert\Phi_K\rVert\,e^{-\Delta_2(x_1-c_F-\epsilon)}$.

It remains to bound $\lVert\psi_{G^{(s)}}\rVert$ uniformly in $s$. We have $\lVert\psi_{G^{(s)}}\rVert^2=S(\Theta_1G^{(s)}\otimes G^{(s)})=S(F_-,F_+,\Theta_1F_-,\Theta_1F_+)$. In the original time direction this configuration is $\Theta B_+\cup B_+$ with $B=\{F,\Theta_1F\}$ and $B_+=\tau_{s/2}B$, because $\Theta$, $\Theta_1$ and time translations commute appropriately. $B$ is a compact, positive-time, non-coincident configuration (the supports of $F$ and of its mirror image are separated by the hyperplane), but it is not time-ordered. By Lemma 4, $\lVert\psi_{G^{(s)}}\rVert^2=Q(B,\tau_sB)\le Q(B,B)$, which does not depend on $s$. ∎

### The Laplace representation

**(I2) stated.** Let $A$ be a component of $K$ or of $T$, and $a_s=s/2-2$. There is a tempered distribution $w=w_{F,A,\eta}$ on $\mathbb R^4\times\mathbb R^4$, independent of $s$ and $\mathbf x$, with support in $\Sigma\times\Sigma$, such that for $s\ge4+2b$ and $\mathbf x\in\mathbb R^3$,

$$f_{A,s}(\eta,\mathbf x)=w\Bigl(\chi(p_L,p_R)\,e^{-a_s(p_L^0+p_R^0)+i(\mathbf p_L-\mathbf p_R)\cdot\mathbf x}\Bigr)$$

for every smooth $\chi$ with bounded derivatives that equals $1$ on a neighbourhood of $\Sigma\times\Sigma$ and vanishes outside some bounded-distance neighbourhood of it. On such a set $|\mathbf p_L|\le p_L^0+c$ and $|\mathbf p_R|\le p_R^0+c$, so the argument of $w$ is a Schwartz function. Here $p_L$ and $p_R$ are the energy-momenta of the intermediate states between $F^c_-$ and the insertion and between the insertion and $F^c_+$.

**Derivation of (I2).** For field components $B_1,\dots,B_n$ let $\mathcal W$ be the Wightman distribution $\langle\Omega,B_1(x_1)\cdots B_n(x_n)\Omega\rangle$, written as a distribution in the differences $\xi_j=x_j-x_{j+1}$, and let $\widehat{\mathcal W}(p_1,\dots,p_{n-1})$ be its Fourier transform, normalized so that $p_j$ is the energy-momentum flowing between $B_j$ and $B_{j+1}$. We use two facts.

*(a) Support.* Smear the fields with Minkowski test functions $f_k$. The dependence on $\xi_j$ then comes from the translation $U(\xi_j)$ placed between the vectors $B_j(f_j)^*\cdots B_1(f_1)^*\Omega$ and $B_{j+1}(f_{j+1})\cdots B_n(f_n)\Omega$, so by the spectral theorem the $p_j$-dependence of $\widehat{\mathcal W}$ is the spectral measure of $P$ between these two vectors, and $\operatorname{supp}\widehat{\mathcal W}\subset\overline V_+^{\,n-1}$. If $1-P_\Omega$, with $P_\Omega=E_P(\{0\})$ the vacuum projection, is inserted between $B_j$ and $B_{j+1}$, the same argument puts the $p_j$-support in $\Sigma$, because $1-P_\Omega$ commutes with $U$ and projects onto $\Omega^\perp$.

*(b) Laplace representation* (cited: [SW64, Chs. 2–3; OS73]). At Euclidean points $y_k=(t_k,\mathbf x_k)$ with $t_1<\dots<t_n$ (earlier points to the left, as in (I1)),

$$S(B_1(y_1),\dots,B_n(y_n))=\widehat{\mathcal W}\Bigl(\chi\prod_{j=1}^{n-1}e^{-(t_{j+1}-t_j)p_j^0+i(\mathbf x_j-\mathbf x_{j+1})\cdot\mathbf p_j}\Bigr)$$

for any smooth $\chi$ with bounded derivatives that equals $1$ near $\overline V_+^{\,n-1}$ and vanishes outside a bounded-distance neighbourhood of it. This is the statement that the Schwinger functions are the Fourier–Laplace transforms of the Wightman distributions. The sign of the spatial exponent depends on the Fourier convention; we fix it so that the result below has the stated form.

Now take the configuration $(F^c_-,A(y),F^c_+)$. Centering the two words is the same as inserting $1-P_\Omega$ at the two gaps adjacent to the insertion: expanding $\langle\Omega,F_-(1-P_\Omega)A(1-P_\Omega)F_+\Omega\rangle$ gives exactly the four terms of $S(F^c_-,A,F^c_+)$. The subtracted terms are the parts of $\widehat{\mathcal W}$ carried by $p_L=0$ or $p_R=0$. There the Laplace factor of that gap equals $1$, so these parts reproduce the subtracted products of Schwinger functions. Hence (b) holds with $\widehat{\mathcal W}$ replaced by the centred distribution $\widehat{\mathcal W}^c$, whose $(p_L,p_R)$-support lies in $\Sigma\times\Sigma$ by (a). The points are time-ordered: those of $F_-$ at times in $(-s/2-b,-s/2)$, the insertion at $y_0\in(-1,1)$, those of $F_+$ at times in $(s/2,s/2+b)$. Let $\tau_-$ and $\tau_+$ be the times of the first point of $F$ in the two copies of $F$ that make up $F_-$ and $F_+$, so $\tau_\pm\in(0,b)$. The two gap times are $s/2+\tau_-+y_0=a_s+(2+\tau_-+y_0)$ and $s/2+\tau_+-y_0=a_s+(2+\tau_+-y_0)$. The spatial gap vectors are $\mathbf x_{\rm last}-\mathbf x$ and $\mathbf x-\mathbf x_{\rm first}$, where $\mathbf x_{\rm last}$ is the spatial position of the point of $F_-$ adjacent to the insertion and $\mathbf x_{\rm first}$ that of the point of $F_+$ adjacent to it. For $\Psi\in\mathcal S(\mathbb R^8)$ define

$$w(\Psi)=\int dF_-\,dF_+\,\eta(y_0)\,dy_0\ \widehat{\mathcal W}^c\Bigl(\chi\,\Psi(p_L,p_R)\,e^{-(2+\tau_-+y_0)p_L^0-(2+\tau_+-y_0)p_R^0+i\mathbf x_{\rm last}\cdot\mathbf p_L-i\mathbf x_{\rm first}\cdot\mathbf p_R}\prod_{\rm internal}e^{-\Delta t\,p^0+i\Delta\mathbf x\cdot\mathbf p}\Bigr),$$

where the product runs over the gaps inside $F_-$ and inside $F_+$, and $dF_\pm$ is integration against the test functions of the words, summed over their terms. Since $F$ has compact support in the open time-ordered region, every internal gap has $\Delta t\ge\delta_F>0$. On the support of $\chi$, every factor $e^{-c\,p^0+i\mathbf v\cdot\mathbf p}$ with $c\ge\min(\delta_F,1)$ and bounded $\mathbf v$ is a Schwartz function of its momentum, with seminorms bounded uniformly over the supports of the test functions. So the integrand is a continuous, compactly supported $\mathcal S$-valued function of the smearing variables, whose seminorms are bounded by seminorms of $\Psi$. Hence $w$ is a tempered distribution. It does not depend on $s$ or $\mathbf x$, and its support lies in $\Sigma\times\Sigma$. A continuous linear functional commutes with the integral of a continuous compactly supported $\mathcal S$-valued function. Using this, (b) gives $f_{A,s}(\eta,\mathbf x)=w\bigl(\chi\,e^{-a_s(p_L^0+p_R^0)+i(\mathbf p_L-\mathbf p_R)\cdot\mathbf x}\bigr)$. Admissible cutoffs $\chi$ give the same value, because they agree near the support of $w$.

**Lemma 7 (bounds from the representation).** Let $h_A(\mathbf q)=\int e^{-i\mathbf q\cdot\mathbf x}f_{A,s}(\eta,\mathbf x)\,d^3\mathbf x$. There is $N$ such that for every $\epsilon\in(0,1)$:

1. $|f_{A,s}(\eta,\mathbf x)|\le C(1+s)^N(1+|\mathbf x|)^N$;
2. for every $\phi\in C_c^\infty(\mathbb R^3)$, $|\langle\partial^\alpha h_A,\phi\rangle|\le C_{\epsilon,\alpha}(1+s)^{N+|\alpha|}\lVert\phi\rVert_{C^{N+|\alpha|}}\exp\bigl(-(1-\epsilon)(s-4)\min_{\mathbf q\in\operatorname{supp}\phi}g_m(\mathbf q)\bigr)$.

*Proof.* Since $w$ is tempered there are $N,C$ with $|w(\Psi)|\le C\sum_{|\alpha|,|\beta|\le N}\sup|p^\alpha\partial^\beta\Psi|$. Choose $\chi=\chi_s$ equal to $1$ on the $(1/a_s)$-neighbourhood of $\Sigma\times\Sigma$, supported in the $(2/a_s)$-neighbourhood, with $|\partial^\beta\chi_s|\le C_\beta a_s^{|\beta|}$. On $\operatorname{supp}\chi_s$, by Lemma 0 and since $g$ is $1$-Lipschitz, $p^0_L+p^0_R\ge2g_m(\mathbf p_L-\mathbf p_R)-8/a_s$ and $|p|\le C(1+p^0_L+p^0_R)$. Derivatives of the exponential cost powers of $a_s$ and $|\mathbf x|$. Writing $e^{-a_s(p^0_L+p^0_R)}=e^{-(1-\epsilon)a_s(\cdot)}e^{-\epsilon a_s(\cdot)}$, the second factor absorbs the polynomial weight $(1+p^0_L+p^0_R)^N$ at cost $C_\epsilon$. This gives (1). For (2), integrating the representation against $\int e^{-i\mathbf q\cdot\mathbf x}\phi(\mathbf q)\,d\mathbf q$ and using Fourier inversion gives $\langle h_A,\phi\rangle=(2\pi)^3w(\chi_se^{-a_s(p^0_L+p^0_R)}\phi(\mathbf p_L-\mathbf p_R))$. The same estimate restricted to $\mathbf p_L-\mathbf p_R\in\operatorname{supp}\phi$ gives the factor $\exp(-(1-\epsilon)2a_s\min g_m)$. Derivatives $\partial^\alpha$ move onto $\phi$. ∎

### Step 1. The energy is the first moment of $K$

**Lemma 8.** $Q_F(s)=-\dfrac\kappa2\displaystyle\int\eta(y_0)\,x_i\,f_{K_{i00},s}(y_0,\mathbf x)\,dy_0\,d^3\mathbf x$, the integral being absolutely convergent.

*Proof.* Let $\vartheta$ be smooth with $\vartheta'=\eta$, so $\vartheta=0$ for $y_0\le-1$ and $\vartheta=1$ for $y_0\ge1$. Let $\rho\in C^\infty$ equal $1$ on $[0,1]$ and $0$ on $[2,\infty)$, and put $\chi^{(4)}_R(y)=\rho(|y|/R)$ and $\chi_R(\mathbf x)=\rho(|\mathbf x|/R)$. For $R\ge s+2b$, $\chi=\vartheta\chi^{(4)}_R$ is admissible in (2). Using $f^c$ in (2),

$$Q_F(s)=\kappa\int\eta\,\chi^{(4)}_Rf^c_{T_{00},s}+\kappa\int\vartheta\,\partial_\mu\chi^{(4)}_R\,f^c_{T_{\mu0},s} .$$

The second term is supported in $R\le|y|\le2R$, where $|\partial\chi^{(4)}_R|\le C/R$, so by Lemma 5 it is $R^{-1}\cdot O(R^4)\cdot o(R^{-3})=o(1)$. Replacing $\chi^{(4)}_R$ by $\chi_R(\mathbf x)$ in the first term changes it only where $R-1\le|\mathbf x|\le2R+1$, a region of volume $O(R^3)$ in the slab, so again by $o(1)$. Now apply (3) inside the slab $|y_0|<1$, where the insertion is away from $F_\pm$ and $f^c$ is smooth and conserved, and integrate by parts in $\mathbf x$:

$$\int\chi_Rx_iK_{i00}=-\int\bigl[(3\chi_R+\mathbf x\cdot\nabla\chi_R)T_{00}+(\chi_R\delta_{ij}+x_i\partial_j\chi_R)T_{ji}-\tfrac13(3\chi_R+\mathbf x\cdot\nabla\chi_R)\Theta_T\bigr] .$$

With $\Theta_T=T_{00}+T_{jj}$, the $\chi_R$ terms combine to $-2\chi_RT_{00}$:

$$\int\chi_Rx_iK_{i00}=-2\int\chi_RT_{00}-\int\Bigl[(\mathbf x\cdot\nabla\chi_R)T_{00}+x_i(\partial_j\chi_R)T_{ji}-\tfrac13(\mathbf x\cdot\nabla\chi_R)\Theta_T\Bigr],$$

an identity for the insertion functions $f^c$ (and $K$ annihilates constants, so $f^c_K=f_K$). The bracket is supported where $R\le|\mathbf x|\le2R$ with bounded coefficients, so after integration against $\eta$ it is $o(1)$ by Lemma 5. Hence $Q_F(s)=-\tfrac\kappa2\lim_R\int\eta\chi_Rx_if_{K_{i00},s}$. By Lemma 6 and Lemma 7(1) the integrand is absolutely integrable, so the limit is the full integral. ∎

### Step 2. An analytic function whose value at the origin is the energy

Let $h_i=h_{K_{i00}}$ (Lemma 7) and

$$G_s(\mathbf q)=\sum_{i=1}^3\partial_{q_i}h_i(\mathbf q),\qquad\text{so that}\qquad G_s(0)=-i\sum_i\int x_if_{K_{i00},s}(\eta,\mathbf x)\,d^3\mathbf x=\frac{2i}{\kappa}Q_F(s)$$

by Lemma 8.

**Lemma 9.** $G_s$ is holomorphic on the tube $\{\mathbf q\in\mathbb C^3:\sum_j|\operatorname{Im}q_j|<\Delta_2\}$, and for each $h<\Delta_2$ there are $C_h,N$ with $|G_s(\mathbf q)|\le C_h(1+s)^N$ on $\{\sum_j|\operatorname{Im}q_j|\le h\}$.

*Proof.* $|e^{-i\mathbf q\cdot\mathbf x}|\le e^{\sum_j|\operatorname{Im}q_j||x_j|}\le e^{h\max_j|x_j|}$. Split the integral defining $\partial_{q_i}h_i$ at $\max_j|x_j|=c_F+1$. On the bounded part use Lemma 7(1); on the rest use Lemma 6, which gives $\int|\mathbf x|A_Fe^{-(\Delta_2-h)\max_j|x_j|}d^3\mathbf x<\infty$ independently of $s$. Holomorphy follows by differentiation under the integral. ∎

### Step 3. Pointwise decay on the real axis

**Lemma 10.** For every $R>0$ and $\epsilon>0$ there are $C,s_0$ such that for all $\xi\in\mathbb R$ and $s\ge s_0$,

$$\ln|G_s(\xi e_1)|\le-s\bigl(\min(g_m(\xi e_1),R)-\epsilon\bigr)+C .$$

*Proof.* Fix $L\ge1$ and $\varphi\in C_c^\infty(\{|\mathbf q|<1\})$ with $\int\varphi=1$ and $\int\mathbf q^\alpha\varphi=0$ for $1\le|\alpha|\le L-1$, and put $\varphi_r(\mathbf q)=r^{-3}\varphi(\mathbf q/r)$. For real $\mathbf q_0$,

$$|G_s(\mathbf q_0)|\le|G_s(\mathbf q_0)-(G_s*\varphi_r)(\mathbf q_0)|+|\langle G_s,\varphi_r(\mathbf q_0-\cdot)\rangle| .$$

By the moment conditions and Taylor's theorem, the first term is at most $C_Lr^L\sup_{B(\mathbf q_0,r)}|\nabla^LG_s|$. Cauchy estimates on polydiscs of radius $h/3$, which lie in the tube of Lemma 9, bound this by $C_L(3r/h)^L(1+s)^N$. By Lemma 7(2), with $\lVert\varphi_r\rVert_{C^{N+1}}\le Cr^{-N-4}$ and $g_m$ being $\tfrac12$-Lipschitz, the second term is at most $C(1+s)^{N+1}r^{-N-4}\exp(-(1-\epsilon)(s-4)(g_m(\mathbf q_0)-r))$. Take $r=e^{-\delta s}$ with $\delta=\epsilon/(N+4)$ and $L\ge R/\delta$. Then

$$\limsup_{s\to\infty}\sup_{\mathbf q_0}\Bigl[\tfrac1s\ln|G_s(\mathbf q_0)|+\min\bigl((1-\epsilon)g_m(\mathbf q_0)-\epsilon,\ R\bigr)\Bigr]\le0 .$$

Replace $\epsilon$ by a multiple of $\epsilon$. ∎

### Step 4. Harmonic majorant

Fix $0<h<\Delta_2$ and put $u_s(z)=\ln|G_s(ze_1)|$ for $|\operatorname{Im}z|<\Delta_2$. It is subharmonic. Let $v=v_{h,m}$ be the bounded harmonic function on the strip $0<\operatorname{Im}z<h$ with boundary values $g_m(\xi):=\sqrt{m^2+\xi^2/4}$ on $\operatorname{Im}z=0$ (truncated at $R$, then $R\to\infty$ by monotone convergence) and $0$ on $\operatorname{Im}z=h$. Let $\tilde v(x+iy)=v(x+i|y|)$.

**Lemma 11.** For every word $F$ and every $0<r<h$, $m_F\ge\frac1{2\pi}\int_0^{2\pi}\tilde v(re^{i\theta})\,d\theta$.

*Proof.* On the upper half-strip let $V_s$ be the bounded harmonic function with boundary values $-s(\min(g_m,R)-\epsilon)+C$ at $\operatorname{Im}z=0$ and $M_s:=\ln(C_h(1+s)^N)$ at $\operatorname{Im}z=h$. By Lemmas 9 and 10, $u_s\le V_s$ on the boundary, and $u_s\le M_s$ throughout. For $\epsilon''>0$ the function $u_s-V_s-\epsilon''\cosh(kx)\cos(k(y-h/2))$ with $k=\pi/(2h)$ is subharmonic, is $\le0$ on the horizontal edges (the barrier is positive on the closed strip), and is negative on the vertical sides $x=\pm X$ for $X$ large (since $u_s-V_s$ is bounded above and the barrier grows). The maximum principle on rectangles and $\epsilon''\to0$ give $u_s\le V_s$. The same holds on the lower half-strip. Hence $u_s(z)\le-s\,\tilde v_R(z)+\epsilon s+O(\ln s)$ for $|\operatorname{Im}z|<h$. By the sub-mean-value property at $0$,

$$\ln\Bigl|\frac{2Q_F(s)}{\kappa}\Bigr|=u_s(0)\le-s\,\frac1{2\pi}\int_0^{2\pi}\tilde v_R(re^{i\theta})\,d\theta+\epsilon s+O(\ln s) .$$

Divide by $s$, let $s\to\infty$ (so the left side tends to $-m_F$), then $\epsilon\to0$ and $R\to\infty$. ∎

### Step 5. The bootstrap

The vectors $\psi_{F^c}$, $F$ ranging over words, are total in $\Omega^\perp$ by (I1), so $\inf_Fm_F=m$: otherwise the spectral projection of $H$ on $(0,m+\delta)$ would annihilate a total set.

*$m>0$.* Suppose $m=0$. Then $g_0(\xi)=|\xi|/2\ge0$ is not identically zero, so $v>0$ in the open strip and $\tilde v>0$ on the circle $|z|=r$ except possibly at two points. Lemma 11 gives $m_F\ge c_r>0$ for every $F$, contradicting $\inf_Fm_F=0$.

*The constant.* Now $m>0$, so $g_m$ is smooth and $v$ is smooth up to $\operatorname{Im}z=0$ near $0$, with $v(0)=m$. Since the mean of $|\sin\theta|$ is $2/\pi$,

$$\frac1{2\pi}\int_0^{2\pi}\tilde v(re^{i\theta})\,d\theta=m+\frac{2r}\pi\,\partial_yv(0,0^+)+O(r^2) .$$

With $\inf_Fm_F=m$, Lemma 11 forces $\partial_yv(0,0^+)\le0$. The Poisson kernel of the strip $0<y<h$ for the bottom edge is $P(\xi,y)=\sin(\pi y/h)/[2h(\cosh(\pi\xi/h)-\cos(\pi y/h))]$. It has total mass $1-y/h$ and $\partial_yP(\xi,0^+)=\pi/[2h^2(\cosh(\pi\xi/h)-1)]$. Writing $g_m=m+(g_m-m)$, where $g_m-m=O(\xi^2)$ near $0$,

$$\partial_yv(0,0^+)=-\frac mh+\frac\pi{2h^2}\int_{\mathbb R}\frac{g_m(\xi)-m}{\cosh(\pi\xi/h)-1}\,d\xi .$$

Substitute $\xi=ht/\pi$ and $a=2\pi m/h$, so $g_m(\xi)-m=\frac h{2\pi}(\sqrt{a^2+t^2}-a)$:

$$\partial_yv(0,0^+)=\frac1{2\pi}\Bigl[-a+\int_0^\infty\frac{\sqrt{a^2+t^2}-a}{\cosh t-1}\,dt\Bigr] .$$

Integrate by parts with $d[1-\coth(t/2)]=dt/(\cosh t-1)$. The boundary terms vanish at $0$ (the product behaves like $t^2/(2a)\cdot(-2/t)$) and at $\infty$, and $\coth(t/2)-1=2/(e^t-1)$, so

$$\partial_yv(0,0^+)\le0\iff a\ge2\int_0^\infty\frac{t\,dt}{\sqrt{a^2+t^2}\,(e^t-1)} .$$

The right side is strictly decreasing in $a$ and tends to $+\infty$ as $a\to0^+$, so the set of admissible $a$ is $[a_*,\infty)$, with $a_*$ the unique root of (1). Thus $m\ge a_*h/(2\pi)$ for every $h<\Delta_2$, so $m\ge c_*\Delta_2$. Since $\operatorname{spec}(H)\cap(0,m)=\emptyset$ and $\ker H=\mathbb C\Omega$ by (W2), this proves the first claim of Theorem 1.

*The bound $a_*>11/7$.* The integrand $f_a(t)=t/(\sqrt{a^2+t^2}(e^t-1))$ is positive and decreasing in $t$. So $2\sum_{k=1}^{3072}f_a(k/256)/256$ is a lower bound for the right side of (1). Interval arithmetic at $a=11/7$ gives $1.5986394104\ldots>11/7=1.5714\ldots$ (Checks). Since the right side minus $a$ is decreasing and vanishes at $a_*$, $a_*>11/7>\pi/2$. ∎

### Proof of Proposition 2

Let $n_k=\lceil\tau/a_k\rceil$, $F\in\mathcal W$, $\psi=\psi^k_F\perp\Omega_k$, and $C^k(j)=\langle\psi,T_k^j\psi\rangle$. For even $j$, since $T_k\ge0$ and $T_k^{j/2}\psi\perp\Omega_k$,

$$C^k(j+n_k)=\langle T_k^{j/2}\psi,T_k^{n_k}T_k^{j/2}\psi\rangle\le q\,C^k(j) .$$

Take even $j_k$ with $j_ka_k\to t>0$. Then $(j_k+n_k)a_k\to t+\tau$, and passing to the limit gives $C_F(t+\tau)\le qC_F(t)$ for $C_F(t)=\langle\psi_F,e^{-tH}\psi_F\rangle$. Iterating, $C_F(t+n\tau)\le q^nC_F(t)$. If $\nu_F$ is the spectral measure of $\psi_F$, then $\nu_F(\{0\})=\lim_tC_F(t)=0$, and for $\lambda<-\ln q/\tau$, $\nu_F([0,\lambda])e^{-(t+n\tau)\lambda}\le q^nC_F(t)$ forces $\nu_F([0,\lambda])=0$. The spectral projection of $H$ on $[0,-\ln q/\tau)$ therefore annihilates the total set $\{\psi_F\}\subset\Omega^\perp$, which proves both claims. ∎

## Checks

**Free massive scalar (computation).** For a free hermitian scalar of mass $\mu>0$ with the canonical stress tensor, all of (W1), (W2), (T1), (T2) hold (the Ward identity is the canonical one). $T$ is a normal-ordered quadratic, so apart from the vacuum it creates only two-particle states, whose total momentum satisfies $p^2\ge4\mu^2$. In the centre-of-mass frame, with particle momenta $(E,\pm\mathbf k)$, the spatial matrix element is $\langle\mathbf k,-\mathbf k|T_{ij}(0)|\Omega\rangle=-2k_ik_j+\delta_{ij}(\cdots)$. Its traceless part $-2(k_ik_j-\tfrac13\delta_{ij}|\mathbf k|^2)$ is nonzero for every $\mathbf k\neq0$. Hence $\operatorname{supp}\sigma_2=\{p^2\ge4\mu^2\}$ and $\Delta_2=2\mu$, while the mass gap is $\mu$. Theorem 1 gives gap $\ge2c_*\mu=0.5057\mu$, which is true. The ratio gap$/\Delta_2$ equals $1/2$ here, so no constant larger than $1/2$ can hold in general. Inside the proof, $h<2\mu$ gives $a=2\pi\mu/h>\pi>a_*$, consistent with Step 5.

**Massless theories.** For the free massless scalar or free Maxwell field, two-particle spin-two states reach $p^2=0$, so $\Delta_2=0$ and the theorem says nothing. Contrapositively, any theory with massless particles has no gap, so Theorem 1 forces $\Delta_2=0$ for it.

**Numerics (single-process Python with mpmath at 30 digits, under one second).**

| Quantity | Value |
| --- | --- |
| $a_*$ (root of (1), `mpmath.findroot`) | $1.58868312322565195578$ |
| $c_*=a_*/(2\pi)$ | $0.2528467720680331822$ |
| $\int_0^\infty(\sqrt{a_*^2+t^2}-a_*)/(\cosh t-1)\,dt-a_*$ (form before integrating by parts) | $-1.7\times10^{-19}$ |
| $\partial_yv(0,0^+)$ by direct quadrature of the Poisson formula, at $a_*$, $1.01a_*$, $0.99a_*$ | $-1.8\times10^{-19}$, $-0.0043261$, $+0.0043522$ |
| interval lower bound for the right side of (1) at $a=11/7$ | $1.59863941043>11/7$ |

Reproduction recipe:

```python
import mpmath as mp
mp.mp.dps = 30
RHS = lambda a: 2*mp.quad(lambda t: t/(mp.sqrt(a*a+t*t)*mp.expm1(t)), [0, 1, 10, mp.inf])
ast = mp.findroot(lambda a: a - RHS(a), 1.6)
print(ast, ast/(2*mp.pi))
print(mp.quad(lambda t: (mp.sqrt(ast**2+t*t)-ast)/(2*mp.sinh(t/2)**2), [0, 1, 10, mp.inf]) - ast)
iv = mp.iv; iv.dps = 30
a = iv.mpf(11)/7; s = iv.mpf(0)
for k in range(1, 12*256+1):
    t = iv.mpf(k)/256
    s += t/(iv.sqrt(a*a+t*t)*(iv.exp(t)-1))/256
print((2*s).a, a.b)   # certified lower bound vs upper end of 11/7
```

## Scope and remarks

**What is assumed and where.** The spectral condition gives the kinematic decay (Lemma 7) and, with Lorentz invariance and (W2), the mass-shell kinematics of Lemma 0. Euclidean invariance and locality (through symmetry of the Schwinger functions) give the rotated quantization of Lemmas 5 and 6, which is the only source of spatial decay. (W2) is used in Lemma 1(4), Lemma 5 (no zero-energy component), and Lemma 0. The stress tensor reaches every state through the Ward identity (T2), not through any assumption on which states $T$ creates. Nothing is assumed about the scalar part of $T$, which may extend to $p^2=0$, or about a null part.

**Standard inputs.** The proof uses (I1) and (I3) from the literature as stated. For (I2), the only cited input is fact (b): the Laplace representation of Schwinger functions at time-ordered Euclidean points by the Fourier transform of the Wightman distribution. The support statement (a) and the reduction to a single tempered distribution $w$ in the two gap variables are written out before Lemma 7. The references to [OS73] and [SW64] for (I1) and (b) are to the paper and to book chapters, not to numbered theorems.

**Novelty and priority.** We searched the literature for theorems that bound the mass gap below by a spectral edge of the stress tensor, or of any spin-two channel, and did not find a theorem of this form. The closest works we found go in other directions. Łopuszański [Ło74] studies the energy-momentum tensor and the associated tensor charges in theories that are assumed to have a mass gap. Fredenhagen [Fr85] proves that a mass gap implies exponential clustering in spacelike directions, which is the converse direction to the spatial-decay step here. Weinberg and Witten [WW80] show that massless particles of helicity greater than one cannot couple to a Lorentz-covariant conserved stress tensor; this is related to the little-group argument in Lemma 1(3), not to a gap bound. We did not have access to the subject indexes (MathSciNet, zbMATH), so a specialist search may find relevant earlier work. We say "we did not find this in the literature", not "new".

**What is not claimed.**

- The constant $c_*$ is not claimed optimal. Within this method it cannot be improved by choosing another contour, because the only constraint used is the infinitesimal one at the origin; a larger constant would need more information, for instance decay on the edges of the strip.
- Conjecture 3 is not proved. The heuristic: in a theory whose lightest particle has mass $\mu$, the two-particle spin-two form factor of $T$ is the crossed gravitational form factor, normalized by the Ward identity to be nonzero at zero momentum transfer; if it is analytic and not identically zero, the spin-two measure starts at $2\mu$, so $\Delta_2\le2\mu$. Making this rigorous needs Haag–Ruelle scattering theory and form-factor analyticity, which are not among the hypotheses.
- No claim is made about four-dimensional Yang–Mills theory. Applying Theorem 1 to it would require a construction of the theory satisfying (W1)–(T2) together with an independent proof of the spin-two edge (Δ₂).
- Proposition 2 is elementary and independent of Theorem 1 and of the stress tensor. Its hypothesis is a uniform contraction over a fixed physical time, which is a statement about all centered states; a strong-coupling bound at fixed bare coupling does not supply it, since a fixed physical time corresponds to an unbounded number of lattice steps as $a_k\to0$.

## References

- [Fr85] K. Fredenhagen, *A remark on the cluster theorem*, Commun. Math. Phys. 97 (1985) 461–463, doi:10.1007/BF01213409.
- [Ło74] J. T. Łopuszański, *The connection between the energy-momentum tensor and the tensor field in presence of a mass gap*, Commun. Math. Phys. 38 (1974) 317–330.
- [OS73] K. Osterwalder and R. Schrader, *Axioms for Euclidean Green's functions*, Commun. Math. Phys. 31 (1973) 83–112.
- [RS75] M. Reed and B. Simon, *Methods of Modern Mathematical Physics II: Fourier Analysis, Self-Adjointness*, Academic Press, 1975, Chapter IX (Theorem IX.33 for invariant measures on the forward cone).
- [SW64] R. F. Streater and A. S. Wightman, *PCT, Spin and Statistics, and All That*, W. A. Benjamin, 1964.
- [WW80] S. Weinberg and E. Witten, *Limits on massless particles*, Phys. Lett. B 96 (1980) 59–62.
