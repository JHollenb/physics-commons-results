# Strong-coupling transfer-matrix bounds for four-dimensional SU(2) lattice Yang–Mills: the range β < 2/9 and a strong directional isotropy bound

## Abstract

For four-dimensional SU(2) Wilson lattice gauge theory with action $\beta\sum_p\tfrac12\operatorname{Re}\operatorname{Tr}U_p$, the following were proved first by Bhattacharjee and Bhattacharya [BB26] and by Mihajlovic [Mih26]: the one-link "quarter bound" (in the chordal metric on $SU(2)=S^3$, every one-link Gibbs law has Wasserstein sensitivity at most $\tfrac14$ in every direction), the resulting volume-uniform transfer-matrix gap for $\beta<2/9$ with lattice gap at least $2\operatorname{arccosh}\bigl((\sqrt{4/\beta-9}-1)/2\bigr)$, and the gauge-fixed ranges $\beta<2/7$ (axial gauge) and $\beta<1/3$ (perfect-forest gauge). This note gives a complete, self-contained proof of the $\beta<2/9$ theorem (Theorem A″; gap at least $\ln384.669=5.95238$ at $\beta=1/109$). What is ours is a stronger one-link inequality, Lemma W3: for $0<\kappa=|\theta|\le2$ and every unit direction $v$, the chordal sensitivity is at most $\frac{A(\kappa)}{\kappa}\sqrt{1-\langle v,\hat\theta\rangle^2\kappa^2q(\kappa)}$, with $A=I_2/I_1$ and an explicit $q\ge0$. This bound is attained in the perpendicular direction. So the worst direction is the perpendicular one, which Mihajlovic states his argument does not give. One inequality in the proof of Lemma W3 is a computer-assisted certificate in Arb ball arithmetic on 227,748 boxes; it is labeled and comes with a reproduction recipe. We also keep a short route with no computer step (Theorem A, $\beta<1/9$, gap at least $\ln179.08$ at $\beta=1/109$). It is superseded in range and rate but needs only a Bessel-ratio inequality. All statements are fixed-coupling statements in lattice units. None is a continuum mass gap.

## Problem and prior work

Osterwalder and Seiler [OS78] proved that lattice gauge theories with compact gauge group have a positive transfer-matrix gap, uniformly in the volume, at sufficiently strong coupling (small $\beta$). Their cluster-expansion argument does not give a convenient explicit range. The question here is a complete proof, for SU(2) in four dimensions, with an explicit coupling range and an explicit lattice gap as a function of $\beta$.

**Prior work, in our normalization** (one term $\beta\cdot\tfrac12\operatorname{Re}\operatorname{Tr}U_p$ per unoriented plaquette; this is the standard Wilson $\beta=4/g^2$, and it is the normalization (10.1) of [Mih26]).

| Source | Statement | Status |
| --- | --- | --- |
| Shen–Zhu–Zhu [SZZ23] | Mass gap, Poincaré and log-Sobolev inequalities for $SU(N)$, all $d$; for SU(2), $d=4$ their condition is $\beta<1/12$ | refereed |
| Bhattacharjee–Bhattacharya [BB26] | Quarter bound $W_1(\nu_b,\nu_{b'})\le\lvert b-b'\rvert/4$ for von Mises–Fisher laws on $S^3$; 4D SU(2) gap up to $\beta=2/9$, the single-link Dobrushin ceiling; forest-gauge gap up to $\beta=1/3$; a gap up to $\beta=0.345$ by ball arithmetic; a Lean 4 certificate | unrefereed software archive; we read only the record text |
| Mihajlovic [Mih26] | Thm 8.1: $F(h,v)\le\tfrac14-\lvert h\rvert^4/24000$ for all unit $v$ and $\lvert h\rvert\le4/3$, by a harmonic Neumann bound; Thm 10.1: $F\le\tfrac14-\lvert h\rvert^4/55296$ on $\lvert h\rvert\le2$; Thm 9.1: chordal Dobrushin uniqueness and covariance decay for $\beta<2/(3(d-1))$, that is $\beta<2/9$ at $d=4$; Cor. 15.3: the time-weighted gap $2\operatorname{arccosh}((\sqrt{4/\beta-9}-1)/2)$ for $\beta<2/9$ (stated under a covariance-comparison and transfer-reconstruction hypothesis); Thm 10.10: perfect-forest gauge, $\beta<1/3$; Cor. 10.11: axial gauge, $\beta<2/7$, $m\ge\operatorname{arccosh}(2/\beta-6)$; Remark 10.12 and §9.2: $\beta/4$ per neighbour is optimal for single-link chordal comparison. He attributes the quarter bound and the harmonic Neumann method to [BB26]. | unrefereed preprint; statements checked in the arXiv PDF text |

**What this note adds.** (1) Lemma W3, a strong directional form of the quarter bound on $|\theta|\le2$. Its maximum over directions is the perpendicular value $A(\kappa)/\kappa$, and the parallel direction gains the explicit factor $\sqrt{1-\kappa^2q(\kappa)}$. Mihajlovic writes (end of his §8.7) that his identities "do not prove the stronger proposed bound $F(h,v)\le A(|h|)/|h|$ for every direction". We could not check whether [BB26] contains it. (2) An independent proof of the quarter bound on $|\theta|\le2$, by a different route from [BB26, Mih26] and with one computer-assisted step. (3) A self-contained assembly of Theorem A″, including the infinite-volume, reflection-positivity and spectral steps that [Mih26, Cor. 15.3] states as hypotheses. Theorem A″ itself, its range and its rate are not new.

## Main result

**Theorem A″ (range $\beta<2/9$; first proved in [BB26] and [Mih26, Thm 9.1 and Cor. 15.3]).** Let $0<\beta<2/9$. For four-dimensional SU(2) Wilson lattice gauge theory with Gibbs weight $\exp(\beta\sum_p\tfrac12\operatorname{Re}\operatorname{Tr}U_p)$ on $\Lambda=\mathbb Z\times\mathbb T$, where $\mathbb T$ is $\mathbb Z^3$ or a spatial torus with all periods at least $2$, the Wilson specification has a unique Gibbs measure. Its transfer matrix $T$ on the physical Hilbert space satisfies

$$\lVert T|_{\Omega^\perp}\rVert\le\frac1{\lambda''(\beta)},\qquad\lambda''(\beta)=\Bigl(\frac{w+\sqrt{w^2-4}}2\Bigr)^2,\qquad w=\sqrt{\frac4\beta-9}-1 .$$

The vacuum is the unique invariant vector, and the lattice energy gap is at least $\ln\lambda''(\beta)=2\operatorname{arccosh}(w/2)$, independently of the spatial periods. Moreover $\lambda''(\beta)=\lambda_A(\beta/2)$, with $\lambda_A$ as in Theorem A.

**Corollary A″.1 ($\beta=1/109$).** $w=\sqrt{427}-1$, $\lambda''=384.6694\ldots$, and the lattice gap is at least $\ln384.669=5.95238\ldots$

**Corollary A″.2 (golden coupling).** At $\beta=4/(15+2\sqrt5)=0.2054217\ldots$ one has $\lambda''=\varphi^2$ exactly, $\varphi=(1+\sqrt5)/2$. This coupling is twice the golden coupling $\beta_\varphi$ of Theorem A.

The one-link input is the following inequality. Let $P_\theta$ be the probability law on $S^3\subset\mathbb R^4$ with density proportional to $e^{\langle\theta,u\rangle}$ with respect to the uniform measure. For a unit vector $v$ define the **chordal sensitivity**

$$F(\theta,v)=\sup\bigl\{\operatorname{Cov}_{P_\theta}(g,\langle v,u\rangle):\ g:S^3\to\mathbb R,\ |g(u)-g(u')|\le|u-u'|\bigr\}.$$

Put $\kappa=|\theta|$, $\hat\theta=\theta/\kappa$, $A(\kappa)=I_2(\kappa)/I_1(\kappa)$, $V_\perp=A/\kappa$ and $V_\parallel=1-A^2-3A/\kappa$. These are the variances of $\langle v,u\rangle$ for $v\perp\theta$ and for $v=\hat\theta$ (Lemma 3).

**Lemma W3 (strong directional isotropy; ours).** For $0<\kappa\le2$ and every unit $v\in\mathbb R^4$,

$$F(\theta,v)\ \le\ V_\perp(\kappa)\sqrt{1-\langle v,\hat\theta\rangle^2\kappa^2q(\kappa)}\ \le\ V_\perp(\kappa)=\frac{A(\kappa)}\kappa<\frac14,$$

where $q(\kappa)=T_1(\kappa)-\mathbb E_B|Y|^2\ge0$, $T_1=2(V_\perp-V_\parallel)/(\kappa A)=\tfrac2\kappa\bigl(\tfrac{I_2}{I_1}-\tfrac{I_3}{I_2}\bigr)$, and $Y$ is the explicit vector field on the unit ball $B\subset\mathbb R^4$ defined in Step 4. For $v\perp\theta$ the bound is an equality. At $\theta=0$, $F(0,v)=\tfrac14$ for every $v$. *Proof status:* analytic, except the inequality $\sup_B|Y|^2\le T_1(\kappa)$ on $\kappa\in[0,2]$, which is a **numerical certificate** (Arb ball arithmetic; Step 4(iv) and Checks).

Lemma W3 implies the quarter bound $F\le\tfrac14$ on $|\theta|\le2$, which is the only one-link input Theorem A″ needs, since there $|\theta|\le6\beta<4/3$. For that weaker input a fully analytic proof is [Mih26, Thms 8.1 and 10.1]. A reader who does not accept the computer step can substitute it. Theorem A″ then has no computer step.

**Theorem A (a route with no computer step; superseded).** Let $0<\beta<1/9$. Under the same conventions, $\lVert T|_{\Omega^\perp}\rVert\le1/\lambda_A(\beta)$ with $\lambda_A=((w+\sqrt{w^2-4})/2)^2$, $w=\sqrt{2/\beta-9}-1$. At $\beta=1/109$, $\lambda_A=179.0808$ and the gap is at least $5.18784$. At $\beta_\varphi=2/(15+2\sqrt5)=0.1027109$ one has $\lambda_A=\varphi^2$.

Theorem A is kept because its proof is short and uses only the Bessel inequality of Lemma 2 and total-variation Dobrushin theory. Its range and rate are strictly weaker than Theorem A″.

## Setup and notation

**Lattice.** $\Lambda=\mathbb Z\times\mathbb T$, with $\mathbb T=\mathbb Z^3$ or $\prod_{i=1}^3\mathbb Z/L_i\mathbb Z$ with every $L_i\ge2$. The first coordinate is Euclidean time. A link $e=(x,\mu)$ is the edge from $x$ to $x+\hat\mu$, taken without orientation. A plaquette is an unoriented elementary square. Since every period is at least $2$, each plaquette has four distinct links and each link lies in exactly $6$ plaquettes. For distinct links $e,f$ let $m_{ef}\in\{0,1,2\}$ be the number of plaquettes containing both. Then $\sum_{f\ne e}m_{ef}=18$. The time $t_e$ of a link is the time coordinate of its midpoint, so $t_e\in\mathbb Z$ for spatial links and $t_e\in\mathbb Z+\tfrac12$ for temporal links.

**Gauge field and Wilson measure.** A configuration assigns $U_e\in SU(2)$ to each positively oriented link. For a plaquette, $U_p$ is the ordered product around its boundary, and $W_p=\tfrac12\operatorname{Re}\operatorname{Tr}U_p$ does not depend on the starting corner or the orientation. The Wilson specification has finite-volume conditional densities proportional to $\exp(\beta\sum_pW_p)$ with respect to product Haar measure. Since $\exp(\beta\sum_pW_p)=e^{\beta|P|}\exp(-\beta\sum_p(1-W_p))$, $\beta$ is the standard Wilson coupling $4/g^2$. The convention $\exp(N\beta'\operatorname{Re}\sum_{p}\operatorname{Tr}U_p)$ of [SZZ23] has $\beta=4\beta'$ for $N=2$.

**Quaternions.** Identify $SU(2)$ with $S^3\subset\mathbb R^4$ through $U=u_0\mathbf 1+i\sum_ku_k\sigma_k\leftrightarrow u$. Then $\tfrac12\operatorname{Tr}(UV^\dagger)=\langle u,v\rangle$, Haar measure is the uniform probability $\sigma$ on $S^3$, and left multiplication, right multiplication and inversion are restrictions of orthogonal maps of $\mathbb R^4$. The **chordal metric** is $\rho(u,v)=|u-v|$. It has diameter $2$ and is invariant under all three maps.

**Seminorms.** For a function $F$ of the configuration and a link $e$, $\delta_e^{\rm osc}F=\sup|F(U)-F(U')|$ over $U,U'$ that differ only at $e$, and $\delta_eF=\sup|F(U)-F(U')|/\rho(U_e,U_e')$ over the same pairs (the chordal Lipschitz constant in link $e$). A function is **local Lipschitz** if it depends on finitely many links and every $\delta_eF$ is finite.

**Dobrushin matrices.** For a measure with single-link conditional laws $\pi_e(\cdot\mid U)$, the total-variation matrix is $C^{\rm TV}_{ef}=\sup\lVert\pi_e(\cdot\mid U)-\pi_e(\cdot\mid U')\rVert_{TV}$ and the chordal matrix is $C_{ef}=\sup W_1(\pi_e(\cdot\mid U),\pi_e(\cdot\mid U'))/\rho(U_f,U'_f)$, both over $U,U'$ that differ only at $f\ne e$. Here $W_1$ is the Wasserstein-1 distance for $\rho$, and $W_1(P,Q)=\sup\{\int g\,dP-\int g\,dQ:g\text{ 1-Lipschitz}\}$ by Kantorovich–Rubinstein duality. For a nonnegative matrix $C$ we put $D=\sum_{k\ge0}C^k$.

**Transfer matrix.** We use the standard facts due to Osterwalder–Seiler [OS78] and Lüscher [Lü77]. Let $\mu$ be an infinite-volume Wilson measure that is invariant under time translations $\tau_n$ and reflection positive for the time reflection $\Theta$ in the plane $x_0=0$. Let $\mathcal A_+$ be the bounded gauge-invariant functions that depend on finitely many links, all in $\{x_0\ge0\}$. The form $\langle F,G\rangle=\mu(\overline{\Theta F}\,G)$ is positive semidefinite on $\mathcal A_+$. The completion modulo null vectors is the physical Hilbert space $\mathcal H$, with $\psi_F$ the class of $F$ and $\Omega=\psi_1$. There is a self-adjoint $T$ with $0\le T\le1$, $T\Omega=\Omega$ and $\langle\psi_F,T^n\psi_G\rangle=\mu(\overline{\Theta F}\,\tau_nG)$. Positivity $T\ge0$ [Lü77] is used only to restate norm bounds as an energy gap. Note $\langle\Omega,\psi_F\rangle=\mu(F)$.

## Proof

### Step 1. The one-link conditional law

**Lemma 1.** Given all links except $e$, the conditional law of $u=U_e$ is $P_\theta$ with $\theta=\beta\sum_{p\ni e}s_p$, a sum of six terms, each $\beta$ times a unit vector $s_p$ determined by the other links of $p$. Hence $|\theta|\le6\beta$. If the configuration changes only at a link $f\ne e$, from $u_f$ to $u_f'$, then $\theta$ changes by a vector of norm at most $\beta m_{ef}|u_f-u_f'|$, and in particular at most $2\beta m_{ef}$.

*Proof.* For $p\ni e$, cyclicity gives $\tfrac12\operatorname{Re}\operatorname{Tr}U_p=\tfrac12\operatorname{Re}\operatorname{Tr}(U_e^{\pm1}S_p)$ with $S_p$ the product of the other three links. For SU(2), $\operatorname{Tr}A^{-1}=\operatorname{Tr}A$ is real, so the term is $\langle u,s_p\rangle$ with $s_p$ the unit quaternion of $S_p'^{-1}$ for some product $S'_p$ of the other three links or their inverses. The map $u_f\mapsto s_p$ (other links fixed) is a composition of left and right multiplications by fixed unit quaternions and possibly inversion, hence a Euclidean isometry. So $|s_p-s_p'|=|u_f-u_f'|$ for each of the $m_{ef}$ plaquettes containing $e$ and $f$, and $s_p$ is unchanged otherwise. ∎

### Step 2. A Bessel-ratio inequality

Let $A(\kappa)=I_2(\kappa)/I_1(\kappa)$ and $L(\kappa)=(\sqrt{\kappa^2+4}-2)/\kappa$.

**Lemma 2.** For every $\kappa>0$, $L(\kappa)<A(\kappa)<\kappa/4$.

*Proof.* Upper bound: the recurrence $I_{\nu-1}-I_{\nu+1}=(2\nu/\kappa)I_\nu$ at $\nu=2$ gives $(4/\kappa)I_2=I_1-I_3<I_1$.

Lower bound. From $I_1'=I_2+I_1/\kappa$ and $I_2'=I_1-2I_2/\kappa$ we get $A'=F(\kappa,A)$ with $F(\kappa,r)=1-3r/\kappa-r^2$. From $\kappa L+2=\sqrt{\kappa^2+4}$ one gets $L^2+4L/\kappa=1$, hence $F(\kappa,L)=L/\kappa$. Also $L'=2L/(\kappa\sqrt{\kappa^2+4})<L/\kappa$, so $L$ is a strict subsolution. Near $0$, $A-L=\kappa^3/192+O(\kappa^5)>0$. If $\kappa_0$ were the first zero of $A-L$, then $(A-L)'(\kappa_0)\le0$, but $(A-L)'(\kappa_0)=F(\kappa_0,L(\kappa_0))-L'(\kappa_0)>0$. ∎

### Step 3. Variances, the perpendicular sensitivity and Wasserstein influence

**Lemma 3.** For $\theta\ne0$, the covariance matrix of $u$ under $P_\theta$ is diagonal in a basis $\{\hat\theta,e_1,e_2,e_3\}$, with $\operatorname{Var}\langle\hat\theta,u\rangle=V_\parallel=1-A^2-3A/\kappa$ and transverse variances $V_\perp=A/\kappa$, and $\mathbb E u=A\hat\theta$. Both variances are less than $\tfrac14$, and both tend to $\tfrac14$ as $\kappa\to0$.

*Proof.* The normalizer $\int e^{\kappa\langle\hat\theta,u\rangle}d\sigma$ is proportional to $I_1(\kappa)/\kappa$. Differentiating its logarithm gives $\mathbb E\langle\hat\theta,u\rangle=A$ and $V_\parallel=A'=1-A^2-3A/\kappa$. The law is invariant under the orthogonal maps fixing $\hat\theta$, so the transverse components have mean zero and equal variances $V_\perp$, and $|u|^2=1$ gives $1=V_\parallel+A^2+3V_\perp$, so $V_\perp=A/\kappa<\tfrac14$ by Lemma 2. Since $r\mapsto1-r^2-3r/\kappa$ is decreasing and $A>L$, $V_\parallel<1-L^2-3L/\kappa=L/\kappa=1/(2+\sqrt{4+\kappa^2})\le\tfrac14$. ∎

**Lemma 4 (perpendicular sensitivity).** If $v\perp\theta$ is a unit vector, then $F(\theta,v)=V_\perp(\kappa)$, with $V_\perp(0)=\tfrac14$.

*Proof.* The reflection $R_v$ through $v^\perp$ is orthogonal, fixes $\theta$ and so preserves $P_\theta$, and $|u-R_vu|=2|\langle v,u\rangle|$. For 1-Lipschitz $g$, since $\langle v,R_vu\rangle=-\langle v,u\rangle$ and $\mathbb E\langle v,u\rangle=0$, $\operatorname{Cov}(g,\langle v,u\rangle)=\tfrac12\mathbb E[(g(u)-g(R_vu))\langle v,u\rangle]\le\tfrac12\mathbb E[2|\langle v,u\rangle|\cdot|\langle v,u\rangle|]=\mathbb E\langle v,u\rangle^2=V_\perp$. Equality holds at $g=\langle v,u\rangle$, which is 1-Lipschitz. ∎

**Lemma 5 (Wasserstein influence).** Let $L_*(r)=\sup\{F(\theta,v):|\theta|\le r,\ |v|=1\}$. For $|\theta|,|\theta'|\le r$, $W_1(P_\theta,P_{\theta'})\le L_*(r)\,|\theta-\theta'|$. Consequently, in any Wilson Gibbs measure, $C_{ef}\le\beta m_{ef}L_*(6\beta)$.

*Proof.* Put $\theta_t=\theta+t(\theta'-\theta)$, which stays in the ball $|\theta_t|\le r$. For 1-Lipschitz $g$, $\frac d{dt}\int g\,dP_{\theta_t}=\operatorname{Cov}_{\theta_t}(g,\langle\theta'-\theta,u\rangle)\le|\theta'-\theta|\,F(\theta_t,(\theta'-\theta)/|\theta'-\theta|)$. Integrate over $t\in[0,1]$ and take the supremum over $g$. The second statement follows from Lemma 1. ∎

### Step 4. Proof of Lemma W3

Fix $\theta=\kappa e_1$ with $0<\kappa\le2$, and let $g$ be chordally 1-Lipschitz on $S^3$. Since $\operatorname{Cov}(g,\langle v,u\rangle)=\langle v,\operatorname{Cov}(g,u)\rangle$ is linear in $v$, it suffices to bound $\langle w,\operatorname{Cov}_\theta(g,u)\rangle$ for unit $w$. Let $\mu_B$ be the probability measure on the closed unit ball $B$ with density proportional to $e^{\kappa x_1}$, and write $\mathbb E_S$ for expectation under $P_\theta$.

*(i) Ball identity.* Extend $g$ to a Euclidean 1-Lipschitz function $\tilde g$ on $\mathbb R^4$ (McShane extension). Then $|\nabla\tilde g|\le1$ almost everywhere. The divergence theorem for the Lipschitz field $\tilde g\,e^{\kappa x_1}e_i$ on $B$ gives $\int_{S^3}g\,u_ie^{\kappa u_1}dS=\int_B(\partial_i\tilde g+\kappa\delta_{i1}\tilde g)e^{\kappa x_1}dx$. With $Z_S=\int_{S^3}e^{\kappa u_1}dS$ and $Z_B=\int_Be^{\kappa x_1}dx$ this reads $\mathbb E_S[gu]=\tfrac{Z_B}{Z_S}(\mathbb E_B\nabla\tilde g+\theta\,\mathbb E_B\tilde g)$. Taking $g\equiv1$ and $\mathbb E_Su=A\hat\theta$ (Lemma 3) gives $Z_B/Z_S=A/\kappa=V_\perp$. Subtracting $\mathbb E_Sg\,\mathbb E_Su$,

$$\operatorname{Cov}_\theta(g,u)=V_\perp\bigl[\mathbb E_B\nabla\tilde g+\theta\,(\mathbb E_B\tilde g-\mathbb E_Sg)\bigr].$$

*(ii) The flow.* Let $\Phi$ solve $\Delta\Phi=-e^{\kappa x_1}$ in $B$ with $\partial_r\Phi=-(A/\kappa)e^{\kappa u_1}$ on $S^3$. The data are compatible because $Z_B=(A/\kappa)Z_S$. An explicit solution is the following. Put $r=|x|$, $t=x_1/r$, $y=\kappa^2/4$, $z=yr^2$, $S_m(y)=\sum_{j\ge0}y^j/(j!(j+m)!)$, $a=S_2(y)/(2S_1(y))=A/\kappa$, $T_n(z)=\sum_{i\ge0}z^i/((i+1)!(i+n+2)!)$, $\tilde T_n(z)=\sum_{i\ge0}(n+2+2i)z^i/((i+1)!(i+n+2)!)$, $D_n=\tilde T_n(y)/4-aS_{n+1}(y)$, and let $U_n$ be the Chebyshev polynomials of the second kind (the zonal harmonics of $S^3$). Then

$$\Phi=-\frac{r^2T_0(z)}4+\sum_{n\ge1}(n+1)\Bigl(\frac\kappa2\Bigr)^nU_n(t)\Bigl[\frac{D_n r^n}n-\frac{r^{n+2}T_n(z)}4\Bigr].$$

This follows from the expansion $e^{\kappa rt}=\sum_{n\ge0}(n+1)(\kappa/2)^nr^nS_{n+1}(yr^2)U_n(t)$ and the identity $\Delta\bigl(r^{n+2k+2}U_n(t)\bigr)=4(k+1)(n+k+2)\,r^{n+2k}U_n(t)$ in $\mathbb R^4$, which together solve $\Delta\Phi=-e^{\kappa x_1}$ term by term. The harmonic terms $D_nr^nU_n/n$ fix the boundary datum degree by degree, and the $n=0$ datum is the compatibility condition. Put $Y=e^{-\kappa x_1}\nabla\Phi$. Green's formula gives

$$\mathbb E_B\langle\nabla\tilde g,Y\rangle=\frac1{Z_B}\int_B\langle\nabla\tilde g,\nabla\Phi\rangle\,dx=\frac1{Z_B}\Bigl[\int_{S^3}g\,\partial_r\Phi\,dS-\int_B\tilde g\,\Delta\Phi\,dx\Bigr]=\mathbb E_B\tilde g-\mathbb E_Sg .$$

*(iii) Jensen and symmetry.* By (i) and (ii), $\langle w,\operatorname{Cov}_\theta(g,u)\rangle=V_\perp\,\mathbb E_B\langle\nabla\tilde g,\,w+\kappa w_1Y\rangle\le V_\perp\bigl(\mathbb E_B|w+\kappa w_1Y|^2\bigr)^{1/2}$, using $|\nabla\tilde g|\le1$ and Cauchy–Schwarz. The field $Y$ is equivariant under the rotations fixing $e_1$, so $\mathbb E_BY=(\mathbb E_BY_1)e_1$. Taking $g=u_1$ (so $\tilde g=x_1$) in (ii) gives $\mathbb E_BY_1=\mathbb E_Bx_1-A$, and in (i) gives $V_\parallel=V_\perp[1+\kappa(\mathbb E_Bx_1-A)]$. Hence $\mathbb E_BY_1=-(V_\perp-V_\parallel)/A=-\kappa T_1/2$, and

$$\mathbb E_B|w+\kappa w_1Y|^2=1+2\kappa w_1^2\,\mathbb E_BY_1+\kappa^2w_1^2\,\mathbb E_B|Y|^2=1-w_1^2\kappa^2q(\kappa).$$

Taking the supremum over $g$ gives the first inequality of Lemma W3 with $w=v$ and $w_1=\langle v,\hat\theta\rangle$. The second inequality is $q\ge0$. The identities $T_1=2(V_\perp-V_\parallel)/(\kappa A)=\tfrac2\kappa(I_2/I_1-I_3/I_2)=S_2/S_1-S_3/S_2$ follow from the Bessel recurrences and $I_\nu(\kappa)=(\kappa/2)^\nu S_\nu(\kappa^2/4)$.

*(iv) The certificate: $q\ge0$ on $[0,2]$ (numerical-certificate step).* It suffices that $\sup_{\bar B}|Y|^2\le T_1(\kappa)$ for every $\kappa\in[0,2]$, since then $\mathbb E_B|Y|^2\le T_1$. In the coordinates $(r,t)$, $|Y|^2=e^{-2\kappa rt}\bigl[(\partial_r\Phi)^2+(1-t^2)(r^{-1}\partial_t\Phi)^2\bigr]$, and $\partial_r\Phi$, $r^{-1}\partial_t\Phi$ are explicit series. The inequality was verified in Arb ball arithmetic (python-flint, 80-bit balls) on a cover of $[0,2]\times[0,1]\times[-1,1]\ni(\kappa,r,t)$ by 169 $\kappa$-cells (160 cells of width $0.0125$, those that did not pass at first being bisected) and 227,748 adaptively bisected $(r,t)$-boxes. All 169 cells pass, with smallest margin $T_1-\sup|Y|^2\ge4.3\times10^{-7}$. The enclosure is rigorous for the following reasons:

- The power series $S_m,T_n,\tilde T_n$ are truncated after $J=10$ terms. The remainders are bounded by $c_Jz^J/(1-z/2)$, valid because consecutive-term ratios are at most $z/2$ in all three families and $z\le1$.
- The Gegenbauer series is truncated at $n=14$. The tail is bounded with $|U_n|\le n+1$, $|U_n'|\le n(n+1)(n+2)/3$ on $[-1,1]$, and $|R_n'|,|R_n/r|\le(\kappa/2)^ne^y(3+4y)/(4\,n!)$, where $R_n$ is the radial factor of the $n$-th term. This follows from $|D_n|\le e^y/(2(n+1)!)$ and $r^{n+1}\tilde T_n(z)\le e^y/(n+1)!$ for $r\le1$.
- Every ball radius is inflated by $10^{-15}$ to cover cell seams stored as doubles. The final comparisons are made after rounding outward by a relative $10^{-15}$, far below the smallest margin.

Reproduction recipe and summary: see Checks. ∎

*Remark (κ = 0).* At $\theta=0$ the law is uniform. The reflection argument of Lemma 4 applies to every direction and gives $F(0,v)=\tfrac14$.

**Corollary 5.1 (quarter bound).** $L_*(2)\le\tfrac14$, hence $L_*(6\beta)\le\tfrac14$ and $C_{ef}\le\tfrac14\beta m_{ef}$ whenever $\beta\le1/3$. The same conclusion on $|\theta|\le4/3$ (all that is used below) is [Mih26, Thm 8.1], proved there analytically.

### Step 5. A covariance estimate in the chordal metric

**Lemma 6.** Let $\mu$ be the Wilson Gibbs measure on a finite set $\Lambda_0$ of free links, with all other links fixed (any boundary condition, including none on a finite torus). Let $C$ be its chordal Dobrushin matrix indexed by $\Lambda_0$, and suppose $\gamma=\sup_e\sum_fC_{ef}<1$. Then for all local Lipschitz $F,G$,

$$|\operatorname{Cov}_\mu(F,G)|\le\sum_{e,f\in\Lambda_0}\delta_eF\,D_{ef}\,\delta_fG,\qquad D=\sum_{k\ge0}C^k .$$

*Proof.* Let $|\Lambda_0|=N$, let $P_e$ be the conditional expectation that resamples link $e$, and $P=N^{-1}\sum_eP_e$. Each $P_e$ is an orthogonal projection on $L^2(\mu)$, so $P$ is self-adjoint with spectrum in $[0,1]$.

(a) For $U,U'$ differing only at $f\ne e$,

$$P_eF(U)-P_eF(U')=\int[F(U_{\ne e},z)-F(U'_{\ne e},z)]\,\pi_e(dz|U)+\int F(U'_{\ne e},z)\,[\pi_e(dz|U)-\pi_e(dz|U')].$$

The first term is at most $\delta_fF\,\rho(U_f,U'_f)$. The second is at most $\delta_eF\,W_1(\pi_e(\cdot|U),\pi_e(\cdot|U'))\le\delta_eF\,C_{ef}\rho(U_f,U'_f)$ by duality. So $\delta_f(P_eF)\le\delta_fF+C_{ef}\delta_eF$, and $\delta_e(P_eF)=0$. Averaging, $\delta(PF)\le\delta(F)M$ entrywise, as row vectors, with $M=(1-N^{-1})I+N^{-1}C$. Hence $\delta(P^kF)\le\delta(F)M^k$.

(b) $\mu(G(I-P_e)H)=\mu(\operatorname{Cov}_{\pi_e}(G,H))$. On $(S^3,\rho)$, $\operatorname{Var}g=\tfrac12\mathbb E|g(u)-g(u')|^2\le\tfrac12\operatorname{Lip}(g)^2\,\mathbb E|u-u'|^2\le\operatorname{Lip}(g)^2$ for independent $u,u'$. So $|\operatorname{Cov}_{\pi_e}(G,H)|\le\delta_eG\,\delta_eH$.

(c) $\langle F,(I-P)F\rangle=N^{-1}\sum_e\lVert F-P_eF\rVert^2$. A fixed point of $P$ is therefore $P_e$-invariant for every $e$, hence a.e. constant, since $\mu$ has a positive continuous density with respect to product Haar measure. So $P^K\to\mu(\cdot)$ strongly, and $F-\mu F=\sum_{k\ge0}P^k(I-P)F$ in $L^2$.

Combining, $|\operatorname{Cov}(F,G)|\le\sum_k|\langle G,(I-P)P^kF\rangle|\le N^{-1}\sum_k\sum_e\delta_eG\,(\delta(F)M^k)_e$. Since $\lVert M\rVert_\infty\le1-(1-\gamma)/N<1$, $\sum_kM^k=(I-M)^{-1}=N(I-C)^{-1}=ND$. ∎

This is Föllmer's argument [Fö82] with oscillations replaced by chordal Lipschitz constants. The same estimate is [Mih26, Thm 9.1], proved through the Glauber semigroup.

### Step 6. The infinite-volume measure

**Lemma 7.** Let $0<\beta<2/9$ and let $\bar C_{ef}=\tfrac14\beta m_{ef}$, $\bar D=\sum_k\bar C^k$. The Wilson specification on $\Lambda$ has exactly one Gibbs measure $\mu$. It is invariant under the lattice symmetries and reflection positive, and for all local Lipschitz $F,G$,

$$|\operatorname{Cov}_\mu(F,G)|\le\sum_{e,f}\delta_eF\,\bar D_{ef}\,\delta_fG .$$

*Proof.* By Lemma 5 and Corollary 5.1 (since $6\beta<4/3\le2$), every Gibbs measure and every finite-volume Wilson measure has chordal matrix $C\le\bar C$ entrywise, with row sums at most $\tfrac92\beta<1$.

*Existence.* The configuration space is compact and the specification is Feller, so weak limit points of finite-volume measures with fixed boundary conditions are Gibbs measures [Ge11, Ch. 4].

*Uniqueness.* Apply the comparison theorem of Rebeschini and van Handel [RvH14, Corollary 2.6], which is stated for an arbitrary lower-semicontinuous metric on Polish site spaces, here $\rho$ on $S^3$, to two Gibbs measures with the same single-link update rules. Its matrix is $C$, its convergence condition holds because the row sums are at most $\tfrac92\beta<1$ and $\rho$ is bounded, and $b=0$. So the two measures agree on all local Lipschitz functions, which separate probability measures on the compact configuration space.

*Symmetry and reflection positivity.* Uniqueness gives invariance under the lattice symmetries. Finite lattices periodic in time carry reflection-positive Wilson measures [OS78]. Their weak limit points as the time period grows are Gibbs measures, hence equal to $\mu$, and reflection positivity passes to weak limits.

*Covariance.* Let $\mu_n$ be finite-volume measures on boxes increasing to $\Lambda$ with fixed boundary links. They converge weakly to $\mu$. By Lemma 6, $|\operatorname{Cov}_{\mu_n}(F,G)|\le\sum\delta_eF\,D^{(n)}_{ef}\,\delta_fG$, where $D^{(n)}=\sum_k(C^{(n)})^k\le\bar D$ entrywise because $0\le C^{(n)}\le\bar C$. Local Lipschitz functions are continuous, so $\operatorname{Cov}_{\mu_n}(F,G)\to\operatorname{Cov}_\mu(F,G)$. ∎

### Step 7. Time weighting

Let $c>0$, $\bar C_{ef}=c\,m_{ef}$, and for $\lambda>1$ let $(\bar C_\lambda)_{ef}=\lambda^{t_f-t_e}\bar C_{ef}$.

**Lemma 8 (row sums).** Every row of $\bar C_\lambda$ sums to at most $\gamma(\lambda)=\max(\gamma_s,\gamma_t)$, where

$$\gamma_s=c\,(12+\lambda+\lambda^{-1}+2\lambda^{1/2}+2\lambda^{-1/2}),\qquad\gamma_t=c\,(6+6\lambda^{1/2}+6\lambda^{-1/2}).$$

*Proof.* A spatial link at time $t_e$ lies in four spatial plaquettes, whose other $12$ links are at time $t_e$, and in two temporal plaquettes. The forward one contains two temporal links at $t_e+\tfrac12$ and one spatial link at $t_e+1$, and the backward one contains two at $t_e-\tfrac12$ and one at $t_e-1$. A temporal link lies in six plaquettes, each with one spatial link at $t_e-\tfrac12$, one at $t_e+\tfrac12$ and one temporal link at $t_e$. ∎

**Lemma 9.** If $\gamma(\lambda)<1$, then for every link $e$ and every $n$, $\sum_{f:\,t_f-t_e\ge n}\bar D_{ef}\le\lambda^{-n}/(1-\gamma(\lambda))$.

*Proof.* $(\bar C^k)_{ef}=\lambda^{t_e-t_f}(\bar C_\lambda^k)_{ef}\le\lambda^{-n}(\bar C_\lambda^k)_{ef}$ when $t_f-t_e\ge n$, and the rows of $\bar C_\lambda^k$ sum to at most $\gamma^k$. ∎

With $w=\lambda^{1/2}+\lambda^{-1/2}$ one has $\gamma_s=c(w^2+2w+10)$ and $\gamma_t=6c(1+w)$, and $\gamma_s-\gamma_t=c(w-2)^2\ge0$. So $\gamma(\lambda)=\gamma_s$, which is increasing in $\lambda>1$, and $\gamma_s<1$ if and only if $(w+1)^2<1/c-9$.

### Step 8. From correlation decay to the spectral bound

**Lemma 10.** Suppose $\mu$ is the measure of Lemma 7 (respectively Lemma 13 below) and $\gamma(\lambda)<1$ for the corresponding $c$. Then $\lVert T|_{\Omega^\perp}\rVert\le1/\lambda$.

*Proof.* Let $F\in\mathcal A_+$ be real, local Lipschitz, with $\mu(F)=0$, depending on links with times in $[0,b]$. Then $\Theta F$ depends on links with times in $[-b,0]$ and $\tau_nF$ on links with times in $[n,n+b]$. The reflection acts on each link by an isometry of $\rho$ (identity or inversion), so $\Theta F$ is local Lipschitz with the same constants. By translation invariance, $C_F(n):=\langle\psi_F,T^n\psi_F\rangle=\operatorname{Cov}_\mu(\Theta F,\tau_nF)$, and Lemmas 7 and 9 give

$$|C_F(n)|\le\Bigl(\sum_e\delta_e\Theta F\Bigr)\bigl(\max_f\delta_fF\bigr)\sup_e\sum_{f:\,t_f-t_e\ge n}\bar D_{ef}\le K_F\lambda^{-n}.$$

Let $\nu_F$ be the spectral measure of $T$ for $\psi_F$. For $\lambda'<\lambda$, $C_F(2n)=\int x^{2n}d\nu_F\ge\lambda'^{-2n}\nu_F(\{|x|\ge1/\lambda'\})$, so $\nu_F(\{|x|\ge1/\lambda'\})=0$ and $E=E_T(\{|x|>1/\lambda\})$ annihilates $\psi_F$.

*Density.* We claim that the $\psi_F$ with $F$ real, centered and local Lipschitz span a dense subspace of $\Omega^\perp$. Let $F\in\mathcal A_+$ depend on a finite set of links. Continuous functions are dense in $L^2$ of the marginal of $\mu$ on those links, and polynomials in the quaternion coordinates are uniformly dense in continuous functions, so there are polynomials $G_k\to F$ in $L^2(\mu)$. Average each $G_k$ over the compact group of gauge transformations at the finitely many sites involved. This keeps it a polynomial in those links, hence local Lipschitz, makes it gauge invariant, and is an $L^2(\mu)$ contraction that fixes $F$, so the averages still converge to $F$. Finally $\lVert\psi_F-\psi_G\rVert^2=\mu(\overline{\Theta(F-G)}(F-G))\le\lVert F-G\rVert^2_{L^2(\mu)}$ by Cauchy–Schwarz and $\Theta$-invariance of $\mu$. Real parts and centering preserve these properties.

$\Omega^\perp$ is invariant under $T$ and $E$, so $E=0$ on $\Omega^\perp$. ∎

### Step 9. Proof of Theorem A″ and its corollaries

By Lemma 7 the hypotheses of Lemma 10 hold with $c=\beta/4$. A value $\lambda>1$ (that is, $w>2$) with $\gamma_s<1$ exists if and only if $(2+1)^2<4/\beta-9$, that is $\beta<2/9$. For such $\beta$ put $w''=\sqrt{4/\beta-9}-1>2$ and let $\lambda''>1$ solve $\lambda''^{1/2}+\lambda''^{-1/2}=w''$. Every $\lambda\in(1,\lambda'')$ has $\gamma(\lambda)<1$, so $\lVert T|_{\Omega^\perp}\rVert\le1/\lambda$, and letting $\lambda\uparrow\lambda''$ proves the bound. A $T$-invariant $\psi\perp\Omega$ satisfies $\lVert\psi\rVert\le\lVert\psi\rVert/\lambda''$, so $\psi=0$. Since $T\ge0$ [Lü77], the spectrum of $-\ln T$ on $\Omega^\perp$ lies in $[\ln\lambda'',\infty)$, and $\ln\lambda''=2\operatorname{arccosh}(w''/2)$. Replacing $\beta$ by $\beta/2$ turns $4/\beta$ into $8/\beta$. So $\lambda''(\beta)=\lambda_A(\beta/2)$, where $\lambda_A$ uses $2/\beta$. ∎

*Corollary A″.1.* $4\cdot109-9=427$, and $\lambda''=384.669444\ldots$, $\ln\lambda''=5.952384\ldots$ (Checks). *Corollary A″.2.* $\lambda''=\varphi^2$ means $w''=\varphi+\varphi^{-1}=\sqrt5$, that is $4/\beta-9=6+2\sqrt5$, that is $\beta=4/(15+2\sqrt5)=2\beta_\varphi$. ∎

### Step 10. The route with no computer step: proof of Theorem A

**Lemma 11 (total-variation coefficients).** $C^{\rm TV}_{ef}\le\tfrac12\beta m_{ef}$, so every row sum is at most $9\beta$.

*Proof.* The two conditional laws are $P_\theta$ and $P_{\theta+\Delta}$ with $|\Delta|\le2\beta m_{ef}$ (Lemma 1). With $p_t$ the density of $P_{\theta+t\Delta}$ and $X=\langle\Delta,u\rangle$, $\partial_tp_t=(X-\mathbb E_tX)p_t$. So $\lVert P_1-P_0\rVert_{TV}\le\tfrac12\int_0^1\mathbb E_t|X-\mathbb E_tX|\,dt\le\tfrac12\sup_t\operatorname{sd}_t(X)\le\tfrac12|\Delta|\cdot\tfrac12$ by Lemma 3. ∎

**Lemma 12 (tilt).** If $P=LQ/\mathbb E_QL$ with $\sup\log L-\inf\log L\le\Delta$, then $\lVert P-Q\rVert_{TV}\le\tanh(\Delta/4)$.

*Proof.* Rescale to $1\le L\le R=e^\Delta$ and put $t=\mathbb E_QL$. Convexity of $|x-t|$ on $[1,R]$ gives $\lVert P-Q\rVert_{TV}=\mathbb E_Q|L-t|/(2t)\le(t-1)(R-t)/(t(R-1))\le(\sqrt R-1)/(\sqrt R+1)$. ∎

**Lemma 13.** Let $0<\beta<1/9$, $\bar C^{\rm TV}_{ef}=\tfrac12\beta m_{ef}$ and $\bar D=\sum_k(\bar C^{\rm TV})^k$. The Wilson specification has exactly one Gibbs measure $\mu$. It is symmetric and reflection positive, and $|\operatorname{Cov}_\mu(F,G)|\le\tfrac14\sum_{e,f}\delta^{\rm osc}_eF\,\bar D_{ef}\,\delta^{\rm osc}_fG$ for bounded local $F,G$.

*Proof.* Existence, symmetry and reflection positivity are as in Lemma 7. For uniqueness, use [RvH14, Corollary 2.6] with the trivial metric (the classical Dobrushin–Föllmer theorem [Fö82; Ge11, Thm 8.20]), whose matrix is $C^{\rm TV}\le\bar C^{\rm TV}$ with row sums at most $9\beta<1$. For the covariance, compare $\mu$ with its tilt $\mu_s=e^{sG}\mu/\mu(e^{sG})$. Its one-link laws are tilts of those of $\mu$, so $b_f\le\tanh(|s|\delta^{\rm osc}_fG/4)$ by Lemma 12. Divide the comparison bound by $|s|$ and let $s\to0$. ∎

*Proof of Theorem A.* Lemma 10 holds verbatim with Lemma 13 in place of Lemma 7, using oscillations in place of Lipschitz constants and bounded local $F$ (dense by definition of $\mathcal H$), and with $c=\beta/2$. Then $\gamma_s<1$ for some $w>2$ if and only if $\beta<1/9$, and the computation of Step 9 with $2/\beta$ in place of $4/\beta$ gives $\lambda_A$. At $\beta=1/109$, interval arithmetic at 40 digits gives $\gamma_s=0.99960206390\ldots<1$ and $\gamma_t=0.39781188081\ldots$ at $\lambda=179$, so $\lVert T|_{\Omega^\perp}\rVert\le1/179$ without floating point. The closed form gives $\lambda_A=179.08075\ldots$ ∎

## Checks

| Check | Method | Result | Status |
| --- | --- | --- | --- |
| Lemma W3(iv), $\sup_B\lvert Y\rvert^2\le T_1$ on $\kappa\in[0,2]$ | Arb, 80-bit balls, 169 $\kappa$-cells, 227,748 boxes, 2.6 s on one core | all cells pass; smallest margin $4.33\times10^{-7}$ at $\kappa\in[1.85,1.8625]$ near $r=0.98$, $t=-1$ | **numerical certificate**, used in the proof |
| Closed forms of Theorems A, A″ | Brent root of the time-weighted row sum against the closed form | $\lambda_A(1/109)=179.080751$, $\lambda''(1/109)=384.669444$, gap $5.952384$; $\lambda''(0.1)=\lambda_A(0.05)=18.8113$; $\lambda''(2\beta_\varphi)=\varphi^2$ | float check |
| Identities in Step 4 | $T_1$ three ways at $\kappa=0.3,4/3,2$; boundary datum of $\Phi$; $\Delta\Phi+e^{\kappa x_1}$ at interior points by finite differences; $\mathbb E_BY_1=\mathbb E_Bx_1-A=-(V_\perp-V_\parallel)/A$ and the flow identity for $g=x_1^2$, by $40\times60$ Gauss quadrature | agreement to $10^{-12}$; boundary residual $\le4\times10^{-16}$; Laplacian residual $\le8\times10^{-7}$ (finite-difference error); quadrature identities to $10^{-10}$ | float check |
| Size of $q$ | same quadrature | $q(0.3)=0.1237$, $q(4/3)=0.1034$, $q(2)=0.0842$; grid $\sup\lvert Y\rvert^2=0.0627,0.0662,0.0725$ against $T_1=0.1654,0.1450,0.1243$ | float check |
| Lemma 2 | `scipy.special.ive` ratio on $\kappa\in[10^{-3},400]$ (for smaller $\kappa$ the difference $\kappa^3/192$ is below double precision) | $\min(A-L)>0$, $A<\kappa/4$ | float check |

**Reproduction.** The folder `checks/strong-coupling-transfer-bound-for-4d-su2-lattice-yang-mills/` contains three files.

- `checks.py` reproduces the float rows in about 35 s. It needs NumPy and SciPy and is not part of any proof.
- `iso_cert.py` is the certificate script, with sha256 `59c7ba6494959d1e401c747341904746e75a1e02de57af096607030a23a33921`. It needs python-flint 0.9.0. Run `python iso_cert.py --k0 0 --kmax 2.0 --dk 0.0125 --nr 16 --nt 32 --out iso_cert_k2.json`, which took 2.6 s on one core. The script also writes the machine name and a scheduler field into its output, so remove those fields before publishing a rerun.
- `arb_certificate_summary.json` is the per-cell summary of the recorded run, with the run parameters, the source hash and, for each $\kappa$-cell, the certified upper bound on $\sup|Y|^2$, the lower bound on $T_1$ and the box count.

## Scope and remarks

**What is claimed.** Theorem A″ and Theorem A are statements in lattice units at fixed bare coupling. As $\beta\uparrow2/9$, $\ln\lambda''\to0$. The continuum limit of four-dimensional Yang–Mills requires $\beta\to\infty$, and the scaling window used in lattice simulations is near $\beta\approx2.3$–$2.6$, about ten times beyond $2/9$. A strong-coupling lattice gap is not a continuum mass gap, and nothing here bears directly on the continuum problem.

**What is ours and what is not.** The range $\beta<2/9$, the quarter bound, the time-weighted rate and the gauge-fixed ranges are prior work [BB26, Mih26]. Lemma 6 is also [Mih26, Thm 9.1], and the classical comparison and transfer-matrix theory is [Dob70, Fö82, RvH14, OS78, Lü77]. Our contributions are Lemma W3 with its certificate, the independent proof of the quarter bound on $|\theta|\le2$, and the complete assembly. Theorem A ($\beta<1/9$, TV route) was proved independently of [BB26, Mih26]. It is superseded and is retained only as a short proof with no computer step.

**Why the range stops at $2/9$.** At a configuration where the six staples of $e$ cancel, $\theta_e=0$ and $F(0,v)=\tfrac14$, so the chordal coefficient is at least $\beta m_{ef}/4$ [Mih26, §9.2 and Remark 10.12]. Lemma W3's strict improvement away from $\theta=0$ does not move this single-link ceiling. Its factor $\sqrt{1-\langle v,\hat\theta\rangle^2\kappa^2q}$ is a natural input for multi-step or block estimates, which we have not attempted.

**Gauge-fixed ranges (not reproduced here).** In axial gauge [Mih26, Cor. 10.11] and in a perfect-forest gauge [BB26; Mih26, Thm 10.10] each free link has fewer free neighbours, and the quarter bound on $|\theta|\le6\beta<2$ (which Lemma W3 also supplies) gives the ranges $\beta<2/7$ and $\beta<1/3$. At $\beta=1/109$ the axial bound $m\ge\operatorname{arccosh}(2/\beta-6)$ of [Mih26, Cor. 10.11] gives $\operatorname{arccosh}(212)=6.0497$, slightly above Theorem A″. [BB26] also claims $\beta<0.345$ by ball arithmetic. We have not checked that claim.

**A second route, not proved here.** A Poincaré inequality for the Wilson Gibbs measure follows from the chordal Dobrushin matrix by Wu's theorem [Wu06, Thm 2.2], with constant $[\lambda_*(1-\tfrac92\beta)]^{-1}$, where $\lambda_*$ is the infimum of the one-link spectral gaps. Combining it with an exact Gaussian-bridge identity for the Wilson temporal kernel gives a transfer gap of $5.748$ at $\beta=1/109$ if $\lambda_*=3$, which has been checked numerically but not proved. With the provable Bakry–Émery value $\lambda_*\ge2-6\beta$ the gap is $5.315$. Both are below Theorem A″. The bridge identity is not proved in this note, so these numbers are not claims of this note.

**Total-variation wall.** The exact one-link TV coefficient for one shared plaquette agrees numerically, to $3\times10^{-7}$, with $\mathbf L_1(\beta)/I_1(\beta)$ (modified Struve over modified Bessel). If that identification holds, single-site TV Dobrushin fails at $\beta_D=0.1310308$. This is numerical only and not used. The chordal metric is what passes this wall.

**How far from the true gap.** In the strong-coupling character expansion the leading connected plaquette–plaquette correlation at temporal distance $n$ is proportional to $u^{4n}$ with $u=I_2(\beta)/I_1(\beta)$. This suggests a lattice gap near $-4\ln u\approx24.3$ at $\beta=1/109$, about four times Theorem A″'s $5.95$. This is a heuristic, not a bound.

**Role of the specific numbers.** $\beta=1/109$ is one admissible coupling, and nothing depends on it. The golden couplings are where the binding spatial row closes exactly at $\lambda=\varphi^2$. The threshold $2/9$ comes from the neighbour count $18$ and the chordal constant $\tfrac14$: $18\cdot\tfrac14\cdot\beta<1$.

## References

- [BB26] D. Bhattacharjee and U. Bhattacharya, *Lattice Yang-Mills theory: spacing-uniform obstructions, the mass gap up to the Dobrushin ceiling and in a forest gauge, and Lean certificate*, version 3.2.0, Zenodo (20 Oct 2026), doi:10.5281/zenodo.23487516. Software archive with three manuscripts and a Lean 4/Mathlib certificate; no arXiv version found. Statements here are taken from the record text.
- [Dob70] R. L. Dobrushin, *Prescribing a system of random variables by conditional distributions*, Theory Probab. Appl. 15 (1970) 458–486. Theorem 3 is the comparison theorem in a general metric.
- [Fö82] H. Föllmer, *A covariance estimate for Gibbs measures*, J. Funct. Anal. 46 (1982) 387–395.
- [Ge11] H.-O. Georgii, *Gibbs Measures and Phase Transitions*, 2nd ed., de Gruyter, Berlin, 2011.
- [Lü77] M. Lüscher, *Construction of a selfadjoint, strictly positive transfer matrix for Euclidean lattice gauge theories*, Commun. Math. Phys. 54 (1977) 283–292, doi:10.1007/BF01614090.
- [Mih26] A. Mihajlovic, *SU(2) Yang-Mills: Spectral Bounds, Vacuum Concentration, and Criteria for the Continuum Limit*, arXiv:2611.11534 (v1, 8 Nov 2026). Theorem and section numbers refer to v1.
- [OS78] K. Osterwalder and E. Seiler, *Gauge field theories on a lattice*, Ann. Phys. 110 (1978) 440–471.
- [RvH14] P. Rebeschini and R. van Handel, *Comparison theorems for Gibbs measures*, J. Stat. Phys. 157 (2014) 234–281, doi:10.1007/s10955-014-1087-7, arXiv:1308.4117. Corollary 2.6 is stated for lower-semicontinuous metrics on Polish site spaces and reduces to the classical theorem for the trivial metric.
- [SZZ23] H. Shen, R. Zhu and X. Zhu, *A stochastic analysis approach to lattice Yang–Mills at strong coupling*, Commun. Math. Phys. 400 (2023) 805–851, doi:10.1007/s00220-022-04609-1, arXiv:2204.12737.
- [Wu06] L. Wu, *Poincaré and transportation inequalities for Gibbs measures under the Dobrushin uniqueness condition*, Ann. Probab. 34 (2006) 1960–1989, arXiv:math/0611635.
