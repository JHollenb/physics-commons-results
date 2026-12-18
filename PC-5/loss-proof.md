# Semiclassical information loss in the evaporating RST black hole: an operator-algebraic loss theorem

## Abstract

In the Russo–Susskind–Thorlacius (RST) model of two-dimensional dilaton gravity with $N$ free scalars, a black hole formed by an incoming shock evaporates completely at large $N$, and the semiclassical geometry is known in closed form. We drop a qubit "diary" into the black hole after the shock and ask what the outgoing radiation collected before the evaporation endpoint receives. We prove that the semiclassical diary channel into the algebra $\mathcal M$ of outgoing currents collected up to any pre-endpoint cut is a replacement channel: every diary input gives the same state on $\mathcal M$. We then prove that the same holds for every causal channel into $\mathcal M$ that satisfies any one of four hypotheses: (H1) its mean output is dominated by a multiple of the vacuum; (H2) its mean output has a finite exponential moment of the incoming translation generator; (H3) it is the one-particle restriction of a Gaussian channel whose empty-input output is the vacuum; (H4) it is a localized late writer that leaves both outgoing integration constants of the RST dilaton unchanged. We also prove that every localized excitation violates H1 and H2, give an explicit lower bound on the mean energy that any exact decoder on $\mathcal M$ requires from a localized late writer, and list what a recovering mechanism must change. The result is a rigorous operator-algebraic form of the Hawking–RST semiclassical loss on a declared algebra. It does not test the island prescription.

## Problem

Hawking's calculation implies that information thrown into an evaporating black hole is not returned in the semiclassical radiation [Hawking 1975; Hawking 1976]. Two-dimensional dilaton gravity with $N$ conformal matter fields makes the semiclassical problem exactly solvable: the CGHS model [Callan, Giddings, Harvey, Strominger 1992] and its RST modification [Russo, Susskind, Thorlacius 1992] give closed-form evaporating geometries with a well-defined endpoint. Hartman, Shaghoulian and Strominger showed that the island rule applied to this model gives a Page curve for the fine-grained entropy of the radiation [Hartman, Shaghoulian, Strominger 2020].

We ask a sharper, channel-level question. Write a qubit into the infalling matter after the black hole has formed. Consider the von Neumann algebra $\mathcal M$ of outgoing matter currents collected at future null infinity before some retarded time $u_0$ earlier than the endpoint. What is the channel from the qubit to states on $\mathcal M$? Which modifications of that channel, acting on the same algebra, are still forced to lose the qubit, and what must any recovering modification change?

## Main result

Notation is fixed in the next section. In brief: $v$ is the incoming affine coordinate, $\mathcal A(I)$ is the von Neumann algebra of incoming currents smeared in an interval $I$ of the $v$ line, $\Omega$ is the incoming vacuum with state $\omega$, and $H\ge0$ generates translations of $v$. The collected algebra at a pre-endpoint cut is $\mathcal M=\mathcal A((-\infty,v_c))$, and $\mathcal B=\mathcal A(I_{\mathcal B})\subset\mathcal M$ is the algebra of a nonempty bounded open interval $I_{\mathcal B}\subset(-\infty,v_c)$ of radiation recorded before the diary is written. A **diary channel** is a positive trace-preserving linear map $\mathcal N$ from qubit density matrices to normal states on $\mathcal M$. It is **causal** if $\mathcal N(\rho)|_{\mathcal B}$ does not depend on $\rho$, and a **replacement channel** if $\mathcal N(\rho)=\mathcal N(I/2)$ for all $\rho$.

**Theorem A (the semiclassical channel).** In the RST geometry of an incoming shock with $P\ge\tfrac14$, let the diary be written by any operation localized in a bounded interval $K$ of the incoming line after the shock. For every cut $u_0$ before the endpoint, the collected algebra is $\mathcal M=\mathcal A((-\infty,v_c))$ with $v_c=-\ln[4(P+e^{-u_0})]<0$, and every diary input restricts to $\omega$ on $\mathcal M$. The joint state of an untouched reference qubit and $\mathcal M$ is $I/2\otimes\omega$, and every decoder has Bell fidelity $1/4$.

**Theorem B (four routes to loss).** Let $\mathcal N$ be a causal diary channel into $\mathcal M$. Each of the following hypotheses implies that $\mathcal N$ is a replacement channel.

- **(H1) Vacuum domination.** $\mathcal N(I/2)\le C\omega$ on $\mathcal M$ for some finite $C$.
- **(H2) Exponential energy tail.** $\mathcal N(I/2)$ is the restriction to $\mathcal M$ of a density operator $\bar\rho$ on the full incoming Hilbert space with $\operatorname{Tr}(\bar\rho\,e^{2aH})<\infty$ for some $a>0$.
- **(H3) Gaussian with an unchanged empty input.** $\mathcal N$ is the restriction to the one-particle code $\{|10\rangle,|01\rangle\}$ of a normal Gaussian channel from two oscillators to $\mathcal M$ whose output on the empty input $|00\rangle$ is $\omega$.
- **(H4) Both outgoing dilaton constants kept.** $\mathcal N$ is implemented by a normal writer that acts on the diary and on the outgoing radiation of a late retarded-time window $J\subset(-\infty,u_0)$, so that its Kraus operators lie in $B(\mathbb C^2)\bar\otimes\mathcal A(I)$ with $I=p(J)$ bounded and disjoint from $I_{\mathcal B}$; its mean output has finite energy; and it leaves both outgoing integration constants of the RST field $\Omega$ after the window unchanged. In this case every output equals $\omega$.

The semiclassical channel of Theorem A satisfies H1 with $C=1$.

**Lemma C (what H1 and H2 can see).** Let $\nu$ be a normal state on $\mathcal M$ with $\nu|_{\mathcal B}=\omega|_{\mathcal B}$. If $\nu\le C\omega$ for some $C$, or $\nu$ has a density extension with a finite positive exponential moment of $H$, then $\nu=\omega$. Consequently every normal operation whose Kraus operators lie in $\mathcal A(I)$, for a bounded interval $I\subset(-\infty,v_c)$ disjoint from $I_{\mathcal B}$, either leaves the state on $\mathcal M$ equal to $\omega$ or violates both H1 and H2, for every constant $C$, every $a>0$ and every density extension.

**Proposition D (the energy cost of a successful late writer).** Let a writer act on the diary and on $\mathcal A(I)$ with $I=(a,b)\subset(-\infty,v_c)$, with the diary maximally entangled with an untouched reference qubit. If some decoder on $\mathcal M$ reaches Bell fidelity $F$, then the mean incoming energy satisfies

$$
\bar E:=\operatorname{Tr}(\bar\rho_{\rm out}H)\ \ge\ \frac{1-\tfrac12\bigl(\sqrt F+\sqrt{3(1-F)}\bigr)}{\alpha\,(v_c-a)},\qquad \alpha=\sup_{x>0}\frac{1-\cos x}{x}=0.7246113538,
$$

where $\bar\rho_{\rm out}$ is the mean output. For exact recovery, $F=1$, this reads $\bar E\ge0.6900250698/(v_c-a)$. In the RST variables $\bar E=A+PB$, where $A$ and $B$ are the changes in the two outgoing integration constants of $\Omega$ defined in Lemma 5.

**Corollary E (what recovery requires).** A mechanism that returns any diary contrast at a pre-endpoint cut must do at least one of the following.

1. Use an output algebra strictly larger than $\mathcal M$, for example a boundary record, an independent output factor, a gravitationally dressed operator outside $\mathcal M$, or the island algebra of the island prescription.
2. Change the state on $\mathcal M$ beyond all four hypotheses: the mean output is not dominated by any multiple of $\omega$, every density extension has divergent exponential energy moments, a Gaussian realization changes the empty-input state, and a localized late writer changes at least one outgoing integration constant of $\Omega$, with $A+PB\ge0.690/(v_c-a)$ for exact recovery.

In the original semiclassical solution with a pure shock, no escaping pre-endpoint outgoing ray meets the critical curve $\Omega=1/4$ after the shock, so there is no reflecting boundary that could return post-shock matter to the collected radiation; the margin along the ray at retarded time $u$ is $M-\tfrac14\ln(1+Pe^u)>0$ (Lemma 1).

## Setup and notation

### The RST model

We use the conventions of Hartman, Shaghoulian and Strominger (HSS), with the RST coupling $\lambda=1$. The action is the CGHS action with the Polyakov anomaly term of $N$ conformal scalars and the RST counterterm,

$$
S=\frac1{2\pi}\int d^2x\sqrt{-g}\Bigl[e^{-2\phi}\bigl(R+4(\nabla\phi)^2+4\bigr)-\frac N{24}\phi R\Bigr]-\frac N{96\pi}\int d^2x\sqrt{-g}\,R\,\square^{-1}R+S_{\rm matter},
$$

where $S_{\rm matter}$ is the action of $N$ free massless scalars $f_1,\dots,f_N$ [HSS Eqs. (2.1), (2.4)]. In conformal gauge $ds^2=-e^{2\rho}dx^+dx^-$, HSS define $\Omega=\tfrac{12}Ne^{-2\phi}+\tfrac12\phi-\tfrac14\ln\tfrac{48}N$ and $\chi=\tfrac{12}Ne^{-2\phi}+\rho-\tfrac12\phi+\tfrac14\ln\tfrac3N$ [HSS Eq. (2.8)]. In the large-$N$ limit with $\Omega,\chi$ fixed, the semiclassical equations in Kruskal gauge $\chi=\Omega$ are [HSS Eqs. (2.10)–(2.15)]

$$
\Omega\ge\tfrac14,\qquad \partial_+\partial_-\Omega=-1,\qquad \partial_\pm^2\Omega=-T^f_{\pm\pm}-t_\pm .
$$

Here $T^f_{\pm\pm}=\kappa\,\mathcal T_{\pm\pm}$ is the expectation value of the matter stress tensor, a fixed positive multiple $\kappa$ of the canonical stress $\mathcal T_{\pm\pm}$ (in HSS normalization $\kappa=12\pi/N$), and $t_\pm(x^\pm)$ are the anomaly functions fixed by the choice of matter vacuum. For the vacuum of the asymptotically flat coordinates $\sigma^\pm$, defined by $x^+=e^{\sigma^+}$ and $x^-=-e^{-\sigma^-}$, one has $t_\pm=-1/(4(x^\pm)^2)$ [HSS Eqs. (2.20), (2.21)]. The curve $\Omega=\tfrac14$ is the edge of spacetime. Where it is timelike, the matter obeys reflecting boundary conditions; where it is spacelike, it is the singularity [RST; HSS Sec. 2].

We take these equations from RST and HSS and do not rederive them. Everything below uses only the explicit solutions, the reflecting boundary condition, and the free-field structure of the matter.

### The evaporating solution

The linear dilaton vacuum is $\Omega_0=-x^+x^--\tfrac14\ln(-4x^+x^-)$, with edge $-4x^+x^-=1$, a static timelike line in $\sigma^\pm$ [HSS Eq. (2.18)]. Let classical incoming matter with stress $T^f_{++}\ge0$ be supported in $x^+\ge1$, with $P=\int T^f_{++}dx^+$ and $M=\int x^+T^f_{++}dx^+$. After all of it has fallen in,

$$
\Omega=-x^+(x^-+P)+M-\tfrac14\ln(-4x^+x^-).
$$

One checks directly that $\partial_+\partial_-\Omega=-1$, $\partial_-^2\Omega=1/(4(x^-)^2)=-t_-$, and $\partial_+^2\Omega=1/(4(x^+)^2)=-t_+$ after the matter. For a shock $T^f_{++}=M\delta(x^+-1)$ one has $P=M$, which is HSS Eq. (2.28). The endpoint, where the singularity $\Omega=\tfrac14$ meets the apparent horizon $\partial_+\Omega=0$, is

$$
x^-_E=-\frac{P}{1-e^{-4M}},\qquad x^+_E=\frac{e^{4M}-1}{4P},
$$

obtained by solving $\partial_+\Omega=-(x^-+P)-1/(4x^+)=0$ and $\Omega=\tfrac14$ [HSS Eq. (2.31) at $P=M$]. The outgoing affine coordinate at future null infinity after the matter has fallen in is $u$, with $x^-+P=-e^{-u}$ [HSS Eq. (2.36)]. The endpoint is at $u_E=\ln[(e^{4M}-1)/P]$. The incoming affine coordinate is $v=\sigma^+=\ln x^+$.

### Matter fields and the ray map

Each scalar is conformally coupled in two dimensions, so in conformal gauge it obeys $\partial_+\partial_-f_k=0$ whatever the metric. Hence $f_k=f_k^{\rm in}(x^+)+f_k^{\rm out}(x^-)$ in the physical region, and the reflecting condition on a timelike edge $x^+=b(x^-)$ gives $f_k^{\rm out}(x^-)=\mp f_k^{\rm in}(b(x^-))$, with the upper sign for Dirichlet and the lower for Neumann. The sign plays no role below. Define the incoming currents $j_k(v)=\partial_vf_k^{\rm in}$ and outgoing currents $j^{\rm out}_k(u)=\partial_uf_k^{\rm out}$.

**Ray map.** For $u<u_E$ define $p(u)=-\ln[4(P+e^{-u})]$. It is a smooth increasing bijection from $\mathbb R$ onto $(-\infty,-\ln4P)$, with $p'(u)=(1+Pe^u)^{-1}$.

### The incoming current algebra

We use the standard vacuum representation of $N$ free chiral currents on the $v$ line [Bratteli, Robinson, Sec. 5.2]. For real test functions $f\in C_c^\infty(\mathbb R,\mathbb R^N)$ there are unitary Weyl operators $W(f)=e^{ij(f)}$, $j(f)=\sum_k\int f_kj_k\,dv$, on a Hilbert space $\mathcal H$ with the following properties.

- **(V1) Weyl relations.** $W(f)W(g)=e^{-\frac i2s(f,g)}W(f+g)$ with $s(f,g)=c\sum_k\int f_kg_k'\,dv$ for a constant $c>0$ fixed by the normalization of the scalars. If $\operatorname{supp}f\cap\operatorname{supp}g=\varnothing$ then $s(f,g)=0$ and $W(f),W(g)$ commute.
- **(V2) Vacuum.** There is a unit vector $\Omega$, cyclic for $\{W(f)\}$, with $\omega(W(f))=\langle\Omega,W(f)\Omega\rangle=e^{-\|f\|^2/2}>0$, where $\|f\|^2=\tfrac c{2\pi}\sum_k\int_0^\infty k|\hat f_k(k)|^2dk$ and $\hat f(k)=\int f(v)e^{ikv}dv$.
- **(V3) Positive energy.** There is a self-adjoint $H\ge0$ with $e^{itH}W(f)e^{-itH}=W(f(\cdot-t))$, $H\Omega=0$, and $\ker H=\mathbb C\Omega$.

For a real test function $f$ and $f_t(v)=f(v-t)$, put $d\mu_f(k)=(c/\pi) k\sum_j|\hat f_j(k)|^2\,dk$ for $k>0$. Parseval gives $s(f,f_t)=\int\sin(kt)\,d\mu_f(k)$. Differentiating $\omega(W(-af)W(bf_t))$ at $a=b=0$, the Gaussian in (V2) gives the real part $\tfrac12\int\cos(kt)\,d\mu_f(k)$ and the Weyl phase in (V1) gives the imaginary part $\tfrac12\int\sin(kt)\,d\mu_f(k)$. The resulting two-point function is $\tfrac12\int e^{ikt}\,d\mu_f(k)$, consistent with the positive generator in (V3). We thank Xinglang Zhang and Zhiqing Cui for identifying and correcting the vacuum normalization and coherent-state phase in their [community review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2716).

In the Fock realization, $\mathcal H$ is the Fock space over $L^2(\mathbb R_+,\mathbb C^N)$, $H$ is the second quantization of multiplication by $k$, and all three properties are standard. For an open set $I$, $\mathcal A(I)=\{W(f):\operatorname{supp}f\subset I\}''$. By (V1), $\mathcal A(I)$ and $\mathcal A(I')$ commute when $I\cap I'=\varnothing$, and the finite linear span of $\{W(f):\operatorname{supp}f\subset I\}$ is a $*$-algebra that is weakly dense in $\mathcal A(I)$. Every $W(f)$ with $f$ compactly supported is, up to a phase, a finite product of Weyl operators with arbitrarily short supports, by a partition of unity and (V1). The **mean energy** of a density operator $\rho$ is $\operatorname{Tr}(\rho H)\in[0,\infty]$.

### The cut, the collected algebra and channels

Fix a cut $u_0<u_E$, equivalently $x^-_0=-P-e^{-u_0}$, and put $v_c=p(u_0)$. The **collected algebra** is the algebra of outgoing currents smeared with test functions supported in $u<u_0$. By Lemma 1 below it equals $\mathcal M=\mathcal A((-\infty,v_c))$. Fix a nonempty bounded open interval $I_{\mathcal B}\subset(-\infty,v_c)$ of radiation recorded before the diary is written, and put $\mathcal B=\mathcal A(I_{\mathcal B})$.

The **Bell fidelity** of a diary channel is $F=\sup_{\mathcal D}\langle\Phi|(\mathrm{id}\otimes\mathcal D)(\sigma_{A\mathcal M})|\Phi\rangle$, where $\sigma_{A\mathcal M}$ is the joint state of a reference qubit $A$ and $\mathcal M$ when the diary starts maximally entangled with $A$, $|\Phi\rangle=(|00\rangle+|11\rangle)/\sqrt2$, and $\mathcal D$ runs over channels from normal states of $\mathcal M$ to qubit states. For a replacement channel $\sigma_{A\mathcal M}=I/2\otimes\nu$, so $F=\langle\Phi|I/2\otimes\mathcal D(\nu)|\Phi\rangle=1/4$.

### Diary writes

A **diary write localized in $K$** is a normal channel on $B(\mathbb C^2)\bar\otimes B(\mathcal H)$ whose Kraus operators lie in $B(\mathbb C^2)\bar\otimes\mathcal A(K)$. The diary channel it defines is $\rho\mapsto\operatorname{Tr}_{\rm diary}[\mathcal W(\rho\otimes|\Omega\rangle\langle\Omega|)]$ restricted to $\mathcal M$. The semiclassical geometry depends on the matter only through the mean stress. A write is **stress matched** if the mean incoming stress it produces does not depend on the diary input, so that a single background serves every input; that background includes the input-independent mean stress of the diary in $P$ and $M$.

*Example (a stress-matched exact encoder).* Pick two identical species, a bounded interval $I$, and real test functions $f,g$ supported in $I$ with $c\int fg'\,dv=1$. For species $k=1,2$ the operators $q_k=j_k(f)$, $p_k=j_k(g)$ satisfy $[q_k,p_k]=i$ and generate a regular representation of one canonical pair, so by the Stone–von Neumann theorem the von Neumann algebra they generate is a type I factor $\mathcal F_k\cong B(L^2(\mathbb R))$ inside $\mathcal A(I)$ [Bratteli, Robinson, Sec. 5.2]. In the number basis of $a_k=(q_k+ip_k)/\sqrt2$ define isometries $V_{\rm e}|n\rangle=|2n\rangle$ and $V_{\rm o}|n\rangle=|2n+1\rangle$ in $\mathcal F_k$, and put $W_0=V_{\rm o}^{(1)}V_{\rm e}^{(2)}$, $W_1=V_{\rm e}^{(1)}V_{\rm o}^{(2)}$. Then $W_i^\dagger W_j=\delta_{ij}I$ because $V_{\rm e}^\dagger V_{\rm o}=0$. The map $\rho\mapsto\sum_{ij}\rho_{ij}W_i|\Omega\rangle\langle\Omega|W_j^\dagger$ is a write localized in $I$. Let $S$ be the unitary exchanging species 1 and 2; it fixes $\Omega$ and maps $W_0$ to $W_1$. For any quadratic form $Q=Q_1+Q_2+Q_{\rm rest}$ that is a sum of single-species forms with $SQS^\dagger=Q$, such as the species-summed stress smeared with any test function, one has $\langle W_0\Omega,QW_1\Omega\rangle=0$, because the species-2 factor gives $V_{\rm e}^{(2)\dagger}V_{\rm o}^{(2)}=0$ against $Q_1$, the species-1 factor gives $V_{\rm o}^{(1)\dagger}V_{\rm e}^{(1)}=0$ against $Q_2$, and $W_0^\dagger W_1=0$ against $Q_{\rm rest}$; and $\langle W_1\Omega,QW_1\Omega\rangle=\langle W_0\Omega,S^\dagger QSW_0\Omega\rangle=\langle W_0\Omega,QW_0\Omega\rangle$. So whenever these matrix elements are finite the mean stress is input independent. We assert, without proof here, that they are finite for smooth compactly supported $f,g$. Placed in $K$, this encoder gives a stress-matched write. Placed in a late interval $I\subset(-\infty,v_c)$, it gives an exact causal channel on $\mathcal M$: the matrix units $W_iW_j^\dagger\in\mathcal A(I)\subset\mathcal M$ decode it.

### Gaussian channels

Let two oscillators carry the diary rails, with displacement operators $D_r(z)=e^{za_r^\dagger-\bar za_r}$ for $r=0,1$, empty state $|00\rangle$ and one-particle code $|10\rangle,|01\rangle$. A **normal Gaussian channel** from the oscillators to $\mathcal M$ is a normal unital completely positive map $\Phi:\mathcal M\to B(\ell^2\otimes\ell^2)$ (Heisenberg picture) with $\Phi(W(f))=G(f)\,D_0(z_0(f))D_1(z_1(f))$ for every Weyl operator of $\mathcal M$, with $G(f),z_0(f),z_1(f)\in\mathbb C$. Its diary channel is the Schrödinger dual restricted to density matrices on the code.

### Outgoing stress and the dilaton constants

For the writer of H4 or Proposition D, let $\bar\rho_{\rm out}$ be the mean output density operator on $\mathcal H$ (diary maximally mixed) and assume $\operatorname{Tr}(\bar\rho_{\rm out}H)<\infty$. Let $\delta\bar{\mathcal T}_{vv}(v)$ be its incoming energy density, the expectation of the normal-ordered stress $\tfrac1{2c}\sum_k{:}j_k^2{:}$, and let $\delta\bar{\mathcal T}_{uu}$ and $\delta\bar{\mathcal T}_{YY}$ be the change of the mean outgoing stress in the coordinates $u$ and $Y=x^-+P=-e^{-u}$. Define

$$
A=\int\delta\bar{\mathcal T}_{uu}\,du,\qquad B=\int e^u\,\delta\bar{\mathcal T}_{uu}\,du .
$$

## Proof

**Lemma 1 (ray map and margin).** In the solution above with a pure shock at $x^+=1$ and $P\ge\tfrac14$, let $u<u_E$. The outgoing ray $x^-=-P-e^{-u}$ starts on the static edge $-4x^+x^-=1$ at $x^+=e^{p(u)}<1$, and along it $\Omega>\tfrac14$ for all larger $x^+$. For $x^+\ge1$,

$$
\Omega-\tfrac14\ \ge\ M-\tfrac14\ln(1+Pe^u)\ >\ 0 .
$$

Consequently $j^{\rm out}(g)=\mp j(g\circ p^{-1})$ for every test function $g$ supported in $(-\infty,u_E)$, and the collected algebra at the cut $u_0$ is $\mathcal M=\mathcal A((-\infty,v_c))$ with $v_c=p(u_0)$.

*Proof.* The hypothesis $P\ge\tfrac14$ holds in every example below. Put $c=-P-e^{-u}$, so $c<x^-_E<-P\le-\tfrac14$. The ray meets the vacuum edge $-4x^+c=1$ at $x^+=-1/(4c)=e^{p(u)}<1$, so the reflection happens in the vacuum region before the shock. Between the edge and the shock, $\Omega=\tfrac14(s-\ln s)$ with $s=-4x^+c\ge1$, and $s-\ln s>1$ for $s>1$. For $x^+\ge1$, $\Omega(x^+)=-x^+(c+P)+M-\tfrac14\ln(-4x^+c)$ has $\partial_+\Omega=-(c+P)-1/(4x^+)$, which vanishes only at $x^+_\ast=-1/(4(c+P))=e^u/4$, and $\partial_+^2\Omega=1/(4(x^+)^2)>0$. So $\Omega\ge\Omega(x^+_\ast)$ for all $x^+>0$, and since $-x^+_\ast(c+P)=\tfrac14$ and $-4x^+_\ast c=1+Pe^u$, $\Omega(x^+_\ast)=\tfrac14+M-\tfrac14\ln(1+Pe^u)$. This is positive exactly when $u<u_E$. So the ray runs from the edge to future null infinity inside $\Omega>\tfrac14$ and never meets the singularity. Along it $f^{\rm out}_k(c)=\mp f^{\rm in}_k(e^{p(u)})$. Differentiating in $u$ gives $j^{\rm out}_k(u)=\mp p'(u)j_k(p(u))$, and the change of variables $v=p(u)$ gives $\int g(u)j^{\rm out}_k(u)du=\mp\int g(p^{-1}(v))j_k(v)dv$. Since $p$ is a diffeomorphism of $(-\infty,u_0)$ onto $(-\infty,v_c)$, the outgoing Weyl operators with test functions supported in $u<u_0$ are exactly the incoming Weyl operators with test functions supported in $v<v_c$. $\square$

For a pure shock the condition $u<u_E$ is the whole pre-endpoint range. With additional nonnegative incoming stress the same computation applies after all matter has fallen in; before that, one checks $\Omega>\tfrac14$ along the ray with the partial moments $P(x^+),M(x^+)$ in place of $P,M$, which gives the sufficient condition $e^{4M(x^+)}\bigl(1+P(x^+)/c\bigr)>1$ for all $x^+$. The diary's mean stress enters only here and in the values of $P,M$.

**Proof of Theorem A.** The diary interval $K$ lies after the shock, in $v>0$, while $v_c<-\ln4P<0$. Let $\mathcal W$ have Kraus operators $K_m\in B(\mathbb C^2)\bar\otimes\mathcal A(K)$. By (V1), $\mathcal A(K)$ commutes with $\mathcal M$, so each $K_m$ commutes with $I\otimes X$ for $X\in\mathcal M$. Hence

$$
\operatorname{Tr}\bigl[\mathcal W(\rho\otimes|\Omega\rangle\langle\Omega|)(I\otimes X)\bigr]=\sum_m\operatorname{Tr}\bigl[(\rho\otimes|\Omega\rangle\langle\Omega|)K_m^\dagger K_m(I\otimes X)\bigr]=\omega(X).
$$

The same computation with an untouched reference factor gives the joint state $I/2\otimes\omega$, hence $F=1/4$. Since every output equals $\omega$, H1 holds with $C=1$. $\square$

**Lemma 2 (commutant representative).** Let $\Psi$ be a vector in a Hilbert space carrying a normal representation $\pi$ of $\mathcal M$, let $\mathcal K=\overline{\pi(\mathcal M)\Psi}$, and let $\nu$ be a positive functional on $\mathcal M$ with $\nu(X^\dagger X)\le C\|\pi(X)\Psi\|^2$ for all $X$. Then there is $T_\nu\in\pi(\mathcal M)'|_{\mathcal K}$ with $0\le T_\nu\le C$ and $\nu(X)=\langle T_\nu\Psi,\pi(X)\Psi\rangle$.

*Proof.* By Cauchy–Schwarz for $\nu$, $|\nu(X^\dagger Y)|\le C\|\pi(X)\Psi\|\|\pi(Y)\Psi\|$, so $(\pi(X)\Psi,\pi(Y)\Psi)\mapsto\nu(X^\dagger Y)$ is a well-defined bounded positive sesquilinear form on the dense subspace $\pi(\mathcal M)\Psi$ of $\mathcal K$. Let $T_\nu$ be its operator, $0\le T_\nu\le C$. For $Z\in\mathcal M$, $\langle\pi(X)\Psi,T_\nu\pi(Z)\pi(Y)\Psi\rangle=\nu(X^\dagger ZY)=\nu((Z^\dagger X)^\dagger Y)=\langle\pi(X)\Psi,\pi(Z)T_\nu\pi(Y)\Psi\rangle$, so $T_\nu$ commutes with $\pi(\mathcal M)$ on $\mathcal K$. Taking $X=I$ gives the formula. $\square$

**Lemma 3 (analytic continuation).** Let $\mathcal E$ be a Hilbert space, $\Psi\in\mathcal H\otimes\mathcal E$ with $\|e^{a(H\otimes I)}\Psi\|<\infty$ for some $a>0$, and $\chi\in\mathcal H\otimes\mathcal E$. If $\langle\chi,(W(f)\otimes I)\Psi\rangle=0$ for every $f$ supported in $I_{\mathcal B}$, then $\langle\chi,(W(f)\otimes I)\Psi\rangle=0$ for every $f\in C_c^\infty(\mathbb R,\mathbb R^N)$. In particular ($\mathcal E=\mathbb C$, $\Psi=\Omega$, $H\Omega=0$) the vacuum is cyclic for $\mathcal B$ (Reeh–Schlieder property).

*Proof.* Write $H$ for $H\otimes I$ and $X_t=e^{itH}Xe^{-itH}$. Fix $f\in C_c^\infty$ and write $W(f)$, up to a phase, as $W(f_1)\cdots W(f_n)$ with each $\operatorname{supp}f_j$ an interval shorter than $I_{\mathcal B}$. Define $F(\mathbf t)=\langle\chi,W(f_1)_{t_1}\cdots W(f_n)_{t_n}\Psi\rangle$ for $\mathbf t\in\mathbb R^n$. By (V3), $W(f_j)_{t_j}=W(f_j(\cdot-t_j))$, so there is a nonempty open box $U\subset\mathbb R^n$ on which every translated support lies in $I_{\mathcal B}$; there the product is, up to a phase, a Weyl operator supported in $I_{\mathcal B}$, and $F=0$ on $U$.

Fix $\mathbf t$ and a strictly ordered direction $0<q_1<\dots<q_n$. Writing the product as $e^{it_1H}W(f_1)e^{i(t_2-t_1)H}W(f_2)\cdots W(f_n)e^{-it_nH}\Psi$ and replacing $\mathbf t$ by $\mathbf t+z\mathbf q$, every exponential to the left of $W(f_n)$ becomes $e^{i(\cdot)H}e^{-\operatorname{Im}z\,(q_{j+1}-q_j)H}$ (or $e^{-\operatorname{Im}z\,q_1H}$), a contraction holomorphic in $\operatorname{Im}z>0$ because $H\ge0$. The last factor $e^{-i(t_n+zq_n)H}\Psi$ is holomorphic in $0<\operatorname{Im}z<a/q_n$ and continuous up to $\operatorname{Im}z=0$, because $\|e^{sH}\Psi\|\le\|e^{aH}\Psi\|$ for $0\le s\le a$. So $G(z)=F(\mathbf t+z\mathbf q)$ is holomorphic in the strip $0<\operatorname{Im}z<a/q_n$ and continuous up to the real axis. If $G$ vanishes on an open real segment, Schwarz reflection across that segment and the identity theorem give $G\equiv0$, hence $F=0$ on the whole line $\mathbf t+\mathbb R\mathbf q$.

Starting from $U$, this shows $F=0$ on the open set $U+\mathbb R\mathbf q^{(1)}$. Repeating with ordered directions $\mathbf q^{(k)}=(1,2,\dots,n)+\tfrac12\mathbf e_k$, $k=1,\dots,n$, which are strictly ordered and linearly independent, gives $F=0$ on $U+\operatorname{span}\{\mathbf q^{(k)}\}=\mathbb R^n$. At $\mathbf t=0$ this is $\langle\chi,(W(f)\otimes I)\Psi\rangle=0$. For $\Psi=\Omega$, a vector orthogonal to $\mathcal B\Omega$ is then orthogonal to every $W(f)\Omega$, hence zero by (V2). $\square$

**Proof of Theorem B under H1.** Let $\nu_\rho=\mathcal N(\rho)$. Since $\rho\le I=2\cdot\tfrac I2$ and $\mathcal N$ is positive, $\nu_\rho\le2\mathcal N(I/2)\le2C\omega$. Apply Lemma 2 with $\Psi=\Omega$; by Lemma 3, $\mathcal K=\mathcal H$. For two inputs, $\chi=(T_{\nu_\rho}-T_{\nu_{\rho'}})\Omega$ satisfies $\langle\chi,X\Omega\rangle=\nu_\rho(X)-\nu_{\rho'}(X)$ for $X\in\mathcal M$, which vanishes on $\mathcal B$ by causality. By Lemma 3, $\chi\perp\mathcal B\Omega$, which is dense, so $\chi=0$ and $\nu_\rho=\nu_{\rho'}$ on $\mathcal M$. $\square$

**Proof under H2.** Purify $\bar\rho$ as $\Psi\in\mathcal H\otimes\overline{\mathcal H}$, so that $\langle\Psi,(X\otimes I)\Psi\rangle=\mathcal N(I/2)(X)$ and $\|e^{a(H\otimes I)}\Psi\|^2=\operatorname{Tr}(\bar\rho e^{2aH})<\infty$. With $\pi(X)=X\otimes I$, each output satisfies $\nu_\rho\le2\mathcal N(I/2)$, so Lemma 2 gives $T_{\nu_\rho}$ on $\mathcal K=\overline{\pi(\mathcal M)\Psi}$ and $\nu_\rho(X)-\nu_{\rho'}(X)=\langle\chi,(X\otimes I)\Psi\rangle$ with $\chi=(T_{\nu_\rho}-T_{\nu_{\rho'}})\Psi$. This vanishes for $X\in\mathcal B$. Lemma 3 extends the vanishing to every $W(f)$ with $\operatorname{supp}f\subset(-\infty,v_c)$, and $X\mapsto\langle\chi,(X\otimes I)\Psi\rangle$ is weakly continuous, so it vanishes on $\mathcal M$. $\square$

**Proof under H3.** Put $\omega_0(f)=\langle00|\Phi(W(f))|00\rangle$. By hypothesis $\omega_0(f)=\omega(W(f))>0$. For one oscillator, $D(z)=e^{-|z|^2/2}e^{za^\dagger}e^{-\bar za}$ gives $\langle0|D(z)|0\rangle=e^{-|z|^2/2}$, $\langle1|D(z)|0\rangle=ze^{-|z|^2/2}$, $\langle0|D(z)|1\rangle=-\bar ze^{-|z|^2/2}$ and $\langle1|D(z)|1\rangle=(1-|z|^2)e^{-|z|^2/2}$. With $z=(z_0,z_1)^{\mathsf T}$ and $P_1$ the projection onto the code, this yields

$$
P_1\Phi(W(f))P_1=\omega_0(f)\bigl[I_2-z(f)z(f)^\dagger\bigr],\qquad \langle i|\Phi(W(f))|00\rangle=\omega_0(f)z_i(f),
$$

where $|i\rangle\in\{|10\rangle,|01\rangle\}$. For $f$ supported in $I_{\mathcal B}$, causality says $\langle\psi|\Phi(W(f))|\psi\rangle$ is the same for every unit code vector $\psi$, so the $2\times2$ compression is scalar. Then $z(f)z(f)^\dagger$, a matrix of rank at most one, is scalar, which forces $z(f)=0$. So $\langle i|\Phi(W(f))|00\rangle=0$ for early $f$.

Let $\Phi(X)=V^\dagger\pi(X)V$ be a Stinespring dilation with $\pi$ normal, and $\Psi_0=V|00\rangle$. The state of $\Psi_0$ on $\pi(\mathcal M)$ is $\omega$, so $X\Omega\mapsto\pi(X)\Psi_0$ extends to a unitary from $\overline{\mathcal M\Omega}=\mathcal H$ onto $\overline{\pi(\mathcal M)\Psi_0}$ that maps $\overline{\mathcal B\Omega}$ onto $\overline{\pi(\mathcal B)\Psi_0}$. By Lemma 3, $\overline{\mathcal B\Omega}=\mathcal H$, so $\overline{\pi(\mathcal B)\Psi_0}=\overline{\pi(\mathcal M)\Psi_0}$. The early vanishing says $V|i\rangle\perp\pi(W(f))\Psi_0$ for early $f$, hence, by weak density and normality, $V|i\rangle\perp\pi(\mathcal B)\Psi_0$ and so $V|i\rangle\perp\pi(\mathcal M)\Psi_0$. Thus $\omega_0(f)z_i(f)=0$ for every collected $f$, and since $\omega_0(f)>0$, $z\equiv0$. Then $P_1\Phi(W(f))P_1=\omega_0(f)I_2$ for every collected Weyl operator, so all code inputs agree on a weakly dense $*$-subalgebra of $\mathcal M$ and, by normality, on $\mathcal M$. $\square$

**Lemma 4 (energy and stress).** For the writer of H4, the mean energy density is supported in $\bar I$, $\delta\bar{\mathcal T}_{uu}(u)=p'(u)^2\,\delta\bar{\mathcal T}_{vv}(p(u))$, and

$$
\operatorname{Tr}(\bar\rho_{\rm out}H)=\int\delta\bar{\mathcal T}_{vv}\,dv=\int(1+Pe^u)\,\delta\bar{\mathcal T}_{uu}\,du=A+PB .
$$

*Proof.* Outside $\bar I$ the stress at a point is affiliated with the algebra of a neighbourhood disjoint from $I$, which commutes with the Kraus operators, so its expectation is the vacuum value zero. For finite-energy states of the free current the mean energy is the integral of the mean energy density; this is the standard identity $H=\int\tfrac1{2c}\sum_k{:}j_k^2{:}\,dv$ evaluated on finite-energy density operators. By Lemma 1, $j^{\rm out}_k(u)=\mp p'(u)j_k(p(u))$, so the outgoing and incoming quadratic stresses differ by the factor $p'(u)^2$ and by a state-independent c-number from the change of normal ordering (the Schwarzian term), which cancels in differences of expectation values. Changing variables with $dv=p'(u)du$ and $p'(u)^{-1}=1+Pe^u$ gives the last two equalities. $\square$

**Lemma 5 (the dilaton constants).** The writer of H4 acts on radiation that has already left the edge, so it changes the outgoing stress and not the incoming stress. Hold the incoming geometry and the anomaly functions $t_\pm$ fixed, and suppose the writer's mean outgoing stress change is the only change in the minus constraint. Then, to the future of the writer, the change of $\Omega$ is a function $h(Y)$ of $Y=x^-+P$ alone, zero before the window, and after the window

$$
h(Y)=-\kappa\,(A+B\,Y).
$$

So $A$ and $B$ are, up to the factor $-\kappa$, the changes of the two outgoing integration constants of $\Omega$: its constant term as a function of $Y$ and its coefficient of $Y$ (equivalently, of $x^-$).

*Proof.* The change $h$ satisfies $\partial_+\partial_-h=0$, $\partial_+^2h=0$ and $\partial_Y^2h=-\kappa\,\delta\bar{\mathcal T}_{YY}$ with zero data before the window. So $h(Y)=-\kappa\int^Y(Y-Y')\delta\bar{\mathcal T}_{YY}(Y')dY'$, and after the window $h(Y)=-\kappa\bigl[Y\int\delta\bar{\mathcal T}_{YY}dY'-\int Y'\delta\bar{\mathcal T}_{YY}dY'\bigr]$. With $Y=-e^{-u}$, $dY=e^{-u}du$ and $\delta\bar{\mathcal T}_{YY}=e^{2u}\delta\bar{\mathcal T}_{uu}$, one finds $\int\delta\bar{\mathcal T}_{YY}dY=B$ and $\int Y\delta\bar{\mathcal T}_{YY}dY=-A$. $\square$

**Proof under H4.** Keeping both outgoing constants means $h\equiv0$ after the window, so $A=B=0$ by Lemma 5, and $\operatorname{Tr}(\bar\rho_{\rm out}H)=0$ by Lemma 4. Every output density operator satisfies $\rho_{\rm out}(\rho)\le2\bar\rho_{\rm out}$, so $\operatorname{Tr}(\rho_{\rm out}(\rho)H)=0$, so $\rho_{\rm out}(\rho)$ is supported on $\ker H=\mathbb C\Omega$ by (V3). Every output is $|\Omega\rangle\langle\Omega|$, and in particular H1 holds with $C=1$. $\square$

**Proof of Lemma C.** If $\nu|_{\mathcal B}=\omega|_{\mathcal B}$, the measure-and-prepare channel $\rho\mapsto\langle0|\rho|0\rangle\nu+\langle1|\rho|1\rangle\omega$ is causal. Its mean $\tfrac12(\nu+\omega)$ is dominated by $\tfrac12(C+1)\omega$ under the first assumption, and under the second it has the density extension $\tfrac12(\bar\rho_\nu+|\Omega\rangle\langle\Omega|)$ with finite exponential moment, since $\langle\Omega,e^{2aH}\Omega\rangle=1$. Theorem B makes the two outputs equal, so $\nu=\omega$. For the consequence, an operation with Kraus operators in $\mathcal A(I)$, $I\cap I_{\mathcal B}=\varnothing$, leaves the state on $\mathcal B$ equal to $\omega|_{\mathcal B}$ by the computation in the proof of Theorem A. $\square$

*Example.* A coherent excitation $W(f)\Omega$ with $0\ne f$ supported in such an $I$ has $\nu(W(g))=e^{is(f,g)}\omega(W(g))$, which differs from $\omega$ for any $g$ with $s(f,g)\notin2\pi\mathbb Z$. By Lemma C its state has divergent exponential energy moments in every density extension. For the pure extension this is also Paley–Wiener: the moment $\langle e^{2aH}\rangle$ of a coherent state is finite only if $\int_0^\infty k\,e^{2ak}|\hat f(k)|^2dk<\infty$, which with $|\hat f(-k)|=|\hat f(k)|$ would make $f$ extend holomorphically to a strip, impossible for a nonzero compactly supported $f$. The same lemma shows that the exact encoder of the Setup, placed in a late interval, violates H1 and H2, and, since its output differs from $\omega$ and so has positive energy, it also violates H4.

**Proof of Proposition D.** Let $\sigma$ be the joint state of the reference and the full incoming field after the write, and $\bar\rho_{\rm out}=\operatorname{Tr}_A\sigma$. A decoder pulls the Bell projector back to an effect $E$ in $B(\mathbb C^2_A)\bar\otimes\mathcal M$ with $\operatorname{Tr}(\sigma E)=F$. Let $\delta>v_c-a$ and let $\sigma_\delta=(I\otimes e^{-i\delta' H})\sigma(I\otimes e^{i\delta'H})$ with $\delta'=\pm\delta$ chosen so that $\operatorname{Tr}(\sigma_\delta E)=\operatorname{Tr}(\sigma E_\delta)$ with $E_\delta$ supported in $(-\infty,v_c-\delta)\subset(-\infty,a)$. The writer's Kraus operators commute with $\mathcal A((-\infty,a))$ and the reference is untouched, so $\sigma$ restricted to $B(\mathbb C^2_A)\bar\otimes\mathcal A((-\infty,a))$ is $I/2\otimes\omega$, and $\operatorname{Tr}(\sigma E_\delta)=1/4$, as for any decoder applied to a product with a maximally mixed reference.

If $|s\rangle$ purifies $\sigma$, then $(I\otimes e^{-i\delta'H}\otimes I)|s\rangle$ purifies $\sigma_\delta$, so the root fidelity obeys $\sqrt{F(\sigma,\sigma_\delta)}\ge|\operatorname{Tr}(\bar\rho_{\rm out}e^{-i\delta'H})|\ge\int\cos(\delta E)\,d\mu(E)\ge1-\alpha\delta\bar E$, where $\mu$ is the spectral measure of $H$ in $\bar\rho_{\rm out}$ and we used $1-\cos x\le\alpha x$ for $x\ge0$. The two-outcome measurement $\{E,I-E\}$ cannot increase fidelity, so $\sqrt{F(\sigma,\sigma_\delta)}\le\sqrt{F/4}+\sqrt{3(1-F)/4}$. Combining and letting $\delta\downarrow v_c-a$ gives the bound. The supremum $\alpha$ is attained where $\tfrac d{dx}\tfrac{1-\cos x}x=0$, that is $x\sin x=1-\cos x$, or $\tan(x/2)=x$, at $x_\ast=2.3311223704$, where $\alpha=\sin x_\ast$. At $F=1$ the numerator is $\tfrac12$, so $\bar E\ge1/(2\alpha(v_c-a))$. The identification $\bar E=A+PB$ is Lemma 4. $\square$

**Proof of Corollary E.** If the output algebra is $\mathcal M$ and the channel is causal, Theorem B shows that a nonreplacement channel violates H1, H2, H3 and H4, and Proposition D gives the cost. The statement about the pure-shock geometry is Lemma 1. $\square$

**Symmetric decoders.** One further restriction is often relevant. Suppose a group acts on the diary code by unitaries $U_g$ that generate $M_2(\mathbb C)$ as an algebra, for example $\pm Z$ from a single-species sign flip and $X$ from species exchange on a two-rail code, and the channel is covariant, $\mathcal N(U_g\rho U_g^\dagger)=\mathcal N(\rho)\circ\alpha_g^{-1}$ for automorphisms $\alpha_g$ of the output. If an effect $E$ is invariant, $\alpha_g(E)=E$, then its pullback $\mathcal N^\ast(E)$ commutes with every $U_g$ and is a scalar, so $E$ has zero contrast. A decoder of a symmetric completion must therefore use observables that are not invariant, for example species-odd ones.

## Checks and worked example

Take a pure shock with $M=P=8$, a diary interval $K=[15.8,16.2]$ in $v$, and the cut $u_0=17.2+\ln\tfrac43=17.4876820725$. The following values are computed with the script below (mpmath at 30 digits).

| Quantity | Value |
| --- | --- |
| Endpoint $u_E=\ln[(e^{32}-1)/8]$ | $29.9205584583$ |
| Gap edges $v_\pm$: $v_-=\ln[(1-e^{-32})/32]$, $v_+=v_-+32$ | $-3.4657359028$, $28.5342640972$ |
| Collected half-line edge $v_c=p(u_0)$ | $-3.4657359060$ |
| Margin $M-\tfrac14\ln(1+Pe^{u_0})$ (Lemma 1) | $3.1082190957$ |
| $x_\ast$ with $\tan(x_\ast/2)=x_\ast$; $\alpha=\sin x_\ast$; $1/(2\alpha)$ | $2.3311223704$; $0.7246113538$; $0.6900250698$ |
| Width of the last unit of retarded time, $p(u_0)-p(u_0-1)$ | $5.4600998193\times10^{-9}$ |
| Exact-recovery cost for a writer in that window (Proposition D) | $\bar E\ge1.2637590752\times10^8$ |
| Quantum extremal surface of HSS at this cut, $v_Q=\ln x^+_Q$ | $17.2000000014$ |
| Large-$M$ Page time of HSS, $4M/3$ | $10.67$ |

The diary interval lies inside the gap $(v_-,v_+)$ of incoming rays that never reach the pre-endpoint radiation, and far from the collected half-line $v<v_c$. The quantum extremal surface uses HSS Eq. (3.10) on the $W_{-1}$ branch with observer at $x^-_O=-P-e^{-u_0}$; its value agrees with the large-$M$ approximation $x_Q^+\approx\tfrac34e^{u_0}$ of HSS Eq. (3.16), that is $v_Q\approx u_0-\ln\tfrac43=17.2$.

```python
import mpmath as mp
mp.mp.dps = 30
M = P = mp.mpf(8); u0 = mp.mpf('17.2') + mp.log(mp.mpf(4) / 3)
p = lambda u: -mp.log(4 * (P + mp.exp(-u)))                 # pre-endpoint ray map
uE = mp.log((mp.exp(4 * M) - 1) / P)
vminus = mp.log((1 - mp.exp(-4 * M)) / (4 * P)); vplus = vminus + 4 * M
xs = mp.findroot(lambda x: mp.tan(x / 2) - x, 2.33); alpha = mp.sin(xs)
width = p(u0) - p(u0 - 1)
xO = -P - mp.exp(-u0)                                       # HSS Eq. (3.10), W_{-1} branch
xQm = (M / 4) * mp.lambertw(4 * xO / (mp.e**4 * M), -1); xQp = 1 / (4 * (M + xQm))
print('uE', uE, 'v-', vminus, 'v+', vplus, 'vc', p(u0))
print('margin', M - mp.log(1 + P * mp.exp(u0)) / 4)
print('x*', xs, 'alpha', alpha, '1/(2 alpha)', 1 / (2 * alpha))
print('width', width, 'cost', 1 / (2 * alpha * width))
print('vQ', mp.log(xQp), 'Page time 4M/3', 4 * M / 3)
```

## Scope and remarks

- **What is proved.** Theorem A is an exact operator-algebraic statement of semiclassical loss in the RST geometry on the declared algebra $\mathcal M$: the qubit written after the shock is in the commutant of every pre-endpoint radiation observable, including products of early and late currents and their weak limits. This rigorously reproduces the semiclassical result of Hawking and of RST for this model. It is not new in physical content; its value is that it is stated as a channel on a specified algebra, with the hypotheses visible.
- **What is not tested.** The theorem does not compute a fine-grained radiation state and does not test the island prescription. The island rule predicts a fine-grained entropy for the radiation that differs from the semiclassical value after the Page time [HSS], and the quantum extremal surface at the example cut lies later in advanced time than the whole diary interval, which is the configuration in which the island prescription assigns infalling information to the entanglement wedge of the radiation [Almheiri, Engelhardt, Marolf, Maxfield 2019; HSS]. Theorem B and Corollary E do not confirm or refute that prediction. They state what a confirming calculation must produce: an output algebra larger than $\mathcal M$, as entanglement-wedge reconstruction on the radiation together with the island does, or a state on $\mathcal M$ outside all four hypotheses. The replica side is treated in [Replica purity ratio and Petz recovery for a diary in the evaporating RST black hole](https://github.com/JHollenb/jacobs-notebook/blob/053766afecfe1babcb1d3794abeeda245d24fd4b/quantum/solved/replica-purity-ratio-and-petz-recovery-in-rst.md). That note gives exact conditional theorems for the replica purity ratio and the Petz fidelity. It also finds that at the example configuration with $N=240$, the diary's own stress places it outside the island, so the replica ratio is exactly 1 there, in agreement with this note.
- **Strength of the hypotheses.** By Lemma C, H1 and H2 are equivalent, for states that look like the vacuum on the early record, to the mean being exactly $\omega$. They exclude global deformations that are tame in energy, such as hard energy cutoffs and energy-analytic states, but every localized excitation already violates them, including the exact encoder of the Setup. The physically sharp parts of the result are Theorem A, H3, H4 with Proposition D, and Lemma 1.
- **The four hypotheses are not vacuous.** The late exact encoder of the Setup is a causal channel on $\mathcal M$ with Bell fidelity one. It violates H1, H2 and H4, and it is not Gaussian. So recovery on the ordinary current algebra is algebraically possible for a late interaction that has the diary available; what the RST semiclassical dynamics does not supply is the propagation of the trapped diary to such an interaction.
- **Omitted.** We take the RST action, the semiclassical equations, the vacuum anomaly functions and the reflecting boundary condition from RST and HSS without rederiving them. We treat only radiation before the endpoint; the post-endpoint boundary condition and the endpoint pulse are not used. Theorem B(H3) is stated for a single Gaussian channel; a version for input-independent mixtures of Gaussian channels is not proved here. The identity "mean energy equals the integral of mean energy density" for finite-energy states of the free current is used as a standard fact. The finiteness of the stress matrix elements of the example encoder is asserted, not proved; it is used only to argue that the encoder is stress matched, not in any theorem.
- **Novelty.** The commutant argument for the ordinary channel is the standard reasoning behind semiclassical loss. The analytic-continuation step of Lemma 3 is the Reeh–Schlieder argument [Reeh, Schlieder 1961], used here for vectors with a finite exponential energy moment, as in the analytic-state framework of Strohmaier and Witten [Strohmaier, Witten 2023]. We did not find the packaging into four alternative hypotheses on the RST current algebra, the dilaton-constant form of H4, or the energy bound of Proposition D in the literature.

## References

1. S. W. Hawking, "Particle creation by black holes," Commun. Math. Phys. 43, 199 (1975).
2. S. W. Hawking, "Breakdown of predictability in gravitational collapse," Phys. Rev. D 14, 2460 (1976).
3. C. G. Callan, S. B. Giddings, J. A. Harvey, A. Strominger, "Evanescent black holes," Phys. Rev. D 45, R1005 (1992), arXiv:hep-th/9111056.
4. J. G. Russo, L. Susskind, L. Thorlacius, "End point of Hawking radiation," Phys. Rev. D 46, 3444 (1992), arXiv:hep-th/9206070.
5. T. Hartman, E. Shaghoulian, A. Strominger, "Islands in asymptotically flat 2D gravity," JHEP 07 (2020) 022, arXiv:2004.13857. Cited as HSS; equation numbers refer to the arXiv version.
6. A. Almheiri, N. Engelhardt, D. Marolf, H. Maxfield, "The entropy of bulk quantum fields and the entanglement wedge of an evaporating black hole," JHEP 12 (2019) 063, arXiv:1905.08762.
7. H. Reeh, S. Schlieder, "Bemerkungen zur Unitäräquivalenz von Lorentzinvarianten Feldern," Nuovo Cimento 22, 1051 (1961).
8. A. Strohmaier, E. Witten, "Analytic states in quantum field theory on curved spacetimes," arXiv:2302.02709.
9. O. Bratteli, D. W. Robinson, *Operator Algebras and Quantum Statistical Mechanics 2*, 2nd ed., Springer (1997), Section 5.2.
