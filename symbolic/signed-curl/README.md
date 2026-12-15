# Finite determination of oriented spherical three-manifolds from signed Maxwell curl

Jacob Hollenbeck | Independent researcher | JHollenb

## Abstract

The signed coexact curl spectrum of an oriented round spherical three-manifold determines its oriented isometry class. Its unsigned multiplicities already determine the underlying Riemannian manifold. The proof separates the poles of the curl generating function by the orders of the elements of the deck group and recovers the scalar Laplace spectrum, including the order-four contribution that vanishes in the unsigned curl formula. The signs then distinguish the orientation unless the quotient has an orientation-reversing self-isometry. For deck groups of order at most $m$, the two signed multiplicity lists through degree $2m-3$ suffice for $m\ge 2$. Homogeneous lens spaces give a lower bound of $m-3$ for $m\ge 3$.

## Statement

Fix a known radius $R>0$. Let $\mathcal F_m$ comprise **all** quotients $S^3_R/\Gamma$ by finite subgroups of $\mathrm{SO}(4)$ acting freely, with $|\Gamma|\le m$, up to oriented isometry. This includes one-sided actions and general two-sided actions. On coexact one-forms let $C=*d$ and let $m_{\pm,k}$ denote the multiplicities at $R\lambda=\pm(k+2)$, including zero multiplicities. Define $K(m)$ as the least nonnegative integer $K$ such that knowing both signs through degree $k=K$ identifies every member of $\mathcal F_m$. [OpenRSI Physics Commons proposal #704](https://github.com/OpenRSI-Foundation/physics-commons/issues/704)

**Theorem.** The unsigned multiplicities $m_{+,k}+m_{-,k}$ determine the underlying round Riemannian manifold. The signed multiplicities determine its oriented isometry class. Moreover $K(1)=0$, $K(2)=1$, and for every $m\ge2$,

$$
\boxed{\max\{1,m-3\}\ \le\ K(m)\ \le\ 2m-3.}
$$

Thus $K(m)$ grows linearly. The upper bound gives a uniform sufficient bandwidth $|R\lambda|\le2m-1$. A finite algorithm below computes the least cutoff for any supplied $m$. The displayed bounds leave the optimal general formula open.

## Recovering the scalar spectrum from unsigned curl

Rescale to $R=1$ and write $F_\pm(z)=\sum_{k\ge0}m_{\pm,k}z^k$. Choose oriented rotation planes for $\gamma\in\Gamma$ with angles $\alpha,\beta$. Put $u=\cos\alpha$, $v=\cos\beta$, and $x=(z+z^{-1})/2$. Angle interchange and simultaneous sign reversal preserve the expressions below. Use $\langle\cdot\rangle$ for the average over $\Gamma$. Define

$$
 W(x)=\left\langle\frac{uv}{(x-u)(x-v)}\right\rangle,\qquad
 V(x)=\left\langle\frac{\sin\alpha\sin\beta}{(x-u)(x-v)}\right\rangle.
$$

The two characters $\chi^\pm(\gamma)$ on self-dual and anti-self-dual two-forms on $\mathbb R^4$ are $1+2\cos(\alpha+\beta)$ and $1+2\cos(\alpha-\beta)$. Bär’s generating functions are

$$
 F_\pm(z)=\frac{1}{1+z^2}\left(1+\left\langle
 \frac{\chi^\pm(\gamma)-1-z^2(\chi^\mp(\gamma)-1)}{\det(I-z\gamma)}
 \right\rangle\right).
$$

Since $\det(I-z\gamma)=4z^2(x-u)(x-v)$, addition and subtraction give

$$
 F_+(z)+F_-(z)=\frac{2}{1+z^2}+\frac{1-z^2}{z^2(1+z^2)}W(x),\qquad
 F_+(z)-F_-(z)=-\frac{V(x)}{z^2}.
$$

In particular the unsigned series determines $W$. [Bär, Theorem 5.5 and Corollary 5.8](https://arxiv.org/pdf/1702.02044#page=14)

If $\gamma$ has order $d$, each of its two plane rotations also has order $d$. Otherwise a nonidentity power would fix the unit circle in that plane. Both $u$ and $v$ therefore belong to

$$
 U_d=\{\cos(2\pi a/d):\gcd(a,d)=1\}.
$$

The sets $U_d$ are disjoint because a cosine determines a unit complex number up to inversion. Write $W_d$ for the sum in $W$ over elements of order $d$, still normalized by $|\Gamma|$. It tends to zero at infinity and all its poles lie in $U_d$. Partial fractions recover $W_d$ uniquely by grouping the principal parts of $W$ at those poles. This argument permits double poles, coincidence of the two angles and cancellation within an order.

Let $w_d$ be the fraction of elements of order $d$. For $d\ne4$ the two cosines are nonzero and every summand before normalization has value one at $x=0$. Thus $w_d=W_d(0)$. At order four $u=v=0$ and $W_4$ vanishes identically. Its missing mass is $w_4=1-\sum_{d\ne4}w_d$.

Let $T_d$ be the normalized sum of $(x-u)^{-1}+(x-v)^{-1}$ over order-$d$ elements. They partition into generator sets of cyclic subgroups. For a fixed such subgroup, taking all generators multiplies either primitive plane exponent by every unit modulo $d$. Consequently the recovered fraction $w_d$ determines the entire marginal sum

$$
 T_d(x)=\frac{2w_d}{\varphi(d)}
 \sum_{\substack{1\le a\le d\\\gcd(a,d)=1}}\frac{1}{x-\cos(2\pi a/d)}.
$$

Write $A_d(x)$ for the normalized sum of $1/((x-u)(x-v))$ over the same elements. Expanding $uv=(x-(x-u))(x-(x-v))$ gives $W_d=x^2 A_d-xT_d+w_d$. This recovers every $A_d$, including $A_4=w_4/x^2$. The resulting generating function for multiplicities $s_k$ of the scalar Laplacian at $k(k+2)$ is

$$
 \sum_{k\ge0}s_k z^k=(1-z^2)\left\langle\frac{1}{\det(I-z\gamma)}\right\rangle
 =\frac{1-z^2}{4z^2}\sum_d A_d(x).
$$

Ikeda’s three-dimensional scalar rigidity theorem gives an isometry between quotients with the same unsigned curl spectrum. The passage through $W_d$ supplies the scalar data required by that theorem. A related rigidity theorem for the full homogeneous-bundle Laplacian uses a scalar branch present in its bundle spectrum. [Ikeda, Theorems I and 2.2](https://ir.library.osaka-u.ac.jp/repo/ouka/all/5171/ojm17_01_08.pdf#page=2) · [Lauret and Miatello, Proposition 4.13 and Theorem 4.14](https://arxiv.org/pdf/1812.09606#page=17)

## Recovering orientation

An orientation-reversing isometry changes the sign of $*d$. It follows that an orientation-reversing isometry between two signed-isospectral quotients makes their common spectrum symmetric. We show that a quotient with symmetric spectrum has an orientation-reversing **self**-isometry. Composition then supplies an orientation-preserving isometry between the original quotients.

For a noncyclic group, consider its two projections under $\mathrm{SO}(4)\to\mathrm{SO}(3)\times\mathrm{SO}(3)$ acting on self-dual and anti-self-dual two-forms. Scott’s classification gives at least one cyclic projection. If both were cyclic, $\Gamma$ would lie in a maximal torus of $\mathrm{SO}(4)$ after conjugation. In the two rotation planes of that torus, projection onto the first plane is injective on $\Gamma$ by freeness, forcing $\Gamma$ to be cyclic. The noncyclic projection fixes no vector in $\mathbb R^3$, since the stabilizer of a nonzero vector is a circle. The cyclic projection fixes at least an axis. By Bär’s formula at $k=0$, $m_{+,0}$ and $m_{-,0}$ equal these two fixed-space dimensions. Their inequality detects the orientation. [Scott, Theorems 4.9–4.11](https://bpb-us-w2.wpmucdn.com/sites.uwm.edu/dist/0/158/files/2017/04/Scott.The-Geometries-of-3-Manifolds.1983-1jyfss5.pdf#page=55) · [Bär, Corollary 5.7](https://arxiv.org/pdf/1702.02044#page=15)

A cyclic quotient has the form $L(p,q)$ with generator $g(z_1,z_2)=(e^{i\theta}z_1,e^{iq\theta}z_2)$, $\theta=2\pi/p$ and $q$ a unit modulo $p$. The sphere and real projective space ($p=1,2$) admit a reflection. For $p>2$ and $q\equiv\pm1$, all the numerators in $V$ equal $\pm\sin^2(j\theta)$, with one fixed sign and at least one nonzero term. At real $x>1$ the denominators are positive, so the signed spectrum is asymmetric.

It remains to consider $q\not\equiv\pm1$. Write $r=q^{-1}\bmod p$ and take $q,r$ between $2$ and $p-2$. Only $j=\pm1,\pm r$ contribute to the possible pole of $V$ at $x_0=\cos\theta$. These four indices are distinct and each contribution has a simple denominator there. The pair $\pm1$ has residue $2\sin\theta\, f(q\theta)/p$ and the pair $\pm r$ has residue $2\sin\theta\, f(r\theta)/p$, where

$$
 f(t)=\frac{\sin t}{\cos\theta-\cos t},\qquad
 f'(t)=\frac{\cos\theta\cos t-1}{(\cos\theta-\cos t)^2}<0
 \quad(\theta<t<2\pi-\theta).
$$

If the spectrum is symmetric then $V=0$, so $f(q\theta)+f(r\theta)=0$. The identity $f(2\pi-t)=-f(t)$ and strict monotonicity imply $r\equiv-q\pmod p$. Thus $q^2\equiv-1\pmod p$. Conversely, under this congruence $J(z_1,z_2)=(\bar z_2,z_1)$ satisfies $JgJ^{-1}=g^{-q}$. It reverses the real orientation and descends to an isometry of the quotient. This proves oriented rigidity in the cyclic case and completes the full-spectrum proof.

## How many coefficients suffice

For a group of order $n$ every possible pole of $W$ or $V$ lies among the $\lfloor n/2\rfloor+1$ values $\cos(2\pi j/n)$ for $0\le j\le\lfloor n/2\rfloor$. Each has order at most two. For distinct orders $n,n'\le m$, the two lists share $1$, so their union has size at most $1+\lfloor n/2\rfloor+\lfloor n'/2\rfloor\le m$. For equal orders its size is also at most $m$ when $m\ge2$. Either difference $\Delta W,\Delta V$ therefore has reduced denominator degree at most $2m$ in $x$.

Equality of both signed multiplicities through $k=K$ gives $\Delta F_\pm=O(z^{K+1})$. The displayed formulas for $F_+\pm F_-$ imply $\Delta W,\Delta V=O(z^{K+3})=O(x^{-K-3})$ as $z\to0$. Set $K=2m-3$. A nonzero rational difference with this decay must have denominator degree exactly $2m$ and nonzero constant numerator. The following two observations exclude it.

- $V$ has no pole at $1$. The identity is the only group element with a plane cosine equal to $1$, and its sine vanishes. This removes at least one candidate location from the denominator of $\Delta V$.
- If $4$ divides either group order, $0$ is on the corresponding candidate list. The only possible contributing elements there have order four and their summands in $W$ vanish. If $4$ divides neither order, $W(0)=1$ for both groups. Thus either $\Delta W$ has a smaller denominator or it vanishes at $0$, excluding a nonzero constant numerator.

Both rational differences vanish. The signed series agree at every degree, and oriented rigidity now gives the asserted finite cutoff.

**Known group order.** If $n=n'$ the two identity terms at $x=1$ cancel in $\Delta W$. When $n$ is even, each group contains precisely one involution, $-I$, because a free involution has all eigenvalues $-1$. Its terms at $x=-1$ cancel as well. These elements give zero in $V$. The remaining denominator degrees are at most $n-1$ for odd $n$ and $n-2$ for even $n$. Thus a sufficient degree is $\max(0,n-3)$ for known odd $n$ and $\max(0,n-4)$ for known even $n$.

**Lower bound.** For the homogeneous lens $L(p,1)$ let $a_j(p)$ count the weights $-j,-j+2,\ldots,j$ divisible by $p$. In the indicated orientation its signed multiplicities are $(k+1)a_{k+2}(p)$ and $(k+3)a_k(p)$. This follows by restricting the two curl modules $\operatorname{Sym}^{k+2}\mathbb C^2\otimes\operatorname{Sym}^k\mathbb C^2$ and its factor swap to the acting circle. For $j<p$, only the zero weight can contribute for orders $p$ and $p+1$. At $j=p$ the first action acquires the two weights $\pm p$. Taking $p=m-1\ge2$ gives first separation at $k=m-3$. Independently, the sphere and $\mathbb{RP}^3$ each have multiplicities $(3,3)$ at $k=0$ and differ at $k=1$, so $K(m)\ge1$ whenever $m\ge2$. There is a single oriented class when $m=1$. [Homogeneous multiplicity convention and earlier conditional bound](https://github.com/JHollenb/physics-commons-results/blob/f49e6bd2d729f88d37bd0bf00c2e8a639a4a2091/wave-two/maxwell/poincare-signed-curl/proof.md) · [Bär, Example 5.6](https://arxiv.org/pdf/1702.02044#page=15)

## Certified identification and exact computation of $K(m)$

The following finite algorithm gives an existence and termination certificate. Its exhaustive form also specifies what to enumerate when a faster classification-based implementation is used.

1. Take $B=0$ for $m=1$ and $B=2m-3$ otherwise. Enumerate group multiplication tables of orders $1$ through $m$. For each table use real $4\times4$ matrices $A_g$ subject to $A_1=I$, $A_gA_h=A_{gh}$, $A_g^tA_g=I$, $\det A_g=1$, and $\det(I-A_g)\ne0$ for $g\ne1$. These constraints express precisely a faithful free action on the sphere.
2. Enumerate integral vectors $(m_{+,k},m_{-,k})_{0\le k\le B}$. Every entry at $k$ lies between $0$ and the covering-sphere multiplicity $(k+1)(k+3)$. For each vector and table, test whether the matrices in step 1 realize the prescribed coefficients. Bär’s formula expresses each coefficient as a polynomial in the matrix entries with rational coefficients. Indeed $\chi^\pm(A)=\tfrac12\operatorname{tr}((I\pm *)\,\wedge^2 A)$ and the polynomial $\det(I-zA)$ has constant term $1$, so its reciprocal coefficients follow by finite recursion. Real quantifier elimination decides the resulting system and can return an algebraic sample of the realizing matrices.
3. Keep one representative for each realized vector. The proved bound identifies precisely one oriented isometry class per vector. Comparing an input prefix through $B$ with this list identifies the quotient. For the exact $K(m)$, return the first $k\in[0,B]$ for which all retained vectors have distinct prefixes through $k$. This also handles a one-element list. [Collins, quantifier elimination by cylindrical algebraic decomposition](https://doi.org/10.1007/3-540-07407-4_17)

**Line-position errors.** Suppose every signed line is reported once with its exact multiplicity, and corresponding positions satisfy $\sup_i|R\widetilde\lambda_i-R\lambda_i|<1/2$. Rounding each signed $R\widetilde\lambda_i$ to the nearest integer recovers the true positions. For a target integer frequency $N=B+2$, collecting through $|R\widetilde\lambda|\le N+1/2$ includes every required line. This statement assumes a known radius, complete lines and exact multiplicities.

## Exact replay

With Python 3 and SymPy 1.14, run `python check.py` from this directory. For each of nine examples the script reconstructs the scalar rational function from the combined unsigned rational function using only the common order ceiling 24. It compares the reconstruction with the direct group average and checks whether $V$ vanishes. The cases include $L(5,2)$ and $L(8,3)$, both with multiplicities $(1,1)$ at $\pm2$, but only $L(5,2)$ has symmetric spectrum. [Replay script](check.py) · [Recorded output](output.txt)

The two-sided example acts on unit quaternions by $h\mapsto a h b^{-1}$ with $(a,b)\in Q_8\times C_3$. A fixed point would make $a$ conjugate to $b$, which by coprimality of their orders forces both to be the identity. The reconstruction finds $1,1,2,6,2,12$ elements of orders $1,2,3,4,6,12$, respectively, and the signed multiplicities at $(+2,-2)$ are $(0,1)$ in the orientation used by the script. [Recorded group calculation](output.txt)

Run the independent integer-weight enumeration with `python3 -B check_lens_cutoffs.py`. It checks the mirror criterion on 428 oriented lens classes through order 48 and reports the least separating degree within the lens family at five order caps. [Enumeration](check_lens_cutoffs.py) · [Recorded output](lens-output.txt)

OpenAI Codex assisted with the proof and exact replay.

## Provenance

This note develops the argument already posted in [the response on Physics Commons #704](https://github.com/OpenRSI-Foundation/physics-commons/issues/704#issuecomment-7680065875). Bär supplies the signed curl generating functions and Ikeda supplies scalar isometry rigidity. The steps proved here connect those results through the unsigned coexact data, recover orientation from the signed data, and bound the number of coefficients required. The [original pinned proof and scripts](https://github.com/JHollenb/physics-commons-results/tree/034ad7f05e08ae1238e7477ee40d81170c9c3cb1/symbolic/signed-curl) remain available.
