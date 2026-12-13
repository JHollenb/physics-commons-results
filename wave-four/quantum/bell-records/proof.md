# Exact Bell-record baseline and the noisy timing reduction

This note separates the solved ideal channel structure from the new finite
optimization. All logarithms in the entanglement statements are base two.

## Bell labels and the gcd/Lucas kernel

Let $G_N=\mathbb Z_N^2$ and let $W_x$ be the discrete Weyl operator labelled by
$x\in G_N$. The label symplectic form is

$$
\langle(a,b),(c,d)\rangle_N=ad-bc\pmod N.
$$

Fix $\gamma\in SL_2(\mathbb Z)$ and a primitive row
$w\in\mathbb Z_N^2$, meaning $\gcd(w_1,w_2,N)=1$. A readout at time $t$ gives
$w\gamma^t x$ modulo $N$. For a schedule
$0=t_0<t_1<\cdots<t_k$, define
$g_*=\gcd(t_1,\ldots,t_k)$, with $g_*=0$ for a lone readout,
$P=\operatorname{tr}\gamma$, and

$$
U_0=0,\qquad U_1=1,\qquad U_{n+1}=P U_n-U_{n-1}.
$$

Finally let $\beta=\det[w;w\gamma]$. The unresolved labels are

$$
K=\{x\in G_N:w\gamma^{t_i}x=0\pmod N\ \text{for all }i\}.
$$

### Theorem 1

The group $K$ is cyclic of order

$$
D=\gcd\!\left(N,\beta U_{g_*}(P)\right).
$$

Conditioned on the readout, the residual Bell error after a representative
correction is uniform on a coset of $K$. Up to a unitary change of coordinates,
the resulting channel is

$$
\Phi_K(\rho)=\frac{1}{D}\sum_{j=0}^{D-1}
W_{j(N/D)v}\rho W_{j(N/D)v}^{\dagger}
\ \simeq\ \Delta_D\otimes\operatorname{id}_{N/D},
$$

where $v$ is primitive, $\Delta_D$ is complete dephasing, and the last
equivalence is on $\mathbb C^N\simeq\mathbb C^D\otimes\mathbb C^{N/D}$. The
largest exact one-use subspace code has dimension $N/D$.

### Proof

Cayley--Hamilton gives $\gamma^2=P\gamma-I$, hence induction gives

$$
\gamma^n=U_n\gamma-U_{n-1}I.
$$

Therefore every later row is an integer combination of $w$ and $w\gamma$.
Modulo $N$, the rows generate

$$
R_{\rm rows}=\langle w,\ c\,w\gamma\rangle,\qquad
c=\gcd(N,U_{t_1},\ldots,U_{t_k}).
$$

The Lucas sequence with $Q=1$ has strong divisibility
$\gcd(U_m,U_n)=|U_{\gcd(m,n)}|$. Thus
$c=\gcd(N,U_{g_*})$.

Because $w$ is primitive, extend it to a basis $(w,f)$ of
$\mathbb Z_N^2$. Writing $w\gamma=aw+\beta f$ gives
$\beta=\det[w;w\gamma]$. In the dual coordinates
$y=(w\cdot x,f\cdot x)$, the common kernel is

$$
y_1=0,\qquad c\beta\,y_2=0\pmod N.
$$

Its order is $\gcd(N,c\beta)$. Comparing prime valuations gives

$$
\gcd(N,c\beta)=\gcd\!\left(N,\beta U_{g_*}(P)\right)=D.
$$

The kernel lies on the primitive line $w^\perp$ and is generated there by
$(N/D)v$, so it is cyclic. Conditioning on the scalar readouts leaves a
uniform coset of this kernel, which becomes a uniform twirl after any
representative correction. In the eigenbasis of $W_v$, writing the index as
$r+Dq$ shows that the twirl removes the $D$-valued residue and preserves the
$N/D$-valued multiplicity coordinate. A residue sector gives an exact
$N/D$-dimensional code, and the Knill--Laflamme conditions for the Weyl error
set give the matching upper bound.

For the golden clock

$$
S=\begin{pmatrix}1&1\\1&2\end{pmatrix},
$$

the trace is $P=3$ and first-coordinate readout has $\beta=1$. The recurrence
gives $U_g(3)=F_{2g}$, so

$$
D=\gcd(N,F_{2g_*}).
$$

At $N=109^e$, the first Fibonacci index divisible by $109$ is 27 and
$v_{109}(F_{27u})=1+v_{109}(u)$. This yields the digit-depth law in the source
notebook.

## Uniform twirls over arbitrary Weyl subgroups

The cyclic residual group above is only the commuting case. Let
$K\le G_N$ be any finite subgroup, and define its symplectic orthogonal and
radical by

$$
K^\perp=\{x\in G_N:\langle x,k\rangle_N=0\ \text{for all }k\in K\},
\qquad R=K\cap K^\perp.
$$

Let $k=|K|$ and $r=|R|$. The alternating bicharacter descends to a
nondegenerate alternating bicharacter on $K/R$. A finite abelian group with
such a pairing has square order, so

$$
\ell=\sqrt{k/r}
$$

is an integer. The Weyl representation restricted to $R$ has all $r$ central
characters with equal multiplicity. On each central-character sector, the
projective representation of $K/R$ is nondegenerate and decomposes into
irreducibles of dimension $\ell$. Consequently

$$
m=\frac{N}{r\ell}=\frac{N}{\sqrt{kr}}
$$

is an integer and there is a unitary decomposition

$$
\mathbb C^N\simeq
\bigoplus_{\chi\in\widehat R}
\left(\mathbb C^\ell\otimes\mathbb C^m\right)
$$

in which $K$ acts as the irreducible $\ell$-dimensional projective
representation on the first factor and trivially on the multiplicity factor.

### Theorem 2

For the uniform Weyl twirl

$$
\Phi_K(X)=\frac1{|K|}\sum_{a\in K}W_aXW_a^\dagger,
$$

the channel is, in the above decomposition,

$$
\Phi_K(X)=\bigoplus_{\chi\in\widehat R}
\left(\frac{I_\ell}{\ell}\otimes
\operatorname{Tr}_{\ell}(P_\chi X P_\chi)\right).
$$

It kills coherence between distinct central-character sectors, completely
mixes the $\ell$ factor within each sector, and preserves the $m$-dimensional
multiplicity factor. The largest exact one-use subspace code has dimension
$m$.

### Proof

Average first over $R$. Distinct $R$ characters acquire zero cross terms, while
each character sector is unchanged internally. The quotient $K/R$ acts
nondegenerately on the remaining $\ell$ factor. Schur orthogonality for its
projective irreducible representation gives the completely depolarizing
conditional expectation

$$
X_\chi\longmapsto\frac{I_\ell}{\ell}\otimes
\operatorname{Tr}_{\ell}(X_\chi).
$$

The preserved multiplicity factor supplies an exact $m$-dimensional code.
Conversely, the error algebra generated by $\{W_a:a\in K\}$ is

$$
\bigoplus_{\chi\in\widehat R}(M_\ell\otimes I_m).
$$

The Knill–Laflamme compression of this algebra to an exact subspace must be
scalar. Its mutually orthogonal projections onto a central-character sector
and one basis vector of the $\ell$-level factor each have rank $m$ and sum to the
identity. For a code projection $P$ there is at least one such projection $E$
with $PEP=cP$ and $c>0$. Since $\operatorname{rank}(PEP)\leq m$, the code has
dimension at most $m$. This argument covers codes supported in several sectors.

For the Choi state, let $\tau_\ell=I_\ell/\ell$ and let $\Phi_m$ denote a
maximally entangled state of two $m$-level systems. Local flag relabelling gives

$$
\rho_{RB}^{(K)}
\simeq\frac1r\sum_{\chi\in\widehat R}
|\chi\rangle\langle\chi|_{F_R}\otimes
|\overline\chi\rangle\langle\overline\chi|_{F_B}\otimes
\tau_\ell^{R_\ell}\otimes\tau_\ell^{B_\ell}\otimes\Phi_m^{R_mB_m}.
$$

The flags are locally measurable and correlated. Measuring them and retaining
the $\Phi_m$ block gives $E_D\ge\log_2m$. The trace norm of the partial
transpose is

$$
\left\|(\rho_{RB}^{(K)})^\Gamma\right\|_1=m,
$$

because each product auxiliary has trace norm one and
$\|\Phi_m^\Gamma\|_1=m$. Thus the logarithmic negativity gives
$E_D\le E_N=\log_2m$. A shared $\Phi_m$, local maximally mixed auxiliaries,
and shared classical flags prepare the state, so $E_C\le\log_2m$. Since
$E_D\le E_C$, all three quantities coincide:

$$
E_D=E_C=E_N=\log_2m.
$$

When $K$ is cyclic, $R=K$, $\ell=1$, and $m=N/|K|$, recovering the exact code
dimension and $\log_2(N/D)$ ebits of Theorem 1. The $N=2$ full subgroup and
the noncommuting $N=4$ controls in the portable receipt illustrate the
noncyclic extension.

## Noisy timing reduction

Now set $p=109$, $q=p^m$, and use the physical $q^2$-level Weyl operators
$X_{q^2}$ and $Z_{q^2}$ defined by

$$
X_{q^2}|j\rangle=|j+1\rangle,\qquad
Z_{q^2}|j\rangle=e^{2\pi i j/q^2}|j\rangle.
$$

For the golden clock

$$
C=\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad
v_\tau=C^{-\tau}\begin{pmatrix}0\\1\end{pmatrix}\pmod q,
$$

the uniform scalar $a\in\mathbb Z_q$ produces
$E=a v_\tau=(E_1,E_2)\pmod q$ and physical residual unitary
$X_{q^2}^{qE_1}Z_{q^2}^{qE_2}$. The true representative Bell correction is
applied before the timing telemetry is compressed. Then set

$$
r_0=1,\qquad r_n=27p^{n-1}\quad(1\le n\le m).
$$

For a uniform scalar error $a\in\mathbb Z_q$, define $n(a)=0$ for $a=0$, and
for nonzero $a$ define $n(a)$ by $v_p(a)=m-n(a)$. The stratum weights are

$$
w_0=p^{-m},\qquad w_n=(p-1)p^{n-1-m}.
$$

In stratum $n$, the residual direction depends only on
$\tau_n=\tau\bmod r_n$. Let $Z=\tau+\eta\bmod r_m$, where $\eta$ has the
bounded three-point law in the problem statement, and let $Y=f(Z)$. The
scalar error is independent of the timing variable, so the conditional error
entropy is exactly

$$
H(E\mid Y)=\log_2q+
\sum_{n=1}^m w_nH(\tau_n\mid f(\tau+\eta)).
$$

The conditional output is a Weyl-covariant generalized-dephasing channel. Its
maximally mixed input is optimal and the coherent-information expression is

$$
Q_{m,\delta}(f)
=2\log_2q-H(E\mid Y).
$$

This capacity reduction is the solved part. The new problem is the exact
optimization over deterministic $f$ with $|\operatorname{im}f|\le r_s$.

At $\delta=0$, the residue map $f_s(z)=z\bmod r_s$ saturates the nested entropy
bounds

$$
I(\tau_n;f_s(\tau))\le
\min\{\log_2r_n,\log_2r_s\}.
$$

The equality at $n=s$ forces a bijection of the $r_s$ residue classes, so the
ideal optimizer is unique up to label names. Substituting
$H(\tau_n\mid f_s(\tau))=\log_2(r_n/r_{\min(n,s)})$ and summing the weights
gives

$$
Q_{m,0}(f_s)
=\left(s+\frac{1-p^{-(m-s)}}{p-1}\right)\log_2p.
$$

For nonzero jitter, the partition geometry matters. In the first nontrivial
case $m=2$, $s=1$, $L=27$, the residue map
$A(z)=z\bmod27$ and the contiguous map $B(z)=\lfloor z/109\rfloor$ have gains
over the no-label capacity

$$
\Delta_A=(w_1+w_2)
\left[\log_2 27-H(1-\delta,\delta/2,\delta/2)\right],
$$

and

$$
\Delta_B=w_1[\log_2 27-H(y)]
+w_2\left[\log_2 27-\frac2p h_2(\delta/2)\right],
$$

where $y$ has entries

$$
\frac{1}{p}\left(5-\delta,\ 4+\delta/2,\ 4+\delta/2,\ \underbrace{4,\ldots,4}_{24\text{ entries}}\right).
$$

The exact evaluations are approximately

$$
(\Delta_A,\Delta_B)=
(4.7544872928,\ 4.7112780483)\quad\text{at }\delta=0,
$$

and

$$
(\Delta_A,\Delta_B)=
(4.6637017988,\ 4.7104521296)\quad\text{at }\delta=0.01.
$$

Thus the residue policy loses to a geometric arc already in this bounded-jitter
control. Finding the globally optimal partition for the stated finite
optimization, with all nested strata weighted simultaneously, is left open.

## Scope and literature boundary

The exact formula for a generalized-dephasing channel is not proposed as new.
The open object is the constrained noisy timing quantizer $f$ and its weighted
nested-residue entropy. Existing work on Weyl-covariant channels, channel
parameter estimation, and quantum-to-classical rate distortion supplies
neighboring tools but does not solve this cyclic $109$-clock partition problem.
Classical binary-input channel quantization is also nearby but has a different
output geometry and no nested $p$-adic strata.
