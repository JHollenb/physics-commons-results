# [New problem] Sharp jitter threshold for cyclic-Weyl timing records

### Field

Quantum information, teleportation, Weyl-covariant channels, and quantum
information theory with noisy classical side information.

### Statement

Fix $p=109$, an integer $m\ge2$, and $q=p^m$. The physical transmitted system
is a $q^2$-level qudit in the cyclic-Weyl Bell-record protocol. A corrected
blind link has a start-time direction

$$
\tau\in\mathbb Z_{r_m},\qquad r_0=1,\qquad r_n=27p^{n-1}\quad(1\le n\le m),
$$

drawn uniformly, using the representative $0\leq\tau<r_m$ for exponentiation.
The representative Bell correction using the true record has already been
applied. For the golden clock use

$$
C=\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad
v_\tau=C^{-\tau}\begin{pmatrix}0\\1\end{pmatrix}\pmod q.
$$

The scalar residual error $a$ is uniform in $\mathbb Z_q$, independent of $\tau$. The residual
Weyl label is

$$
E=a v_\tau=(E_1,E_2)\pmod q.
$$

On the physical $q^2$-level system this means that the applied residual unitary
is

$$
X_{q^2}^{qE_1}Z_{q^2}^{qE_2},\qquad
X_{q^2}|j\rangle=|j+1\pmod {q^2}\rangle,\qquad
Z_{q^2}|j\rangle=e^{2\pi i j/q^2}|j\rangle.
$$

The timing telemetry is noisy:

$$
Z=\tau+\eta\pmod {r_m},\qquad
\Pr(\eta=0)=1-\delta,\qquad
\Pr(\eta=1)=\Pr(\eta=-1)=\delta/2,
$$

with noise independent of $(\tau,a)$ and $0\leq\delta\leq1/4$. Each channel use
draws $(\tau,a,\eta)$ independently with this same product law. The timing
observer sends the receiver only a deterministic flag $Y=f(Z)$ taking at most
27 values per use. The quantum encoder receives no timing information and the
quantum decoder may act jointly on flagged outputs over arbitrarily many uses.

For the uniformly random scalar Weyl error $a\in\mathbb Z_q$, let $n(a)=0$ if
$a=0$, and for $a\ne0$ let $n(a)$ be the integer in $\{1,\ldots,m\}$ defined by
$v_p(a)=m-n(a)$. Then

$$
w_0=p^{-m},\qquad
w_n=(p-1)p^{n-1-m}\quad(1\le n\le m),
$$

and the residual error direction in stratum $n$ is $\tau\bmod r_n$. Define the
exact conditional capacity functional

$$
Q_{m,\delta}(f)
=2\log_2q-H(E\mid Y)
=m\log_2p-\sum_{n=1}^m
w_n H\!\left(\tau\bmod r_n\mid f(\tau+\eta)\right).
$$

Let $f_0(z)=z\bmod 27$, and define the first loss of optimality by

$$
\delta_c(m)=\sup\{d\in[0,1/4]:Q_{m,\delta}(f_0)\geq Q_{m,\delta}(f)
\text{ for every }\delta\in[0,d]\text{ and every }f:\mathbb Z_{r_m}\to\{0,\ldots,26\}\}.
$$

Determine whether $\lim_{m\to\infty} m\,109^m\delta_c(m)$ exists and, if it
does, determine its value. A nonexistence result must exhibit a strict gap
between the limit inferior and limit superior. The comparison in the
definition ranges over all deterministic flag maps, including cyclic
wraparound and unequal label sets.

### Best known result

Devetak and Shor (2005) give the single-letter capacity of generalized
dephasing channels. Bhatt, Nazer, Ordentlich and Polyanskiy (2021) give
general bounds for information-distilling quantizers. Their objective applies
here with hidden variable $(n,\tau\bmod r_n)$ and independent stratum choice
$n$ of law $w_n$. Neither result specifies the first loss of residue optimality
for the nested timing law above.

The accompanying analysis proves $\delta_c(m)=\Theta(109^{-m}/m)$. A
lower bound compares arbitrary flag maps to a relabeled residue map using
conditional dispersion. An upper bound uses 27 consecutive arcs of length
109 on the period $r_2=2943$, repeated throughout the clock for every $m$.
The proof bounds the normalized threshold between positive finite constants.

The exact ideal Bell-record baseline is as follows. For a clock
$\gamma\in SL_2(\mathbb Z)$, primitive readout row $w$, readout times
$0=t_0<t_1<\cdots<t_k$, $g_*=\gcd(t_1,\ldots,t_k)$, trace
$P=\operatorname{tr}\gamma$, Lucas sequence
$U_0=0$, $U_1=1$, $U_{n+1}=PU_n-U_{n-1}$, and
$\beta=\det[w;w\gamma]$, the unresolved label kernel is cyclic of order

$$
D=\gcd\!\left(N,\beta U_{g_*}(P)\right).
$$

After a representative correction, the channel is a uniform Weyl twirl over
that cyclic kernel. It is equivalent to complete dephasing on a $D$-level
factor tensored with an identity channel on an $N/D$-level factor. The largest
exact one-use code has dimension $N/D$ and the corrected Choi state has exactly
$\log_2(N/D)$ distillable entanglement, entanglement cost, and logarithmic
negativity. For the golden clock with first-coordinate readout,
$P=3$, $\beta=1$, $U_g(3)=F_{2g}$, and

$$
D=\gcd\!\left(N,F_{2g_*}\right).
$$

The current proof extends this from cyclic kernels to every finite subgroup
$K\le\mathbb Z_N^2$. With the symplectic form
$\langle(a,b),(c,d)\rangle=ad-bc$, put
$R=K\cap K^\perp$. Then

$$
\ell=\sqrt{|K|/|R|},\qquad
m_K=\frac{N}{\sqrt{|K||R|}},
$$

are integers. The uniform twirl over $K$ decomposes into $|R|$ locally flagged
identical sectors, each containing a maximally entangled $\Phi_{m_K}$ and
product maximally mixed $\ell$-level auxiliaries. Consequently

$$
\text{largest exact code dimension}=m_K,\qquad
E_D=E_C=E_N=\log_2m_K.
$$

At zero jitter the residue flag is optimal up to relabeling. The scale proof
and the reproducible two-digit comparison below use the same channel model.

The first nontrivial jitter control is $m=2$, $L=27$, and
$r_m=2943$. The residue partition $A:z\mapsto z\bmod27$ and the contiguous
arc partition $B:z\mapsto\lfloor z/109\rfloor$ have gains over the no-label
capacity

$$
\Delta_A=(w_1+w_2)
\left[\log_2 27-H(1-\delta,\delta/2,\delta/2)\right],
$$

and

$$
\Delta_B=w_1\left[\log_2 27-H(y)\right]
+w_2\left[\log_2 27-\frac{2}{p}h_2(\delta/2)\right],
$$

where

$$
y=\frac{(5-\delta,\ 4+\delta/2,\ 4+\delta/2,\ 4,\ldots,4)}{p}
$$

has twenty-four trailing entries equal to $4/p$. At $\delta=0$ these gains are
approximately $4.7544872928$ and $4.7112780483$ bits, respectively. At
$\delta=0.01$ they are approximately $4.6637017988$ and $4.7104521296$ bits.
Thus the residue policy is not uniformly optimal once timing jitter is present.

### Why it matters

The exact ideal protocol reduces hidden Bell information to a cyclic or
noncommutative Weyl error subgroup, and the subgroup theorem gives the surviving
quantum register exactly. A bounded timing error changes only the classical
telemetry. The sharp constant would quantify when even very small jitter first
makes residue timing labels suboptimal. The related [#725](https://github.com/OpenRSI-Foundation/physics-commons/issues/725) asks for the preshared-entanglement rate in the random recorded-$T$ model.

### How an answer can be checked

An affirmative result should give matching, convergent upper and lower bounds
on $m\,109^m\delta_c(m)$. For a lower bound, certify residue optimality against
all permitted flag maps on the claimed jitter interval. For an upper bound,
give a family of competitors with a certified positive capacity gain at the
claimed jitter. A nonexistence result must certify separated subsequential
bounds. The finite replays support the baseline.

### Sources

- [Current exact gcd/Lucas and cyclic-Weyl proof package](./README.md).
- [Fukuda and Holevo, On Weyl-covariant channels](https://arxiv.org/abs/quant-ph/0510148).
- [Devetak and Shor, generalized-dephasing capacity reduction](https://arxiv.org/abs/quant-ph/0311131).
- [Bhatt, Nazer, Ordentlich and Polyanskiy, information-distilling quantizers](https://arxiv.org/abs/1812.03031).
- [2026 superconducting-teleportation experiment on the role of real-time feedforward](https://www.nature.com/articles/s41598-026-63793-5).
- [Pereg, communication over quantum channels with parameter estimation](https://arxiv.org/abs/2001.00836).
- [Datta, Hsieh, Wilde and Winter, quantum-to-classical rate distortion coding](https://arxiv.org/abs/1210.6962).
- [Kurkoski and Yagi, quantization of binary-input DMCs](https://arxiv.org/abs/1107.5637). This is a neighboring classical quantizer result, not the nested Weyl-timing problem.

### Materials

[Proof, portable checks, timing-policy replay, receipt, and redacted trace](./README.md). The direct timing replay is
[check_timing.py](./checks/check_timing.py), with
[exact output](./checks/timing-output.txt).
The threshold scale has a [separate analytic proof](./threshold-proof.md).

### Tools used

OpenAI Codex, exact integer subgroup enumeration, modular matrix arithmetic,
high-precision entropy calculations, and analytic bounds. An Astra review
checked the prior Commons decisions and the proposal's mathematical scope.

### AI trajectory

[Selected redacted verification record](./trace/events.jsonl)

### Contributors

Jacob Hollenbeck | Independent Researcher | | JHollenb | proposer
