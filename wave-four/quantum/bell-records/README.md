# Bell-record subgroup theorem and noisy timing compression

This package contains an exact Bell-record recovery theorem and a proposed
noisy timing optimization for OpenRSI Physics Commons.

## Solved baseline

The ideal cyclic-Weyl Bell-record protocol has an exact gcd/Lucas law. For a
clock $\gamma\in SL_2(\mathbb Z)$, primitive readout row $w$, and schedule with
gap gcd $g_*$, the unresolved kernel is cyclic of order

$$
D=\gcd\!\left(N,\beta U_{g_*}(\operatorname{tr}\gamma)\right),
\qquad \beta=\det[w;w\gamma].
$$

The corrected channel is $\Delta_D\otimes\operatorname{id}_{N/D}$, the largest
exact one-use code has dimension $N/D$, and its corrected Choi state has

$$
E_D=E_C=E_N=\log_2(N/D).
$$

The package also records the general uniform-subgroup extension. For any
$K\le\mathbb Z_N^2$, with $R=K\cap K^\perp$,

$$
\ell=\sqrt{|K|/|R|},\qquad
m=\frac{N}{\sqrt{|K||R|}},
$$

and the uniform twirl has $|R|$ locally flagged identical $\Phi_m$ sectors with
product maximally mixed $\ell$-level auxiliaries. Its largest exact code and
three entanglement quantities are

$$
\text{code dimension}=m,\qquad E_D=E_C=E_N=\log_2m.
$$

## New open problem

The open question is deliberately narrower than generalized-dephasing capacity.
Fix $p=109$, $q=p^m$, $m\ge2$, and $1\le s<m$. The start direction
$\tau\in\mathbb Z_{r_m}$ is uniform, $r_n=27p^{n-1}$, and telemetry is
$Z=\tau+\eta\bmod r_m$ with $\eta\in\{-1,0,1\}$ having probabilities
$(\delta/2,1-\delta,\delta/2)$. A deterministic decoder label
$Y=f(Z)$ has at most $r_s$ values. The solved capacity reduction is

$$
Q_{m,\delta}(f)=m\log_2p-\sum_{n=1}^m
w_nH(\tau\bmod r_n\mid f(\tau+\eta)),
\qquad w_n=(p-1)p^{n-1-m}.
$$

The proposal uses $s=1$ and asks for the leading constant in the first loss of
residue optimality. The [threshold proof](threshold-proof.md) gives matching
order bounds $\delta_c(m)=\Theta(109^{-m}/m)$. At $m=2,s=1$, the residue partition
beats the contiguous 109-point arcs at zero jitter, while the arcs beat it at
$\delta=0.01$.

## Reproduce

From this directory:

    python3 -B checks/check_bell_records.py

The worked $m=2,s=1$ timing comparison is independently replayed with:

    python3 -B checks/check_timing.py

The exact receipt is in checks/out.txt. The checker uses only the Python
standard library and performs:

- 195 canonical subgroup checks, including 65 noncommuting cases;
- radical, quotient-square, multiplicity, cyclicity, and orthogonal-size checks;
- 7,170 direct gcd/Lucas kernel comparisons for small clocks, rows, moduli, and
  schedules;
- explicit controls at $N=2$, $N=4$, and $N=6$.

The exact timing-policy receipt is in checks/timing-output.txt. It uses integer
counts and 60-digit Decimal entropy.

## Scope and novelty fence

The source proof and the exact receipt distinguish the current subgroup theorem
from the older golden-clock notebook. The Physics Commons search found no
duplicate of this bounded-jitter, nested-residue timing partition problem.
Issue #725 asks for preshared-entanglement compression in the random recorded-$T$
model, not this fixed cyclic-Weyl subgroup with noisy timing labels. PC-266
concerns shield-channel lockability and is not a timing-telemetry problem.

The proposal distinguishes published work on generalized dephasing and
information-distilling quantization from the timing threshold for this channel.
