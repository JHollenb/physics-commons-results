# [New problem] Entanglement-assisted record rate for random recorded T gates

### Field

Quantum information and environment-assisted error correction.

### Statement

Consider $n$ Bell pairs. On the receiver's halves apply

$$
U_x=\bigotimes_iT^{x_i},
\qquad T=\operatorname{diag}(1,e^{i\pi/4}),
$$

for a uniform record $x\in\{0,1\}^n$. Before $x$ is sampled, allow sender and
receiver to share an arbitrary finite-dimensional state $\sigma_{S_nR_n}$ that
is independent of $x$. The sender learns $x$, may act locally on $S_n$, and
sends only a classical one-way message $W\in[L_n]$. The receiver holds $R_n$,
the transformed Bell halves, and $W$, and applies an arbitrary joint decoder.
No quantum communication is allowed. Let fidelity be entanglement fidelity to
the untouched reference halves.

Determine the entanglement-assisted rate

$$
R_{\mathrm{EA}}=\inf\left\{\limsup_{n\to\infty}\frac{1}{n}\log_2L_n:
F_n\to1\right\},
$$

where the infimum ranges over all such protocols and all finite-dimensional
$x$-independent shared states, with no unstated restriction on the growth of
$\dim S_nR_n$. Decide whether $R_{\mathrm{EA}}=1$, the unassisted value. A
strong-converse exponent below the optimum would also be of interest. The shared
state must not contain information about $x$, and the model has no quantum
message in addition to $W$.

As a secondary unassisted question, determine the exact finite-$n$ fidelity
curve for $1\le L<2^{n-1}$. The current baseline settles the unassisted
high-message segment and the rate-one strong converse, but not this low-message
curve.

### Best known result

Without preshared entanglement, writing $c=\cos(\pi/8)$, the current
Gram-matrix proof gives

$$
F_n^*(L)=c+(1-c)L2^{-n},
\qquad 2^{n-1}\le L\le2^n.
$$

It also gives, for every Hamming radius $r$,

$$
F_n^*(L)\le2^{-n}L\sum_{j=0}^r\binom nj+c^{r+1},
$$

which implies exponential decay for $L\le2^{nR}$ and every $R<1$. Sending
the full record attains fidelity one, so the unassisted asymptotic rate is one
bit per pair. The public notebook's earlier theorem gives
$F_n^*(1)=\cos^{2n}(\pi/16)$, exact recovery only at $L\ge2^n$, and a
conditional-mutual-information lower bound of approximately $0.233327$ bits
per pair. The materials separate these older facts from the current audit.

### Why it matters

The classical environment record is a recovery resource. Preshared entanglement
can change what a classical message can remotely steer, but the sender has no
quantum communication and the shared state is independent of the record. The
answer would distinguish genuine entanglement-assisted record compression from
an information-bearing shared seed, and would give an operational meaning to
the gap between the old mutual-information lower bound and the unassisted rate.

### How an answer can be checked

For the assisted problem, state the shared state $\sigma_{S_nR_n}$, its finite
dimension for each $n$, the allowed sender instrument, the classical message
alphabet, and the receiver's decoder. Prove matching upper and lower bounds on
$R_{\mathrm{EA}}$, or provide a certified optimality gap and a strong-converse
exponent. The shared state must be independent of $x$ and no quantum system may
be transmitted. Reproduce the unassisted Gram-matrix calculation, Boolean-cube
pairing construction, and Hamming-ball converse in the materials. A secondary
finite-curve answer must specify the fidelity convention and decoder class for
every $n,L$.

### Sources

- [Existing record-length theorem in the public notebook](https://github.com/JHollenb/jacobs-notebook/blob/3f0c943538f079e1981f2b72c1ca6a0ecf4b2dae/quantum/solved/record-length-for-monitored-clifford-circuits.md).
- [Gregoratti and Werner, environment-assisted correction](https://arxiv.org/abs/quant-ph/0403092).
- [Current-wave proof, exact checker, and replay trace](./README.md).

### Materials

[Proof, exact finite checks, output, and redacted trace](./)

### Tools used

OpenAI Codex, Python exhaustive finite examples, and analytic Gram bounds.

### AI trajectory

[Selected redacted current-audit record](./trace/events.jsonl)

### Contributors

Jake Holl | Independent researcher | | JHollenb | proposer
