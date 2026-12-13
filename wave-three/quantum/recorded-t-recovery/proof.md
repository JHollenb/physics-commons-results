# Baseline proof: classical record rate after random recorded T gates

Consider $n$ Bell pairs. On the receiver's halves, apply

$$
U_x=\bigotimes_{i=1}^nT^{x_i},
\qquad T=\operatorname{diag}(1,e^{i\pi/4}),
$$

for a uniform record $x\in\{0,1\}^n$. The sender knows the record and sends
one of $L$ classical messages. The receiver gets the message and the modified
halves, then applies an arbitrary joint decoder. There is no preshared
entanglement in this baseline. Let $F_n^*(L)$ be the optimum entanglement
fidelity.

## High-message fidelity curve

Set $N=2^n$ and $c=\cos(\pi/8)$. For a deterministic encoder, let $B$ be
one nonempty message bin. Shared randomness only convexifies deterministic
protocols, so it cannot improve the maximum. Let $v_x$ be the normalized
vectorization of $U_x^\dagger$. If $J$ is the normalized Choi state of a
decoder, then the fidelity at record $x$ is

$$
F_x=\langle v_x,Jv_x\rangle.
$$

This follows because both sides equal

$$
d^{-2}\sum_i\left|\operatorname{Tr}(K_iU_x)\right|^2,
\qquad d=2^n,
$$

after writing $J$ in Kraus form. Therefore the sum of fidelities over $B$ is
bounded by the largest eigenvalue of

$$
\sum_{x\in B}|v_x\rangle\langle v_x|.
$$

The nonzero eigenvalues are those of the Gram matrix on $B$. Its entry
magnitudes are $c^{d_H(x,y)}$, because the one-qubit normalized trace overlap
has magnitude

$$
\frac{|1+e^{i\pi/4}|}{2}=c.
$$

The absolute row sum is at most $1+c(|B|-1)$. Summing over the $L$ bins and
dividing by $N$ gives

$$
F_n^*(L)\le c+(1-c)LN^{-1}.
$$

When $L\ge N/2$, choose $N-L$ disjoint one-bit-flip pairs from a perfect
matching of the Boolean cube and put the remaining records into singleton bins.
Singletons decode exactly. For a paired bin, undo the known gates and apply the
halfway phase correction $T^{-1/2}$ to the uncertain bit. Each record in the
pair has fidelity $(1+c)/2$. Thus

$$
F_n^*(L)=c+(1-c)L2^{-n},
\qquad 2^{n-1}\le L\le2^n.
$$

For example, with $n=2$, $F_2^*(2)=(1+c)/2$,
$F_2^*(3)=(3+c)/4$, and $F_2^*(4)=1$.

## Strong converse below one bit per pair

Let

$$
V(n,r)=\sum_{j=0}^r\binom nj.
$$

At most $V(n,r)$ records in a bin's Gram row are within Hamming distance $r$
of its center. Every remaining entry has magnitude at most $c^{r+1}$. Thus
the bin eigenvalue is at most

$$
V(n,r)+|B|c^{r+1},
$$

and averaging over all records yields

$$
F_n^*(L)\le2^{-n}LV(n,r)+c^{r+1}.
$$

If $L\le2^{nR}$ with $R<1$, choose $0<\delta<1/2$ with
$h_2(\delta)<1-R$, and put $r=\lfloor\delta n\rfloor$. Both terms decay
exponentially. Sending the full record attains fidelity one at rate one. Hence
the minimum asymptotic unassisted record rate for fidelity tending to one is one
bit per pair, with a strong converse for every fixed lower rate.

## Relation to older work and open boundary

The public notebook's recorded-$T$ theorem established the exact one-message
value

$$
F_n^*(1)=\cos^{2n}(\pi/16),
$$

and exact recovery only when $L\ge2^n$, together with a conditional-mutual-
information lower bound of approximately $0.233327$ bits per pair. The current
wave audit supplies the joint-decoder Gram upper bound, the paired construction,
and the strong converse. The mutual-information bound is not an operational
replacement for the exact one-bit rate.

The primary open question is the corresponding asymptotic rate with preshared
entanglement. For each $n$, allow an arbitrary finite-dimensional shared state
$\sigma_{S_nR_n}$ independent of $x$. The sender can perform any local
instrument on $S_n$ conditioned on $x$ and send only a classical message
$W\in[L_n]$. The receiver has $R_n$, the transformed Bell halves, and $W$, and
can perform any joint decoder. Determine the infimum of
$\limsup_n n^{-1}\log_2L_n$ over protocols with fidelity tending to one. The
answer should state whether arbitrary growth of $\dim S_nR_n$ matters and give a
strong-converse exponent if the rate is below optimum.

The secondary problem is the exact unassisted curve for
$1<L<2^{n-1}$.

## References

- [Notebook record-length theorem](https://github.com/JHollenb/jacobs-notebook/blob/3f0c943538f079e1981f2b72c1ca6a0ecf4b2dae/quantum/solved/record-length-for-monitored-clifford-circuits.md).
- Gregoratti and Werner, *On quantum error-correction by classical feedback in
  discrete time*, https://arxiv.org/abs/quant-ph/0403092.
