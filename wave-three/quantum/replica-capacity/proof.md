# Baseline proof: finite permutation moments leave capacity undetermined

For each integer $m\ge2$, there are two finite-dimensional channels from a
qubit, with a common output system, whose unassisted quantum capacities are
$1/2$ and $0$ qubits per use. For every $r\le m$, every list of input density
operators $\rho_1,\ldots,\rho_r$, and every output permutation $\pi\in S_r$,
they agree on

$$
\operatorname{Tr}\!\left[V_\pi\bigotimes_{j=1}^r\mathcal N(\rho_j)\right].
$$

These are product-input output permutation observables. A separate measurement
of the classical flag distinguishes the channels.

## Construction

Take rational nodes $x_0=\epsilon,x_1=1,\ldots,x_{m-1}=m-1$, with
$0<\epsilon<1$, and set

$$
c_i=\frac{(-1)^{m-1}}{x_i^2\prod_{j\ne i}(x_i-x_j)}.
$$

For $2\le r\le m$, the sum $\sum_i c_i x_i^r$ is zero. This is the leading
coefficient identity for the Lagrange interpolant of $x^{r-2}$ on the $m$
nodes. Clear denominators and use positive and negative integer multiplicities
to form two multisets whose power sums agree at orders $2,\ldots,m$. As
$\epsilon\downarrow0$, the positive trace contribution at $x_0$ diverges like
$1/\epsilon$ while the negative contributions stay bounded. Choose
$\epsilon$ so the two traces are $s\ge3t$. Add the same eigenvalue
$(s-3t)/2$ to both multisets. Their traces then have ratio $3:1$, and the
higher power-sum equalities remain true. Divide both spectra by their combined
trace and call the resulting positive matrices $A,B$, so

$$
\operatorname{Tr}A=3/4,\qquad \operatorname{Tr}B=1/4.
$$

Zero padding gives a common ancillary output dimension. On orthogonal success
and erasure sectors define

$$
\mathcal N_+(\rho)=(\rho\otimes A)\oplus(\operatorname{Tr}\rho)B,
\qquad
\mathcal N_-(\rho)=(\rho\otimes B)\oplus(\operatorname{Tr}\rho)A.
$$

Measuring the flag, discarding the ancillary state, and appending the correct
branch state shows exact simulations in both directions with qubit erasure
channels of success probabilities $3/4$ and $1/4$. Therefore their quantum
capacities are $1/2$ and $0$, using the erasure-channel capacity formula.

For a cycle of length $r$, the output permutation observable is

$$
\operatorname{Tr}(A^r)\operatorname{Tr}(\rho_{i_1}\cdots\rho_{i_r})
+\operatorname{Tr}(B^r),
$$

up to the cyclic ordering selected by the cycle. Interchanging $A$ and $B$
leaves this fixed for $2\le r\le m$. Disjoint cycles multiply, and singleton
cycles equal one, so all permutation observables through order $m$ agree.

## Exact worked example

For $m=2$, choose $\epsilon=1/4$. The normalized spectra are

$$
A=\{(1/96)^{\times64},1/12\},
\qquad
B=\{(1/24)^{\times4},1/12\}.
$$

They have traces $3/4$ and $1/4$, while

$$
p_2(A)=p_2(B)=1/72,
\qquad p_3(A)=1/1536\ne1/1152=p_3(B).
$$

Thus the complete two-copy permutation data coincide, but the three-cycle
coefficient differs. This is also the first fixture emitted by the exact
checker.

## Exact rank threshold in this model

Suppose each branch state has rank at most $D$. At each cycle length $r\ge2$,
pure qubit inputs can make the cyclic input trace zero or one. The resulting
observables isolate $p_r(A)=\operatorname{Tr}(A^r)$ and
$p_r(B)=\operatorname{Tr}(B^r)$. The $D$ power sums at orders
$2,\ldots,D+1$ determine each nonnegative spectrum, padded with zeros, by
nonnegative power-sum uniqueness. Hence $D+1$ is sufficient for the success
probability, and for deciding whether the flagged erasure capacity is positive.
The uniqueness fact is Proposition 24 of Melánová, Sturmfels and Winter.

The order cannot be lowered uniformly. For a strictly positive simple $D$-point
spectrum, hold the power sums at orders $2,\ldots,D$ fixed. The gradients of
those constraints and of the trace form a Vandermonde matrix after nonzero row
rescaling, so the implicit function theorem gives two nearby spectra with the
same constrained moments and different traces. Put them in opposite flag
sectors, normalize by their combined trace, and swap the sectors. The two
channels agree through order $D$, but one success probability is above one half
and the other below it. For $D=1$, use any two unequal positive one-point
spectra. This proves sharpness for the exact flagged model.

## Proposed open extension

The exact threshold does not solve the noisy problem. Given
$\lVert\widehat p-p\rVert_\infty\le\varepsilon$ for the two branch moment
vectors at orders $2,\ldots,D+1$, determine the sharp minimax error in the
inferred success probability, or the smallest margin that certifies $q>1/2$,
when eigenvalues may approach zero. The answer should state its dependence on
$D$ and $\varepsilon$, and should include
matching adversarial spectra.

The question is for the fixed output-only permutation observable family. Since
product input operators span the input operator space, adding an input ancilla
without changing that family cannot evade equality by linearity. A protocol
with unrestricted ancillary output readout is a different tomography problem
and should be identified as such rather than counted as a solution here.

## References

- Bennett, DiVincenzo and Smolin, *Capacities of Quantum Erasure Channels*,
  https://arxiv.org/abs/quant-ph/9701015.
- Melánová, Sturmfels and Winter, *Recovery from Power Sums*, Proposition 24,
  https://arxiv.org/abs/2106.13981.
- Cubitt, Elkouss, Matthews, Ozols, Pérez-García and Strelchuk,
  *Unbounded number of channel uses may be required to detect quantum
  capacity*, https://arxiv.org/abs/1408.5115.
