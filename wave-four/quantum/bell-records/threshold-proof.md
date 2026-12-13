# Scale of the first jitter threshold

Use the timing channel in the accompanying proposal with $p=109$, $L=27$,
$r_n=27p^{n-1}$, $T$ uniform on $\mathbb Z_{r_m}$, $T_n=T\bmod r_n$, and
$Y=f(T+J)$ for the independent three-point jitter $J$. All entropies are in
bits. Write $w_n=(p-1)p^{n-1-m}$, $w_0=p^{-m}$, and $W=1-w_0$.
Let $h=H(J)=H(1-\delta,\delta/2,\delta/2)$.

## A uniform lower bound over all deterministic flags

Represent the loss relative to $W\log_2 L$ by

$$
\mathcal D_\delta(f)
=W(\log_2 L-H(Y))+W H(Y\mid T)+\sum_{n=1}^m w_n I(T;Y\mid T_n).
$$

This follows by the chain rule applied to
$\sum_nw_n[\log_2 L-I(T_n;Y)]$. For the residue flag $f_0(z)=z\bmod L$, we
have $H(Y)=\log_2 L$ and $H(Y\mid T_n)=H(Y\mid T)=h$, so its loss is $Wh$.

Let $\epsilon$ be the smallest disagreement probability
$\Pr[f(T)\neq \pi(T_1)]$ over permutations $\pi$ of the $L$ labels. Choose
a minimizing permutation. By the union bound, the three values
$f(t-1),f(t),f(t+1)$ all agree with this permutation of the corresponding
residues except on a set of $t$ of probability at most $3\epsilon$. On that
good set the three labels are distinct and $H(Y\mid T=t)=h$. Therefore
$H(Y\mid T)\ge(1-3\epsilon)h$.

To bound the other terms, let $b$ be the average, over $T_1=r$, of
$1-\max_j \Pr[f(T)=j\mid T_1=r]$. For $0\leq\delta\leq1/4$,

$$
I(T;Y\mid T_1)\ge \frac{b}{8\ln 2}.
$$

Indeed, write $P_t$ for the law of $Y$ at $T=t$ and $P_r$ for its average
on the fiber $T_1=r$. If two independent $t,t'$ in the fiber give distinct
values of $f$, then $\operatorname{TV}(P_t,P_{t'})\ge 1-2\delta\ge1/2$.
Their probability of giving distinct values is at least the fiber's modal
error, since $\sum_j p_j^2\le\max_j p_j$. Squared triangle inequality gives
$\mathbb E_{t,t'}\operatorname{TV}(P_t,P_{t'})^2\le4\mathbb E_t\operatorname{TV}(P_t,P_r)^2$.
Pinsker's inequality in bits gives the stated bound after averaging fibers.

If the modal assignment $r\mapsto\arg\max_j\Pr[f(T)=j\mid T_1=r]$ is a
permutation, then $b=\epsilon$. If it is not a permutation and
$b\ge1/(2L)$, then $b\ge\epsilon/(2L)$ because $\epsilon\le1$. Otherwise
some label has zero mass under the modal assignment. The law of $Y$ is the
law of $f(T)$ because $T+J$ is uniform. It lies within total variation $b$
of that missing-label law, so is at least $1/L-b>1/(2L)$ away from uniform.
Pinsker's inequality then gives $\log_2 L-H(Y)\ge1/(2L^2\ln 2)$.
In all cases, with the conservative constant $c=1/(16L^2\ln 2)$,

$$
\log_2 L-H(Y)+I(T;Y\mid T_1)\ge c\epsilon.
$$

Since $W\ge w_1$, these estimates imply

$$
\mathcal D_\delta(f)-\mathcal D_\delta(f_0)
\ge \epsilon\,[c w_1-3Wh].
$$

Thus the residue flag is optimal for every jitter with
$H(J)\le c w_1/(3W)$. The entropy is increasing on $[0,1/4]$.
For $\delta=A p^{-m}/m$ with constant $A>0$ we have
$p^m H(J)\to A\log_2 p$, so the bound gives

$$
\liminf_{m\to\infty} m p^m\delta_c(m)\ge \frac{c(p-1)}{3\log_2p}>0.
$$

## A periodic family of competing flags

Use the map $f_2(z)=\lfloor (z\bmod r_2)/p\rfloor$. It uses $L$ equal bins
and repeats on every period $r_2$, including when $m>2$. In each period, only
the first and last tick of each arc can cause an adjacent-bin label error.
Thus for every $n\ge2$, $H(Y\mid T_n)=(2/p)h_2(\delta/2)$, where $h_2$ is
binary entropy. For $n=1$, the conditional law of $T_1$ given an output
label is a cyclic shift of the vector

$$
y_\delta=(5-\delta,4+\delta/2,4+\delta/2,4,\ldots,4)/p
$$

with 24 trailing fours. Each arc has four complete copies of the 27
residues and one extra endpoint residue. The extra residue is mixed by the
three-point jitter; uniformity means $H(Y\mid T_1)=H(y_\delta)$.
The capacity difference over the residue flag is therefore exactly

$$
Q_{m,\delta}(f_2)-Q_{m,\delta}(f_0)
=Wh-w_1H(y_\delta)-(W-w_1)\frac{2}{p}h_2(\delta/2).
$$

At $\delta=A p^{-m}/m$, multiplying the right side by $p^m$ and taking the
limit gives $(1-1/p)A\log_2 p-(p-1)H(y_0)$. Any strictly positive value
gives a competitor before or at that jitter. Hence

$$
\limsup_{m\to\infty} m p^m\delta_c(m)
\le\frac{p H(y_0)}{\log_2p}<\infty.
$$

These two bounds prove $\delta_c(m)=\Theta(p^{-m}/m)$. The proposal asks for
the limit of the normalized threshold. Neither argument identifies it.
