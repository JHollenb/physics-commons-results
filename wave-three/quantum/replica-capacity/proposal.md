# [New problem] Robust capacity from noisy permutation moments

### Field

Quantum information, quantum channels, and capacity identification.

### Statement

Fix a rank bound $D\ge1$ and consider the flagged qubit channels

$$
\mathcal N_+(\rho)=(\rho\otimes A)\oplus(\operatorname{Tr}\rho)B,
\qquad
\mathcal N_-(\rho)=(\rho\otimes B)\oplus(\operatorname{Tr}\rho)A,
$$

where $A,B\succeq0$ have ranks at most $D$, share an output ancillary space
after zero padding, and $\operatorname{Tr}A+\operatorname{Tr}B=1$. An
experimenter may prepare product input states and measure output permutation
observables of copy orders $r=2,3,\ldots$. Determine the sharp stability of the
success probability $q=\operatorname{Tr}A$, and in particular of the positive
capacity condition $\max(0,2q-1)>0$, when the branch moments are noisy.

The exact baseline in the materials proves that $D+1$ orders suffice in this
flagged model and that order $D$ can fail. The open problem is precise: define

$$
p=(p_2(A),\ldots,p_{D+1}(A),p_2(B),\ldots,p_{D+1}(B)),
\qquad p_r(X)=\operatorname{Tr}(X^r),
$$

assume $\lVert\widehat p-p\rVert_\infty\le\varepsilon$, and determine the
sharp minimax error

$$
\inf_{\widehat q}\sup\left\{|\widehat q(\widehat p)-q|:\
A,B\succeq0,\
\operatorname{rank}(A),\operatorname{rank}(B)\le D,\
\operatorname{Tr}A+\operatorname{Tr}B=1,\
\lVert\widehat p-p\rVert_\infty\le\varepsilon\right\},
$$

where $q=\operatorname{Tr}A$ and the infimum ranges over estimators based only
on $\widehat p$. Equivalently, for a promised gap $\gamma>0$, characterize the
smallest $\varepsilon$ that decides $q\le1/2$ versus $q\ge1/2+\gamma$,
including the boundary where eigenvalues approach zero.

The observable family is output-only permutation data. Product input operators
span the input operator space, so adding an input ancilla without changing the
measured family does not evade equality by linearity. Unrestricted ancillary
output readout is a different tomography problem and is outside this question.

### Best known result

For every $m\ge2$, the materials give rational finite-dimensional channels of
capacities $1/2$ and $0$ whose complete product-input output permutation data
agree through order $m$. At $m=2$, the exact spectra are

$$
A=\{(1/96)^{\times64},1/12\},
\qquad
B=\{(1/24)^{\times4},1/12\},
$$

with equal second power sum $1/72$ and unequal third power sums
$1/1536$ and $1/1152$. For rank at most $D$, the $D$ orders
$2,\ldots,D+1$ determine the nonnegative branch spectra by power-sum
uniqueness, while an implicit-function construction gives indistinguishable
rank-$D$ pairs through order $D$. The erasure-capacity step uses Bennett,
DiVincenzo and Smolin. The power-sum step uses Proposition 24 of Melánová,
Sturmfels and Winter.

### Why it matters

Replica and permutation observables are finite-copy diagnostics for channels and
many-body processes, but exact identifiability does not provide a useful noisy
capacity certificate near a singular spectrum. A sharp modulus would say when
finite-copy data can certify a positive capacity margin and how the answer
degrades as a branch eigenvalue approaches zero.

[PC-306](https://openrsi.foundation/openrsi-physics/#commons/p/PC-306) asks for the positivity boundary when the transmitted qubit also undergoes dephasing. Here the underlying erasure channel has known capacity as a function of $q$. The challenge is to estimate $q$ from a restricted family of noisy observations.

### How an answer can be checked

State the estimator class and prove a uniform upper error bound for the
explicit $\ell_\infty$ moment-error model, together with matching adversarial
spectra or a certified optimality gap. Reproduce the exact rational fixtures,
the cycle-moment reduction, and the rank-$D$ threshold in the materials. A
tomography protocol with ancillary output readout must be labeled as a change
of observable model rather than counted against this output-only problem.

### Sources

- [Bennett, DiVincenzo and Smolin, quantum erasure-channel capacities](https://arxiv.org/abs/quant-ph/9701015).
- [Melánová, Sturmfels and Winter, recovery from power sums, Proposition 24](https://arxiv.org/abs/2106.13981).
- [Cubitt et al., unbounded channel uses and quantum-capacity detection](https://arxiv.org/abs/1408.5115).
- [Current-wave proof, exact checker, and replay trace](./README.md).

### Materials

[Proof, exact checks, output, and redacted trace](./)

### Tools used

OpenAI Codex, Python exact rational arithmetic, and analytic power-sum arguments.

### AI trajectory

[Selected redacted current-audit record](./trace/events.jsonl)

### Contributors

Jake Holl | Independent researcher | | JHollenb | proposer
