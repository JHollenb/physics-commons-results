# Exact baseline for the loaded JT C28 receiver

Use the [protocol and field normalization](proposal.md). The initial Bell pair is normalized and the full laboratory gates leave all occupations available. The opening alone uses the C28 projection.

With the opening off, $J_0=I_T/2\otimes |0\rangle\langle0|_B$. Indeed $G_L$ and $G_R$ commute by opposite-boundary locality. Move $G_R$ first. Since $h(H_R)\eta=0$, every Bob generator kills $|0\rangle_B\otimes\eta$. Alice's remaining unitary disappears under the partial trace.

There is a direct two-block test with the opening on. The parity of the sum of the signal occupation and the three qubit bits starts even and is conserved. Each laboratory interaction flips one bit and changes signal number by one, while the support opening preserves signal number. Thus $J_1$ commutes with reference–Bob parity after tracing out the other factors. In basis $(00,01,10,11)$ let $p_{ab}=(J_1)_{ab,ab}$, $z=(J_1)_{00,11}$ and $y=(J_1)_{01,10}$. Partial transposition exchanges the two off-diagonal coherences. The block determinants are

$$
\delta_e=p_{00}p_{11}-|y|^2,\qquad
\delta_o=p_{01}p_{10}-|z|^2.
$$

Each Hermitian block has nonnegative diagonal, so the requested sign equals the sign of $\min(\delta_e,\delta_o)$. This identity leaves the two continuum determinants unevaluated.

## Error certificate

Provide reproducible code, error bounds and outward-rounded data. For example, if a Hermitian approximation $\widehat J$ satisfies $\|\widehat J-J_1\|_1\le\epsilon$ in trace norm, the least eigenvalue after partial transpose changes by at most $\epsilon$. Partial transpose preserves the Hilbert–Schmidt norm, which bounds operator norm and is bounded by trace norm. The error proof must cover every approximation used, including any auxiliary energy, occupation or primary truncation, quadrature, propagation and rounding. Expert review can check the continuum estimates and a program can replay the finite enclosures. Agreement of finite grids alone cannot decide the sign.
