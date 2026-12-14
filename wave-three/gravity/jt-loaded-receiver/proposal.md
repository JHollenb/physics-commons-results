# Loaded JT C28 receiver with three weighted pulses per side

Determine whether the least eigenvalue of the partial transpose $J_1^{T_B}$ is **negative, zero or positive** for the continuum channel below. The reference and Bob are qubits. The opening acts only when both boundary energies are at most 28. All six laboratory gates act on the full Hilbert space. Every displayed decimal defining the protocol is exact.

**JT system.** Use $\hbar=1$, the canonical length $\ell$ and boundary dilaton $\phi_b=3$. There are two independent free bosonic species, signal and support, both of lowest weight $\Delta=1$. Use

$$
\mathcal H=L^2(\mathbb R,d\ell)\otimes
\Gamma_s\!\left(L^2((0,\infty),dp)\otimes\mathbb C^2\right)
$$

with symmetric Fock space $\Gamma_s$ and vacuum $\Omega$. On both species let $Q=d\Gamma(p)$ and $P=d\Gamma(-i(p\partial_p+1/2))$, where $d\Gamma$ sums over particles. Define

$$
L_0=-\tfrac12\partial_\ell^2+(Q+2)e^{-\ell},\qquad
(V\psi)(\ell)=e^{i\ell P/2}\psi(\ell),\qquad
H_R=V L_0 V^*/6,\quad H_L=\Theta H_R\Theta .
$$

Use the nonnegative closed form sum for $L_0$. The antiunitary $\Theta$ is complex conjugation in length and momentum coordinates followed by the Hankel transform with kernel $\mathrm{J}_1(2\sqrt{pv})\,dv$ on every particle, preserving species. Here the kernel uses the order-one Bessel function. The strongly commuting Hamiltonians have energy convention $E_i=s_i^2/12$, $s_i\ge0$. Write $H=H_L+H_R$.

For either species $c$, write $\Phi_c(f)=a_c^\dagger(f)+a_c(f)$ with the usual bosonic commutation relations in $dp$. Our canonical boundary forms are

$$
O_R^c=e^{-\ell/2}\Phi_c(\sqrt p),\qquad O_L^c=\Theta O_R^c\Theta .
$$

This is **one half** of Xu's weight-one field in Eq. (2.10) of [On JT boundary algebras](https://arxiv.org/html/2611.15452v1), for both species. Only the bounded sandwiches $B_i^c=e^{-0.45H_i}O_i^c e^{-0.45H_i}$ enter the protocol. Equivalently, with $f_n(p)=\sqrt p\,\mathbf1_{[1/n,n]}(p)$, use the strong limit

$$
B_R^c=V\left(\lim_{n\to\infty}e^{-0.075L_0}
e^{-\ell}\Phi_c(f_n)e^{-0.075L_0}\right)V^*,\qquad
B_L^c=\Theta B_R^c\Theta .
$$

**Input.** Let $F(x)=140\int_0^{\max(0,\min(1,x))} u^3(1-u)^3\,du$ and put

$$
l(E)=F(1-E/0.58),\qquad h(E)=F((E-0.72)/0.88).
$$

With $\psi(\ell)=\exp[-((\ell-1.65)/0.58)^2/2-1.3i\ell]$, set

$$
\xi=l(H_R)e^{-0.45H_R}(\psi\otimes\Omega),\qquad
\eta=e^{-3.7iH}\xi/\|\xi\|.
$$

On the matter vacuum sector $H_L=H_R$. Apply the heat factor and the cold filter only once each. Equivalently the vacuum transform of $\psi$ is its integral against $2K_{2is}(4e^{-\ell/2})\,d\ell$, in measure $s\sinh(2\pi s)\,ds/\pi^2$. Start reference $T$, Alice $A$, Bob $B$ and the JT system in

$$
|\Psi\rangle=\frac{|00\rangle_{TA}+|11\rangle_{TA}}{\sqrt2}\otimes |0\rangle_B\otimes\eta .
$$

**Laboratory gates.** For boundary $i=L$ (Alice) use the interval $[-3.15,-1.20]$ and for $i=R$ (Bob) use $[1.15,3.10]$. Let $m_i,d_i$ be its midpoint and half-width. On **each** side take the same three ordered nodes, quadrature weights and complex coefficients

$$
(x_1,x_2,x_3)=(-\sqrt{3/5},0,\sqrt{3/5}),\qquad
(b_1,b_2,b_3)=(5,8,5)/9,
$$

$$
\begin{aligned}
w_1&=0.05179609672131554-0.998657681272435i,\\
w_2&=0.10744133330642712-0.06587399966303796i,\\
w_3&=0.14510917664915576+0.3921061450718098i .
\end{aligned}
$$

These are fixed inputs. The calibration tags $(0,1,7)$ add no phase. Set $t_{ij}=m_i+d_i x_j$ and use the common interaction picture

$$
\begin{aligned}
a_{ij}&=0.2\,d_i b_j\,w_j\exp\!\left(1-\frac{1}{1-x_j^2}+0.74\mathrm i\,t_{ij}\right),\\
D_{ij}&=a_{ij} e^{\mathrm i t_{ij}H}\,
l(H_i) B_i^{\rm signal} h(H_i)\, e^{-\mathrm i t_{ij}H},\\
G_{ij}&=\exp\!\left[-\mathrm i
\begin{pmatrix}0&D_{ij}^*\\D_{ij}&0\end{pmatrix}\right],\qquad
G_i=G_{i3}G_{i2}G_{i1}.
\end{aligned}
$$

The block basis is $(|0\rangle,|1\rangle)$ of the local qubit. All gates act trivially on unmentioned factors.

**Opening and readout.** Define $P_i=\mathbf1_{[0,28]}(H_i)$, $P_{28}=P_LP_R$ (so $s_L,s_R\le\sqrt{336}$ on its range), and

$$
X_L=P_{28}B_L^{\rm support}P_{28},\qquad
X_R=P_{28}B_R^{\rm support}P_{28}.
$$

The fields commute because each is its one-sided compression $P_iB_i^{\rm support}P_i$ times the opposite projection, and opposite boundary algebras commute. Insert the opening once at time zero,

$$
A_{\rm open}=1.3\int_0^1\exp\!\left(1-\frac{1}{1-u^2}\right)du,\qquad
U_0=I,\qquad U_1=\exp(+0.70\mathrm i A_{\rm open} X_LX_R).
$$

It acts as identity on $(1-P_{28})\mathcal H$. The former rescaling by $M=14.085$ cancels exactly between the two fields and the coefficient. No projection is applied to a laboratory gate, to the output, or between stages. Keep all occupations, primary degrees and continuous energies. Define, for $r=0,1$,

$$
J_r=\operatorname{Tr}_{A,\mathcal H}
\big[G_R U_r G_L |\Psi\rangle\langle\Psi|G_L^*U_r^*G_R^*\big].
$$

Transpose Bob in the indicated basis and retain both levels of each qubit without postselection. A solution proves the sign of $\lambda_{\min}(J_1^{T_B})$ for this fixed input and channel.

## How an answer can be checked

Submit a proof of either strict sign with a certified margin, or prove positive semidefiniteness and singularity for the zero case. A proof may use the [two parity determinants](proof.md) or bound the full partial transpose directly.

For a numerical certificate, provide reproducible code, error bounds and outward-rounded data. For example, if a Hermitian approximation $\widehat J$ satisfies $\|\widehat J-J_1\|_1\le\epsilon$ in trace norm, the least eigenvalue after partial transpose changes by at most $\epsilon$. Partial transpose preserves the Hilbert–Schmidt norm, which bounds operator norm and is bounded by trace norm. The error proof must cover every approximation used, including any auxiliary energy, occupation or primary truncation, quadrature, propagation and rounding. Expert review can check the continuum estimates and a program can replay the finite enclosures. Agreement of finite grids alone cannot decide the sign.

## Sources

- [Feng Xu, *On JT boundary algebras* (2026 preprint)](https://arxiv.org/html/2611.15452v1), §§2, 4–7 and 9.1, for the free fields, positive heat, locality and simultaneous energy projections.
- [David K. Kolchmeyer, *von Neumann algebras in JT gravity* (2023)](https://arxiv.org/abs/2303.04701), for the canonical JT setup.
- [M., P. and R. Horodecki, *Separability of Mixed States: Necessary and Sufficient Conditions* (1996)](https://arxiv.org/abs/quant-ph/9605038), for the two-qubit criterion.
