# Exact theorem and six-photon pole certificate

The canonical derivation is
papers/finite-region-quantum-observables/qed-1pr-constant-field.md in the immutable research
revision listed in ../source-map.md.

## Even-helicity identity

Let each on-shell external field strength be self-dual (SD) or anti-self-dual (ASD), and let
$H_S$ be the multilinear one-loop current tensor for a subset $S$. The one-loop duality rule says
$H_S$ is SD when $S$ contains an odd number of SD photons and ASD when it contains an even number.
For antisymmetric tensors, SD×SD (and ASD×ASD) has pure-trace symmetrized product, while SD×ASD
has a symmetric traceless product and zero scalar contraction. Therefore, when the total SD count
$K$ is even, every split $S|S^c$ pairs equal dualities and
$$
q_\mu(H_S)^{\mu\alpha}(H_{S^c})^\nu{}_\alpha q_\nu
=\frac14q^2\,H_S\cdot H_{S^c}.
$$
Summing unordered splits gives
$$
A_N^{\rm red}=A_N^{\rm iso},\qquad A_N^{\rm iso}=\sum_{\{S,S^c\}}H_S\cdot H_{S^c},
$$
which is the multilinear expansion of $\tfrac12H\cdot H$. Thus the EHS even-helicity entries are
definitely halved; this is not an unresolved constant-field-direction choice.

## Odd-helicity sector

When $K$ is odd, every split pairs SD with ASD. The local contraction and every local polynomial in
the two invariants vanish in the odd-helicity sector, but the exchange numerator is a symmetric
traceless tensor contraction and need not vanish. A channel with nonzero numerator at $q^2=0$ is a
massless pole that no local contact term can reproduce.

The exact six-point certificate uses the six incoming null momenta
$$
\begin{array}{lll}
k_1=(-6,0,0,6), & k_2=(6,6,0,0), & k_3=(6,-6,0,0),\\
k_4=(6,0,6,0), & k_5=(-5,-3,0,-4), & k_6=(-7,3,-6,-2),
\end{array}
$$
These six vectors are real, all incoming, null, and satisfy $\sum_i k_i=0$, with metric
$\operatorname{diag}(-1,1,1,1)$ and $\varepsilon^{0123}=+1$. For
$a=(1,0,0,0)$ and $b=(0,1,2,3)$, define
$$
\varepsilon_j=b-a\,\frac{k_j\cdot b}{k_j\cdot a},
\qquad
F_j=\frac{1-is_j*}{2}(k_j\wedge\varepsilon_j),\qquad s_j\in\{+1,-1\}.
$$
The $123$ channel has $q=(6,0,0,6)$ and $q^2=0$; the other three-three denominators, taking the
triple containing leg 1 in lexicographic order, are
$72,-12,84,72,60,12,24,-24,-288$. At an isolated split pole the residue is the product of the
two on-shell one-loop vertices, summed over the internal photon helicity. For odd $K$ and an
allowed odd-size split, the even-helicity one-loop selection rule fixes a unique internal helicity.
Thus other splits with distinct pole loci cannot cancel that isolated residue; coincident loci are
part of the open classification. For a generic quartic weak-field vertex
$\mathcal L_4=c_1(F\cdot F)^2+c_2(F\cdot{}^*F)^2$, the channel numerators, in a common nonzero
normalization, are:

For the displayed $123$ split, the cubic derivative is
$$
H_{123}=8\sum_{\rm cyc}\left[c_1(F_1\cdot F_2)F_3+
c_2(F_1\cdot{}^*F_2)\,{}^*F_3\right].
$$
Contracting this with the complementary triple in the exchange formula gives the normalized
residues below; the common denominator used in the source certificate is
$96{,}268{,}124{,}160/7$.

| dualities | $K$ | normalized $123$ numerator |
|---|---:|---|
| $+-----$ | 1 | $-(67+11i)(c_1-c_2)(c_1+c_2)$ |
| $+++---$ | 3 | $-\tfrac32(67+11i)(c_1-c_2)^2$ |
| $-+++++$ | 5 | $-(67-11i)(c_1-c_2)(c_1+c_2)$ |

The physical weak-field ratios are $(c_1:c_2)=(4:7)$ for spinor QED and $(7:1)$ for scalar QED,
so all three residues are nonzero in both theories. An on-shell deformation keeps all six momenta
null and conserved, has derivative $d(q^2)/dt=-72$ at the displayed point, and leaves the other
channel denominators nonzero; this certifies a simple pole rather than a removable artifact.

## Open boundary

The explicit split sum and the six-point residue are already known in the baseline. What remains is
the all-$N$ closed classification, possible cancellation among channels, the real-kinematics
interpretation of the poles, and a controlled higher-point formula. The issue does not claim that
the odd-helicity question is solved merely because a finite partition formula exists.
