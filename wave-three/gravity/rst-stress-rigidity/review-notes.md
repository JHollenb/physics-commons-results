# RST endpoint follow-ups

These notes supplement the two proof packages linked in the [PC-5 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/692). They concern the specified outgoing ordinary current. Jacob Hollenbeck, Independent researcher. GPT-6.3 Astra advised on the proof details below.

## Sharp seam and normal states

In the [sharp-seam proof](https://github.com/JHollenb/physics-commons-results/blob/f49e6bd2d729f88d37bd0bf00c2e8a639a4a2091/wave-two/black-holes/pc5-rst-affine-followup/proof-excerpt.md), the bounded averages \(S_N\) belong to a fixed interval algebra \(\mathcal A(I)\). Their vacuum means tend to \(a\) and their vacuum variances tend to zero, so \((S_N-a)\Omega\to 0\). The vacuum is cyclic for the commutant by Reeh–Schlieder. Since the operators are uniformly bounded and commute with that commutant, convergence on its vacuum orbit gives strong convergence on the full current Hilbert space. Bounded continuous functional calculus now justifies the test \(g(S_N)\) against normal states on \(I\).

The spectral obstruction uses the covariance \(U(t)QU(t)^*=Q+tI\) for all real \(t\) and self-adjoint \(Q\). In particular it also applies if a proposed seam label satisfies that covariance in a larger algebra. The sharp result remains formulated for the specified affine action.

## Smooth collar

### Finite clocks

Keep the hypotheses and normalization from the [pinned proof](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/gravity/rst-stress-rigidity/proof.md). Write \(v=e^{-\xi}\), and choose a smooth cutoff \(\chi\) equal to one on \([-1,1]\) and zero outside \([-2,2]\), with values in \([0,1]\). Let \(v_R=1+\chi(u/R)(v-1)\) and \(D_R=\int(v_R-1)\,du\). For a smooth unit-integral bump \(\psi\) in \((0,1)\), take

\[
r_R'(u)=v_R(u)-D_R R^{-2}\psi((u-3R)/R^2),\qquad r_R(0)=r(0).
\]

Since \(D_R=O(R)\), the correction is uniformly \(O(R^{-1})\) and keeps the slope positive for large \(R\). The two tail translations agree because \(\int(r_R'-1)\,du=0\). Thus \(r_R\) extends to a smooth circle diffeomorphism and is implemented in the conformally covariant current representation. It agrees with \(r\) on \([-R,R]\). With \(g_R=(r_R')^{-1/2}\), the identity in the pinned proof is exact after integration by parts. The square \(\|g_R'-\xi' g_R/2\|_2^2\) tends to zero by the \(L^2\) tail bound on \(\xi'\), the \(O(R^{-1/2})\) cutoff derivative norm and the \(O(R^{-2})\) compensating bump derivative norm. Dominated convergence applies to the flux integral. The transformed translation energies therefore tend to \(E_r\).

### Mutual information on half-lines

For the left current half-line \(L_x\) and right commutant \(R_x\), first work in the affine vacuum representation with a finite reference \(A\) and a finite-rank joint state. Purify the state using \(B\), padding the two reference spaces to the same dimension. Use \(\mathrm{Bell}_{AB}\otimes\Omega\) as the reference vector. For \(M_x=\mathcal B(A)\,\bar\otimes\,L_x\) acting trivially on \(B\), \(M_x'\) is \(R_x\,\bar\otimes\,\mathcal B(B)\). The relative-entropy sum rule for the half-sided modular inclusion gives the sum of the two monotonicity differences

\[
[D(M_b)-D(M_a)]+[D(M_a')-D(M_b')]=2\pi(b-a)\langle H\rangle .
\]

Here \(D\) compares the purified state and the reference on the indicated algebra. The ancilla contributes zero to the full modular-generator difference because its reference marginal is tracial. The tensor-product chain rule gives \(D(M_x)=I(A:L_x)+D(\rho_A\|\mathrm{tr}_A)+D(\rho_{L_x}\|\omega_{L_x})\). The last term is monotone with \(x\), and the entire commutant difference is nonnegative. This yields \(I(A:L_b)-I(A:L_a)\le 2\pi(b-a)\langle H\rangle\). The lower bound is data processing. [Ceyhan and Faulkner, Lemma 1 and Eq. (2.19)](https://arxiv.org/abs/1812.04683)

For the domain of the sum rule, one can first use finite sums of reference vectors tensored with \(W(h)\Omega\), for real smooth \(h\) supported in a fixed bounded interval strictly to the left of \(a\). A single Weyl vector has finite comparison relative entropies on the two half-lines at \(a\). It is vacuum on the right and its left relative entropy is the finite dilation energy of the local excitation. For a finite sum, its density functional is bounded by a finite multiple of a mixture of the component functionals. Convexity and the relative-entropy decomposition for mixtures then give finiteness. This span is a form core for \(H^{1/2}\). Local density follows from Reeh–Schlieder. Smearing translations with a smooth compact time kernel supported close to zero turns norm approximation using a slightly smaller interval into form-norm approximation within the original interval. Riemann sums of translated smooth Weyl vectors give the required approximants. Finite spectral truncations of a finite-energy normal joint density converge in trace norm and in energy after normalization. For the state limit the mutual information differences converge by continuity of conditional entropy with finite \(A\), restricting the padded reference back to the original reference support.

Apply this affine bound in each implemented clock \(r_R\). The endpoints are \(r(a)\) and \(r(b)\) for all sufficiently large \(R\), and the energies tend to \(E_r\). This gives the claimed collar bound without requiring finite relative entropies for the original state at the two cuts.

### Zero energy and the benchmark

For a compact transported Weyl test with profile \(\zeta\), put \(F(t)=\rho(CW(t\zeta))\) with \(C\) a bounded reference operator. Differentiate on finite-energy vectors and move the creation operator to the left and the annihilation operator to the right. The canonical commutation relations give

\[
|F'(t)+t\|\zeta\|^2 F(t)|\le 2\|C\|\|k^{-1/2}\zeta\|\sqrt{E}.
\]

The annihilation estimate follows from the quadratic form of the positive translation energy. Integrating with the Gaussian factor from zero to one gives the bound in the pinned proof. At zero limiting adapted energy every compact test, including products of Weyl operators by the Weyl relations, has the conditional adapted-vacuum expectation.

The unequal-slope benchmark has a direct bounded-observable test for global nonnormality. Let \(r'\) tend to \(a_-\) and \(a_+\) at the two ends, with distinct positive limits. Use opposite-side profiles concentrated near \(-1,1\), dilated to scales \(4^j\) with disjoint supports. In the limit the same-side variances are the ordinary vacuum ones. The cross kernel has factor \(a_-a_+/(a_+y-a_-x)^2\), while the ordinary vacuum gives \(1/(y-x)^2\). At \((x,y)=(-1,1)\) the first factor is strictly smaller, so narrow positive profiles distinguish the limits. Uniform positive bounds on the slope give covariances between different scales bounded by a constant times \(4^{-|j-k|}\). Averages of real parts of the Weyl operators have vanishing vacuum variance and converge strongly to the vacuum constant in affine Fock space. For strong convergence, discard finitely many terms to commute with any compactly supported local test and use density of those tests on the vacuum. The adapted vacuum has a different limiting mean, so it is not globally normal in that representation. This argument uses only the asymptotic slopes and the current two-point function.
