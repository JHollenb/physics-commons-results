# Exact and conditional facts for the loaded C28 receiver

## Exact continuum target

For the \(\Delta=1\) signal field use
\(B_i(\tau)=e^{-\tau H_i}O_i e^{-\tau H_i}\) with \(\tau=0.45\).
The independent support field is heat regularized in the same way. On the
declared C28 spectral corner, the left and right bounded support fields commute.
With \(M=14.085\), \(X=X_L/M\), and \(Y=X_R/M\), joint functional calculus
gives \(U_{28}=e^{i\lambda XY}\) for the negative nominal drive. Quantum length,
both matter fields and both apparatuses remain in the complete receiver.

The source-off theorem gives a replacement channel for the prescribed Bob
marginal:
\[
J_0=\frac{I_R}{2}\otimes\rho_B,\qquad C_0=0.
\]
This is an exact statement within the specified continuum model. The common JT
packet is prepared separately from the logical Alice-reference Bell pair.
For a reference observable \(M_R\) and a Bob observable \(N_B\), propagate
\(N_B\) backwards through Bob's gates. The resulting observable commutes with
all Alice gates because the left and right boundary algebras commute and the
two apparatuses are distinct. It also commutes with \(M_R\), on which neither
gate acts. With the opening off the Alice gates therefore cancel in the joint
expectation. The initial reference–Alice pair is independent of the JT packet
and Bob, so the expectation factors as
\(\operatorname{Tr}(M_R)/2\) times \(\operatorname{Tr}(\rho_B N_B)\).
These product observables determine \(J_0\).

## Loaded C28 sign criteria

For the original C28 positive detector, let \(k_\ell\) be its lower gain, let
\(\sigma=3\times10^{-19}\), and let \(v=\widetilde K h\) be the fixed incident
adjoint from the original degree-ten cardinals. With
\[
b=\langle v,U_{28}\eta\rangle,\qquad
\Gamma_\sigma=\langle v,(k_\ell+\sigma I)^{-1}v\rangle,
\]
the weighted Cauchy--Schwarz estimate gives the conditional thresholds
\[
\Gamma_\sigma<1.169973\times10^{-10},\qquad
|b|>3.367954\times10^{-12}.
\]

For the joint strict-PPT branch, use the exact continuum one-signal outputs
\(X,Z\), put \(t_0=109/12\), \(Y=t_0Z\), and
\(P_\pm=\|X\pm Y\|^2\). Both unrestricted partial-transpose determinants are
strictly positive whenever
\[
W=(1-\kappa)P_+-(1+\kappa)P_->3.47\times10^{-11},
\qquad \kappa=\frac4{109}.
\]
The archived finite C28 read gives
\(\widehat W\in[1.64047249,1.64047251]\times10^{-10}\). The physical continuum
transfer error \(E\) is still required to complete that branch. In the same
isometric energy-cardinal embedding put \(w_\pm=X\pm Y\),
\(E^2=\sum_\pm\|w_\pm-\widehat w_\pm\|^2\), and
\(a=1-\kappa\), \(b=1+\kappa\). Completing the square in each output gives,
for any \(\lambda>b\),
\[
W\ge \frac{\lambda a}{\lambda+a}\|\widehat w_+\|^2
    -\frac{\lambda b}{\lambda-b}\|\widehat w_-\|^2-\lambda E^2.
\]
For \(\lambda=5/2\), the archived plus lower endpoint and minus upper
endpoint in `receiver_spec.json` imply \(W>3.57\times10^{-11}\) if
\(E\le5.0\times10^{-6}\). The error includes the physical launch, the
unit-time opening, and the Bob readout maps.

An alternative NPT proof may certify a negative eigenvalue of the full Choi
partial transpose. The four-coordinate odd reduction has a sufficient target
\(3.113711\times10^{-7}\), while the degree-eighteen frozen trial is
\(3.1059078600\times10^{-6}\), leaving \(2.794536801\times10^{-6}\) for
adverse signed changes after normalization. A positive short-window test gives
the independent sufficient condition
\(\|h_av_a\|>0.008575184\), with
\(a=6/109\), \(d=1/(2\cdot109)\), and right hot band \([3.70,3.85]\).

## Remaining continuum obligations

The C28 first-pair Parseval mass is enclosed in
\([0.0320120747413467,0.0320120747413470]\), giving action norm below
\(0.253030\). The vacuum-block kernel comparison gives generator error below
\(7.088\times10^{-5}\) and a frozen-history Duhamel charge below
\(2.585\times10^{-9}\). The known direct signed charges are below
\(3.9430\times10^{-7}\), leaving a stated \(2.01813\times10^{-6}\) adverse
return budget in the published ledger.

The unresolved part is the physical signed transfer through all loaded
forward/adjoint histories: occupied return, primary tails, support tails,
energy-corner tails, and the physical Bob terminal. The answer must enclose
these in the same exact receiver and include the complete two-qubit Bob
readout. A finite grid sign, a postselected detector sign, or an
input-dependent surrogate does not close the stated problem.
