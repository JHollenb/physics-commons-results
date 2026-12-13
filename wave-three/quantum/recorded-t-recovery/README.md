# Entanglement-assisted record rate after random recorded T gates

This is a staged OpenRSI Physics Commons proposal. It is not published and has
no assigned Commons problem number. The package gives the current unassisted
baseline and focuses the open problem on preshared entanglement.

## Claim boundary

For $n$ Bell pairs, the receiver's halves undergo

$$
U_x=\bigotimes_{i=1}^n T^{x_i},
\qquad T=\operatorname{diag}(1,e^{i\pi/4}),
$$

for a uniform classical record $x\in\{0,1\}^n$. The sender knows $x$ and
sends one classical message. The unassisted baseline proves the exact fidelity
curve in the high-message range $2^{n-1}\le L\le2^n$ and a strong converse
below one bit per pair. The open target is the minimum asymptotic record rate
when, before $x$ is sampled, sender and receiver may share an arbitrary finite-
dimensional state independent of $x$ for each $n$.

No quantum communication is added. The sender may act locally on her share of
the preshared state and send only the classical message. The receiver may apply
an arbitrary joint decoder to the received message, the transformed Bell halves,
and his share of the preshared state. The reference halves remain with the
entanglement-fidelity reference.

## Reproduce

From this directory run:

```text
python3 -B checks/check_recorded_t.py
```

The checker exhausts the Gram-matrix upper bound for $n\le3$ in the proved
unassisted high-message regime and compares it with the explicit paired-decoder
formula. The recorded output is in `checks/out.txt`.

## Exact worked examples

Write $c=\cos(\pi/8)$. For $n=1$, the old one-message theorem gives

$$
F^*(1)=\cos^2(\pi/16)=(1+c)/2,
$$

and the high-message formula gives $F^*(2)=1$. For $n=2$, the current proof
gives

$$
F^*(2)=(1+c)/2,\qquad
F^*(3)=(3+c)/4,\qquad F^*(4)=1.
$$

The $L=2$ case pairs the four Boolean-cube records along two disjoint edges,
while $L=3$ uses one pair and two singleton bins.

## Evidence and provenance

`proof.md` is the current-wave audit. `checks/out.txt` is a compact replay
receipt, not a claim that an external service executed the code. The trace
distinguishes this Gram-bound audit from the older notebook theorem. The package
contains no private paths, credentials, or unredacted agent transcript.

## Novelty fence and open boundary

The current Physics Commons search covered “monitored Clifford”, “classical
record compression”, “T-gate record”, and “environment-assisted recovery”. No
existing issue matching this recorded-$T$ strong-converse and high-$L$ fidelity
curve was found. Nearby thermal-growth and recovery issues concern different
setups. This proposal is not an assignment to any existing PC number.

The primary open question is the entanglement-assisted asymptotic rate under the
precise model in `issue.md`. The shared state may be any finite-dimensional
state independent of $x$ for each $n$, with no hidden quantum communication.
Determine whether the optimum rate equals the unassisted value one, and if not,
give the exact rate and a strong-converse exponent. As a secondary unassisted
problem, determine the exact finite-$n$ fidelity curve for
$1\le L<2^{n-1}$, beyond the old $L=1$ theorem.
