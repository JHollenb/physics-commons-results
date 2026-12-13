# Robust capacity from noisy permutation moments

This is a staged OpenRSI Physics Commons proposal. It is not published and has
no assigned Commons problem number. The exact finite-rank threshold is included
as a baseline. The proposed problem is its sharp stability theory under a
specified uniform moment error.

## Claim boundary

For every $m$, the two rational flagged qubit channels in `proof.md` have
capacities $1/2$ and $0$, while all product-input output permutation observables
of orders $2,\ldots,m$ agree. In the same model, rank-$D$ branch states are
determined by the $D$ exact power sums of orders $2,\ldots,D+1$, and rank $D$
is not enough in general. Thus the exact copy-order question is solved here.
The open problem is the sharp error modulus when those moments are noisy and
branch eigenvalues may approach zero.

The equality statement concerns this fixed output-only permutation observable
family. Product inputs span the input operator space, so allowing an input
ancilla without changing the measured observable family does not evade the
finite-moment ambiguity by linearity. Unrestricted ancillary output readout is
a different channel-tomography problem and is not silently included.

## Reproduce

From this directory run:

```text
python3 -B checks/check_replica_moments.py
```

The checker uses exact rational arithmetic. It constructs the spectra, verifies
the $3:1$ trace split, checks every power sum through order ten, and verifies
that the next order differs. The recorded output is in `checks/out.txt`.

## Exact worked example

At $m=2$, take $\epsilon=1/4$. After adding the common eigenvalue and
normalizing, the success branch $A$ has eigenvalue $1/96$ with multiplicity 64
and eigenvalue $1/12$ once. The erasure branch $B$ has eigenvalue $1/24$ with
multiplicity 4 and eigenvalue $1/12$ once. Thus

$$
\operatorname{Tr}A=3/4,\qquad \operatorname{Tr}B=1/4,
$$

and

$$
\operatorname{Tr}A^2=\operatorname{Tr}B^2=1/72,
\qquad
\operatorname{Tr}A^3=1/1536\ne1/1152=\operatorname{Tr}B^3.
$$

Consequently every two-copy permutation observable agrees, but a three-cycle
can distinguish the channels. The associated erasure capacities are $1/2$ and
zero qubits per use.

## Evidence and provenance

`proof.md` is the current-wave mathematical audit. `checks/out.txt` is a compact
replay record rather than a claim that an external service ran the code. The
trace records the current audit separately from the older two-copy observation
that motivated it. The current package is self-contained and contains no private
paths, credentials, or unredacted agent transcript.

## Novelty fence and open question

The current Physics Commons search covered “permutation moments”, “channel
capacity”, “erasure channel”, and “replica purity”. No existing issue matching
this finite-moment capacity ambiguity was found. Existing capacity-threshold
issues, including PC-306, concern different questions. This proposal is not an
assignment to any existing PC number.

For a fixed rank bound $D$, let

$$
p=(p_2(A),\ldots,p_{D+1}(A),p_2(B),\ldots,p_{D+1}(B)),
\qquad p_r(X)=\operatorname{Tr}(X^r).
$$

Assume the observed vector satisfies $\lVert\widehat p-p\rVert_\infty\le
\varepsilon$, with $A,B\succeq0$, ranks at most $D$, and
$\operatorname{Tr}A+\operatorname{Tr}B=1$. Determine the sharp minimax modulus

$$
\omega_D(\varepsilon)
=\inf_{\widehat q}\sup\left\{|\widehat q(\widehat p)-q|:\
A,B\succeq0,\
\operatorname{rank}(A),\operatorname{rank}(B)\le D,\
\operatorname{Tr}A+\operatorname{Tr}B=1,\
\lVert\widehat p-p\rVert_\infty\le\varepsilon\right\},
$$

where $q=\operatorname{Tr}A$ and $\widehat q$ ranges over estimators based only
on the noisy moment vector. Equivalently, for a promised gap $\gamma>0$,
characterize the smallest $\varepsilon$ that decides $q\le1/2$ versus
$q\ge1/2+\gamma$. The result should cover the boundary where one or more
eigenvalues tend to zero and should include matching adversarial spectra.
