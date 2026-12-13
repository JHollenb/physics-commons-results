# Moving quantum clock coupled to continuum Maxwell

Route: new-problem proposal, not a solution to an existing PC. The folder records a candidate
norm-resolvent theorem for one fixed, linearized, finite-travel detector model and a sharper open
extension: decide whether any fixed-degree cutoff-dependent polynomial local subtraction can replace
the full static ground-energy subtraction in that exact model.

## Candidate result in the materials

On a fixed three-torus, with a smooth positive aperture, a finite Dirichlet clock interval, a
linear reciprocal coupling (f(q)=\lambda q), and small-gain bounds

```text
a0 = 1 - f_* ||w||_infinity > 0,
2 f_* ||M^0 D^{-1}|| < 1,
theta = f_* ||B^0||/(2 a0) < 1/4,
```

the source proof constructs the Riccati dressing, its position derivative, the covariant clock
connection, and the calibrated joint forms. It claims norm-resolvent convergence of the cutoff
Hamiltonians after subtracting the full finite-cutoff vacuum energy (e_K(q)), followed by strong
fixed-time dynamics and fixed-input detector-channel convergence. The same record proves that a
stiffness-only subtraction leaves an odd cubic vacuum coefficient that grows with cutoff.

This is deliberately presented as a candidate/partial result. The proposed Commons question fixes
the source's small-gain regime and asks for the fixed-degree polynomial subtraction theorem; it does
not claim nonlinear dynamical gravity or a full interacting QED construction.

## Source and checks

* Main proof excerpt: [`proof.md`](proof.md).
* Reproduction and numerical evidence: [`checks/out.txt`](checks/out.txt).
* Prior art and scope: [`prior-art.md`](prior-art.md).
* Source map: `../source-map.md`.

The source paper is the `jacobs-notebook` revision recorded in the top-level source map. The
finite-cutoff scripts are in the public `research` revision recorded there. The replay is evidence
for the stated finite discretizations; it is not a numerical proof of the continuum theorem.
