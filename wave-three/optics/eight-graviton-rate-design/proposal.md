# [New problem] Best-conditioned eleven-setting polarized rate design for eight-graviton contacts

### Field

Quantum gravity, scattering amplitudes and effective field theory.

### Statement

Consider tree scattering of four incoming and four outgoing gravitons in four-dimensional vacuum Einstein EFT. Work with the two fixed real noncollinear on-shell kinematic sets in [the specification](./baseline.md). Fix the external helicity screens, strip the common kinematic normalization, and use the matched tree law $A_s(c)=A_s^{\rm EH}+\sum_{i=1}^{11}c_i B_{si}$, where $c_i$ are the real coordinates of the sixteen-derivative eight-Weyl contact in the ordered basis in the specification. A setting $s$ chooses one of the two kinematic sets, a unit helicity superposition on each incoming leg, and a unit helicity analyzer on each outgoing leg. Its datum is the real normalized rate $|A_s(c)|^2$.

For exactly eleven nonadaptive settings, let $G_{si}=2\operatorname{Re}(\overline{A_s^{\rm EH}}B_{si})$ be the rate Jacobian at $c=0$. In the declared Euclidean coefficient and rate norms, determine the maximum of $\sigma_{\min}(G)$ over these designs and give an optimizing design, or a rigorous numerical enclosure with relative gap at most $10^{-3}$ accompanied by its meeting design. Both geometries use the same stipulated absolute rate-error scale. The task concerns local inference in the matched tree model.

### Best known result

Li et al. (2023) develop on-shell operator bases for gravity EFT. Hodges (2012) supplies a determinant for the Einstein MHV reference. The attached baseline classifies the eleven real contact coordinates, gives a coherent polarization directly sensitive to the signed $J^4$ coefficient, and verifies exact amplitudes and phase-cycled rate inversions on conserved momenta. A regular phase-cycled inverse with 63 or 69 settings yields full column rank of the rate Jacobian at the Einstein reference. Therefore a subset of eleven settings gives a regular local inverse, and eleven is the minimum for a differentiably stable local inverse.

### Why it matters

Stationary Kerr observations leave degeneracies among these local interactions. A rate-only design tests their distinguishability in scattering without an external absolute amplitude phase. The [PC-2467 benchmark](https://github.com/OpenRSI-Foundation/physics-commons/issues/707) uses the same $J^4$ direction to perturb Kerr quasinormal frequencies. Here $J^4$ is one coordinate in a flat-space scattering rate design for all eleven contact directions.

### How an answer can be checked

Report the geometry, eight normalized helicity choices and the computed Jacobian row for every setting. Validate the Einstein and contact normalization against the supplied exact helicity designs and reference amplitudes. Give a certified lower bound for the proposed design and a global upper bound covering all allowed settings. A grid search alone supplies only a candidate lower bound.

### Sources

- [Hodges, gravitational MHV amplitudes](https://arxiv.org/abs/1204.1930).
- [On-shell construction of gravity EFT operators](https://arxiv.org/abs/2305.10481).
- [Planar zeros in gravitational scattering](https://arxiv.org/abs/1703.07274).
- [Our exact contact and polarized rate specification](./baseline.md).

### Materials

[Proof, exact fixtures, archive receipts and reproduction commands](./README.md)

### Tools used

OpenAI Codex, Python and SymPy for rational kinematics, helicity amplitudes and finite-field rank checks.

### AI trajectory

[Selected redacted verification record](./trace/events.jsonl)

### Contributors

Jake Holl | Independent researcher | | JHollenb | proposer
