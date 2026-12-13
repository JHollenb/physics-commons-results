# [New problem] Maximin orientation of four equal-noise L-shaped gravitational-wave detectors

### Field

Gravitation › gravitational waves / detector networks

### Statement

Consider four ideal, long-wavelength, 90-degree Michelson interferometers with equal noise
weights. Detector $i$ has orthogonal unit arms $a_i,b_i\in\mathbb R^3$ and normalized
detector tensor

$$
D_i=\frac12(a_i a_i^{\mathsf T}-b_i b_i^{\mathsf T}).
$$

For a unit propagation direction $n$, let
$$
T_n=\{H=H^{\mathsf T}:\operatorname{tr}H=0,\ Hn=0\}
$$
and let $A_{\mathcal N}(n)$ be the $4\times2$ response matrix in any unit-Frobenius
orthonormal plus/cross basis of $T_n$: its $i$-th row is
$(\langle D_i,e_+\rangle,\langle D_i,e_\times\rangle)$. Define the all-sky worst
polarization sensitivity
$$
m(\mathcal N)=\min_{n\in S^2}\sigma_2(A_{\mathcal N}(n)),
$$
where $\sigma_2$ is the smaller singular value. Determine the exact value
$$
m_* = \sup_{\mathcal N\text{ four equal-noise L-shaped detectors}}m(\mathcal N),
$$
characterize every maximizing orientation up to detector permutation, arm sign/exchange, and
a common spatial rotation. A quantitative local stability modulus under orientation
perturbations is a useful optional extension. A certified pair of convergent upper and lower
bounds, together with a complete maximizer classification if the supremum is attained, also
constitutes a solution.

The optimization is over the L-shaped-detector orientation manifold, not over arbitrary
trace-free detector tensors. It is the known-direction, tensor-polarization, equal-noise,
long-wavelength problem; finite-arm response, source-model constraints, and scalar/vector
polarizations are outside this question. The feasible example below is a lower bound; whether
it is globally optimal is the open target.

### Best known result

Boyle's *Perfect porcupines* construct isotropic networks for the full low-frequency strain
tensor and show that a minimal two-arm-Michelson perfect porcupine uses five detectors
([arXiv:1003.4946](https://arxiv.org/abs/1003.4946), 2010). Orientation studies for
next-generation networks optimize different compact-binary and stochastic-background
objectives ([Ebersold, Regimbau and Christensen, Phys. Rev. D 110, 122006
(2024)](https://doi.org/10.1103/PhysRevD.110.122006)). Neither source settles the exact
four-detector L-shaped all-sky $\sigma_2$ maximin above.

The pinned baseline in the Materials proves a useful non-optimization theorem for arbitrary
linear detector tensors: a four-detector response has no blind direction exactly when its
response map has rank four and the trace-free tensor spanning its one-dimensional kernel is
invertible. It also proves
$$
m(\mathcal N)\ge s_4\sqrt{\frac32}\,|\lambda_{\rm mid}(K)|,
$$
where $s_4$ is the smallest nonzero singular value of the response map and $K$ is the
unit-norm kernel tensor. A concrete four-L-shaped orientation in that baseline has
$$
m(\mathcal N)=\frac1{2\sqrt2}=0.3535533905932737\ldots
$$
exactly, so $m_*\ge1/(2\sqrt2)$. This number is a certified feasible lower bound only;
we make no claim that it is optimal. The baseline's numerical HLVK check finds a refined
minimum $0.048563022846354977$ for the nominal real-site geometry, which is likewise not
an optimization result.

### Why it matters

Four detectors are the smallest possible L-shaped network that can avoid an exact blind
polarization in every known sky direction. The maximin value would give a network-independent
conditioning limit for two-polarization reconstruction and a principled objective for choosing
orientations before site-specific noise and duty-cycle constraints are added. The question is
deliberately narrower than the isotropic five-detector construction of Boyle and than current
network-design objectives, so an exact answer would connect those results to the minimal
four-detector regime without silently changing the response model.

### How an answer can be checked

Submit arm orientations (or an exact parametrization), a proof or certified global bound for
the continuous sky minimum and the orientation supremum, and the claimed equality/stability
conditions. A computational certificate should use interval or otherwise rigorous bounds over
both the compact orientation quotient and $S^2$; a sky grid alone is not a proof. It should
also report the normalization of $D_i$, the treatment of detector symmetries, and an
independent evaluation of $\sigma_2$ at the proposed minimizers. The Materials contain a
portable linear-algebra baseline and regression checks for blind-axis criteria, the exact
feasible network, random L-shaped networks, and the nominal HLVK example; they are not a
checker for the global optimization.

### Sources

- L. Boyle, *Perfect porcupines: ideal networks for low frequency gravitational wave astronomy*, [arXiv:1003.4946](https://arxiv.org/abs/1003.4946).
- M. Ebersold, T. Regimbau and N. Christensen, *Next-generation global gravitational-wave detector network: Impact of detector orientation on compact binary coalescence and stochastic gravitational-wave background searches*, [Phys. Rev. D 110, 122006](https://doi.org/10.1103/PhysRevD.110.122006).
- S. Klimenko, S. Mohanty, M. Rakhmanov and G. Mitselmakher, *Constraint likelihood analysis for a network of gravitational wave detectors*, [arXiv:gr-qc/0508068](https://arxiv.org/abs/gr-qc/0508068), for the established network-alignment context.
- [Portable baseline theorem and proof](./baseline.md).

### Materials

[Baseline theorem, original check scripts, and actual check trace](./)

- [Portable proof and feasible construction](./baseline.md)
- [Full run_all.sh output (all checks pass)](./checks/run_all_output.txt)
- [Original regression checks](./checks)

### Tools used

OpenAI Codex, Python, NumPy and SciPy for the detector-network replays.

### AI trajectory

[Redacted curation trace and reproducibility note](./trace/README.md). The theorem and check scripts predate this packaging pass; no complete provider export for the original discovery is claimed.

### Contributors

  Jake Holl | Independent researcher | | JHollenb | proposer
