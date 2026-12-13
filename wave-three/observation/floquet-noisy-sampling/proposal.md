# [New problem] Sharp noisy finite-momentum Floquet snapshot threshold

### Field

Condensed matter physics › periodically driven systems / Floquet topology

### Statement

Let $k\in\mathbb T^2$ and let $U_a(k,t)$, $a\in\{1,2\}$, be continuous two-band
unitary propagators satisfying
$$
i\partial_tU_a(k,t)=(H_a(k,t)/\hbar)U_a(k,t),\qquad U_a(k,0)=I,
$$
with period $T$. Assume the explicit model bounds
$$
\|H_a(k,t)\|_{\mathrm{op}}/\hbar\le\Omega,\qquad
\|H_a(k,t)-H_a(k',t)\|_{\mathrm{op}}/\hbar
\le L\,d_{\mathbb T^2}(k,k')
$$
for all $a,t,k,k'$. Let $G\subset\mathbb T^2$ be a finite $\delta$-net, and let
$0=t_0<\cdots<t_m=T$ have maximum gap $\Delta$. The drives have the same noisy
phase-referenced snapshot record if there are matrices $Y(q,t_\ell)$ such that
$$
\|U_a(q,t_\ell)-Y(q,t_\ell)\|_{\mathrm{op}}\le\varepsilon
\quad\text{for }a=1,2,\ q\in G,\ \ell=0,\ldots,m.
$$
At the endpoint, hold fixed or certify a branch-cut margin $\gamma\in(0,\pi]$:
$$
\inf_{a,k}\ \operatorname{dist}_{S^1}\!\bigl(\operatorname{spec}U_a(k,T),-1\bigr)
\ge\gamma,
$$
where the distance is angular distance from the Floquet logarithm cut at $-1$.

Determine the sharp universal threshold in
$(\Omega,T,L,\Delta,\delta,\varepsilon,\gamma)$ that guarantees equality of the
Rudner/Floquet winding numbers in the chosen endpoint gap for every pair of drives in this
model. Equivalently, determine the exact feasible region in this parameter space for which
the noisy finite snapshots force $W[U_1]=W[U_2]$, and give matching counterexamples outside
that region. The boundary gap $\gamma$ must remain fixed or be controlled; a solution may not
evade the question by closing the endpoint gap. A solution should also state whether a
nonuniform momentum net or nonuniform snapshot schedule changes the sharp criterion.

### Best known result

Rudner, Lindner, Berg and Levin define the two-dimensional Floquet winding from the full
periodized evolution and relate it to protected edge transport
([Phys. Rev. X 3, 031005 (2013)](https://doi.org/10.1103/PhysRevX.3.031005)). That work
does not give a recovery threshold from noisy, finite-momentum snapshots.

The pinned baseline in the Materials proves the following conservative triangle bound. Set
$$
E=2\varepsilon+2LT\delta,\qquad
\alpha=2\arcsin(E/2)\quad(E<2).
$$
If
$$
\alpha<\gamma\qquad\text{and}\qquad\Omega\Delta+\alpha<\pi,
$$
then the two windings are equal. The proof uses Duhamel's momentum interpolation, the
generator speed bound in the time gaps, a continuous principal logarithm of
$U_2^\dagger U_1$, and endpoint-gap preservation. This is an explicit portable baseline,
not a claim of sharpness. When $\varepsilon=\delta=0$, it reduces to the familiar
$\Omega\Delta<\pi$ sufficient condition.

The original four-nearest-neighbor swap construction reaches the noiseless equality case.
The two drives agree at the complete snapshots
$\Omega t=0,\pi,3\pi/2,2\pi$ and return to the bulk identity. The reversed swap loop
translates an edge orbital by one cell, while the retraced drive returns every orbital.
The recorded full-snapshot discrepancy is
$1.0547118733938987\times10^{-15}$ in double precision. Thus no theorem with a strict
$\Omega\Delta<\pi$ condition can simply be extended through equality, even before adding
noise or momentum discretization. The sharp noisy tradeoff, and matching constructions for
$\varepsilon>0$, $\delta>0$, $L>0$, and a prescribed $\gamma$, remain open.

### Why it matters

Floquet topology is normally defined from a complete coherent evolution, whereas experiments
and numerical monitoring often provide only finite-time, finite-momentum snapshots with
calibration and readout error. A sharp threshold would say exactly when such a record is
topologically identifying and would quantify the cost of momentum resolution and coherent
time resolution. [PC-4440](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4440) uses endpoint eigenphase spacings to ask about diagonal thermalization. Here the observable is the micromotion winding and the data are finitely many noisy propagator snapshots.

### How an answer can be checked

Submit a theorem giving a universal sufficient region and prove optimality by explicit
continuous (or controlled piecewise-constant) two-band drives whenever a boundary is claimed
sharp. The submission must specify the operator norm, torus metric, snapshot error model,
endpoint-gap convention, and whether the bound is uniform over all grids or only a declared
grid. A constructive counterexample should report its Hamiltonians, $\Omega,L,T$, net and
snapshot schedule, exact endpoint gap, measured record discrepancy, and distinct winding or
edge transport. The Materials provide a dependency-free replay of the triangle bound and the
original swap-loop script/output; they do not decide the sharp optimization.

### Sources

- M. S. Rudner, N. H. Lindner, E. Berg and M. Levin, *Anomalous Edge States and the
  Bulk-Edge Correspondence for Periodically Driven Two-Dimensional Systems*,
  [Phys. Rev. X 3, 031005](https://doi.org/10.1103/PhysRevX.3.031005).
- Original exact swap-loop construction and checks:
  [floquet.py](./checks/floquet.py).
- Portable noisy-snapshot baseline proof:
  [baseline.md](./baseline.md).

### Materials

[Baseline proof, original script/output, and redacted check trace](./)

- [Portable triangle-bound proof](./baseline.md)
- [Original Floquet swap-loop script](./checks/floquet.py)
- [Original output](./checks/floquet-results.json) and [replay output](./checks/floquet-results-replay.json)
- [Actual replay trace](./checks/floquet-check-output.txt)
- [Dependency-free bound replay and output](./checks/baseline_bound.py)

### Tools used

OpenAI Codex, a Python replay of the bound, and NumPy for the original swap-loop construction.

### AI trajectory

[Redacted curation trace and reproducibility note](./trace/README.md). The swap-loop research artifact predates this packaging pass; no complete provider export for its original discovery is claimed.

### Contributors

  Jake Holl | Independent researcher | | JHollenb | proposer
