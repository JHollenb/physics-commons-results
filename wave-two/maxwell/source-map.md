# Source map and public references

The package cites immutable source revisions where available. These links are source records,
not publication claims for the proposed Commons problems.

## Local research records

* Maxwell signed curl and phase return: source revision jacobs-notebook cb008e9, permanently
  packaged at [poincare proof](poincare-signed-curl/proof.md) and
  [poincare checks](poincare-signed-curl/checks/out.txt).
* Quantum clock continuum theorem: source revision jacobs-notebook cb008e9, permanently
  packaged at [clock proof](quantum-clock-continuum/proof.md) and
  [clock checks](quantum-clock-continuum/checks/out.txt).
* Clock finite-cutoff replays: source revision research f8cf25e, with the benchmark output
  permanently packaged at [clock checks](quantum-clock-continuum/checks/out.txt).
* EHS/QED correction and amplitude certificate: the relevant files are in the current research
  working tree but are not present in the public f8cf25e commit. The permanent public copy for
  this lane is ehs-odd-helicity/; the package copies the proof, status baseline,
  exact outputs, and external journal/arXiv references needed for review.

## External sources actually read for this lane

* OpenRSI Physics Commons submission policy: <https://openrsi.foundation/openrsi-physics/join.txt>.
* C. Bär, “The curl operator on odd-dimensional manifolds,” arXiv:1702.02044; journal reference J. Math. Phys. 60 (2019) 031501: <https://arxiv.org/abs/1702.02044>.
* E. A. Lauret and B. Linowitz, “The spectral geometry of hyperbolic and spherical manifolds: analogies and open problems,” New York J. Math. 30 (2024) 682–721: <https://nyjm.albany.edu/j/2024/30-31v.pdf>. This is used only to distinguish the proposed signed-curl inverse problem from scalar Laplace spectral rigidity.
* J. Dereziński, “Bosonic quadratic Hamiltonians,” arXiv:1608.03289: <https://arxiv.org/abs/1608.03289>.
* H. Gies and F. Karbstein, “An Addendum to the Heisenberg–Euler effective action beyond one loop,” arXiv:1612.07251v5 / JHEP 03 (2017) 108: <https://arxiv.org/abs/1612.07251v5>.
* J. P. Edwards, A. Huet and C. Schubert, “On the low-energy limit of the QED N-photon amplitudes: part 2,” Nucl. Phys. B 935 (2018) 198–209, DOI 10.1016/j.nuclphysb.2018.07.026, journal page <https://www.sciencedirect.com/science/article/pii/S0550321318302256>, arXiv:1807.10697 <https://arxiv.org/abs/1807.10697>.
* S. Gupta and A. Thalapillil, “Resurgence in the scalar quantum electrodynamics Euler–Heisenberg Lagrangian,” arXiv:2311.05688: <https://arxiv.org/abs/2311.05688>.

## Reproduction commands

Run from the relevant repository checkout with Python 3 and the dependencies already used by the
source records:

```text
python3 -B jacobs-notebook/math/checks/maxwell-poincare-spectrum/check.py
python3 -B research/papers/mathematics-of-hidden-information/code/geometry-109/quantum_clock_continuum.py
python3 -B research/papers/mathematics-of-hidden-information/code/geometry-109/quantum_clock_geometry.py
python3 -B research/papers/mathematics-of-hidden-information/code/geometry-109/canonical_clock_predictions.py
python3 -B research/papers/one-particle-reducible-constant-field/checks/check_ehs_tables.py
python3 -B research/papers/one-particle-reducible-constant-field/checks/check_amplitude.py
```

The output summaries and exit status observed during this packaging pass are in each result
folder's `checks/out.txt`.
