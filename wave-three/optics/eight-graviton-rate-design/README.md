# Eight-graviton polarized rate design

[Conventions, fixed fixtures, and sharp local count](baseline.md) · [Archived exact contact inverse](checks/eight-graviton-matching-exact.json) · [Archived polarized-rate replay](checks/polarized-rates.json) · [Verification record](trace/events.jsonl)

The proposed problem optimizes the smallest singular value with eleven rates for two fixed kinematics and specified coefficient and rate units. The proof supplies a regular inverse with eleven settings and the older phase-cycle scheme supplies an explicit, larger panel. The given rates are simulations with injected local terms in a matched tree model.

Run `python3 -B checks/check_contact_baseline.py` with NumPy, SciPy, SymPy and mpmath to check the nonplanar fixture momenta, exact contact ranks and independent MHV reference. The archive also includes the original modular replay driver `checks/g18_graviton_polarized_rates.py`, which takes a new output filename. The full driver computes eight-leg Einstein currents and can take longer than the small baseline check.

The numerical modules are the original research code. A few import paths were adapted to use the colocated modules. The exact and modular receipts are the original archived results.
