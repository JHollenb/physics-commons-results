# Redacted run record

This is a minimal public-safe trace of the relevant autonomous run. Private
workspace paths, account identifiers and unrelated research context have been
removed. The numerical record is the actual replay used to produce
`checks/output.json`; it does not claim to be a complete export of the private
agent session.

* Inputs: the self-contained script in `checks/`, constants (N=240), (M=8),
  and base-109 depths 1 through 6.
* Command: `python3 -B checks/rst_endpoint_stress_rigidity.py`.
* Outcome: exit 0; square identity residual at or below
  (4.44\times10^{-16}); depth-six normalized information-budget ratio
  (80.00000486745274); limiting analytic ratio (79.99999999999899).
* Interpretation: finite floating-point replay passed its declared assertions.
