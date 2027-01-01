# PC-2467 — first-order finite-spin Kerr benchmark

## Submission history

**December 31, 2026 update.** The original [submission #707](https://github.com/OpenRSI-Foundation/physics-commons/issues/707) was
not accepted for PC-2467 because its first-order Kerr calculation does not
address that problem's finite-coupling Petrov-I metric and extra-field target.
The narrower benchmark was accepted as the new problem [PC-91539](https://github.com/OpenRSI-Foundation/physics-commons/issues/15548#issuecomment-8237217848).
Qingyun Qian's [solution #15816](https://github.com/OpenRSI-Foundation/physics-commons/issues/15816) was accepted as AI-checked and
corroborates the original \(440\) coefficients at \(\chi=0.676\); Xiao Huang's
[community review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16893) reproduced the headline convergence bounds
with minor numerical and shared-code caveats. See the
[dated validation record](high-spin-comparator-gap.md#december-31-2026-external-validation)
for the full-precision comparison, the high-spin reconciliation, and the
remaining scope limitations. No new solver run or detector analysis is claimed.

The original draft issue and pinned materials are retained as historical
records. The new proposal is [#15548](https://github.com/OpenRSI-Foundation/physics-commons/issues/15548).

## Materials manifest

- [benchmark-summary.md](benchmark-summary.md): compact derivation,
  finite-spin \(J^4\) tables, two-operator inverse and conditional strain
  scope.
- [finite-spin-220.md](finite-spin-220.md),
  [finite-spin-221.md](finite-spin-221.md), and
  [finite-spin-440.md](finite-spin-440.md): detailed local papers.
- [high-spin-comparator-gap.md](high-spin-comparator-gap.md): published
  \(J^2\) baseline, historical high-spin discrepancy and subsequent external validation.
- [prior-art-and-scope.md](prior-art-and-scope.md): exact PC statement,
  primary sources and claim boundary.
- [third-party-data.md](third-party-data.md): download and hash instructions
  for the unredistributed BeyondKerrQNM reference table.
- [artifacts/](artifacts/): finite-spin response and conditional-replay JSON
  receipts, with no raw private strain files.
- [checks/](checks/) and [results/](results/): portable contour source and
  minimal archived dependencies. Environment-bound detector scripts are
  retained for provenance but require the public GWOSC/LVK inputs and declared
  external runtime described in the papers.
- [check_output.txt](check_output.txt): compact verification record.
- [trace/](trace/): redacted trajectory summary.

## Reproduction

The contour commands and settings are in the three finite-spin papers. A
minimal 440 command, when qnm 0.4.4, SymPy, SciPy and the archived code are
available, is:

    python3 checks/g23_j4_finite_spin_pole.py \
      --spin .676 --m 4 --overtone 0 --radius .22 --ray-angle 1.15 \
      --end 55 --order 11 --angular 38 --ell 38 --radial 106 \
      --transport 76 --powers 2 4 --parity 1 -1 --out /tmp/j4-c440.json

The conditional strain replay is deliberately not presented as a self-contained
rerun: it needs public H1/L1 files, LVK/NRSur inputs and the declared
environment. The archived numerical receipts are the auditable record.

## Claim boundary

All quoted pole shifts are first order in \(\bar\eta,\bar\lambda\), evaluated on
fixed-ADM Kerr. The historical high-spin \(J^2\) 440 comparator gap and
later external validation are documented separately. The PC-91539 result concerns formal
derivatives at zero couplings with the other deformation coefficients fixed
to zero, not a complete finite-coupling or sixteen-derivative EFT prediction.
No finite-\(\lambda\) branch, Petrov-I existence claim, or nonzero physical
coupling is asserted.
