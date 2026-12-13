# PC-2467 — first-order finite-spin Kerr benchmark

## Submission route

- Exact issue body: draft_issue.md
- Intended action: open as a partial result solution for PC-2467. It is not
  a full finite-coupling Petrov-I/EdGB solution.
- Public-link placeholder in the draft: MATERIALS_BASE/PC-2467.
- Fallback narrow benchmark:
  [high-spin-comparator-gap.md](high-spin-comparator-gap.md).

## Materials manifest

- [benchmark-summary.md](benchmark-summary.md): compact derivation,
  finite-spin \(J^4\) tables, two-operator inverse and conditional strain
  scope.
- [finite-spin-220.md](finite-spin-220.md),
  [finite-spin-221.md](finite-spin-221.md), and
  [finite-spin-440.md](finite-spin-440.md): detailed local papers.
- [high-spin-comparator-gap.md](high-spin-comparator-gap.md): published
  \(J^2\) baseline, unresolved high-spin discrepancy and precise fallback task.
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
fixed-ADM Kerr. The high-spin \(J^2\) 440 comparator gap is preserved and is a
required validation item. No finite-\(\lambda\) branch, Petrov-I existence
claim, or nonzero physical coupling is asserted.
