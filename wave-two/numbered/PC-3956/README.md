# PC-3956 — corrected causal-diamond volume and calibrated counts

## Submission route

- Exact issue body: draft_issue.md
- Intended action: open an additional partial result solution for PC-3956,
  linking and crediting accepted issue #375. This package is not a duplicate
  claim of unrestricted reconstruction.
- Public-link placeholder in the draft: MATERIALS_BASE/PC-3956.

## December 30 revision

Xinglang Zhang and Zhiqing Cui identified the index transposition in the audit of Wang’s Eq. 77. Section 6 now derives the magnetic trace with the printed index order. The corrected intermediate magnetic coefficient agrees with the final value of $1/210$. [Community review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2702) · [Revised manuscript](volume-correction-paper.md#6-correction-to-wangs-eq-79)

## Materials manifest

- [volume-correction-paper.md](volume-correction-paper.md): full corrected
  Weyl-volume derivation.
- [volume-correction-README.md](volume-correction-README.md): result,
  assumptions, check map and recorded run.
- [poisson-count-observable.md](poisson-count-observable.md): complete
  conditional Poisson fourth-root bound, Mecke/coverage finite-density bound,
  central-count conditional RMSE/confidence radius, and the fixed-tag
  two-diamond Weyl-difference observable with exact symmetric-difference
  variance.
- [issue-375-snapshot.md](issue-375-snapshot.md) and
  [prior-art-and-scope.md](prior-art-and-scope.md): existing accepted result,
  relation and claim boundary.
- [checks/](checks/): exact/numerical scripts and copied recorded outputs.
- [check_output.txt](check_output.txt): compact verification record.
- [trace/](trace/): redacted trajectory summary.

## Reproduction

The new standalone check is:

    python3 checks/check_poisson_observable.py

The volume suite can be run from this directory with:

    sh checks/run_all.sh

The copied checks/out/ files are the recorded run used for the draft. The
Poisson note's probability and error bounds are analytic under its stated
conditioning; no data-selected directions are used in the two-diamond read.

## Sensitivity and scope

The Poisson result assumes independently calibrated physical intensity,
strict-interior counts, fixed or explicitly conditioned tags, a smooth
four-dimensional vacuum normal-neighbourhood diamond, and a bounded remainder.
It does not claim generic causal-set reconstruction, non-vacuum matter or
relative accuracy at null/short separation.
