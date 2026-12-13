# PC-42 · Independent Lean solution and free-group strengthening

The [standalone Lean proof](submission/Solution.lean) gives both registered richness theorems via a binary shift implemented by null rotations. It constructs the metric family, checks the spatial end and vacuum Ricci tensor, and proves both directions of diffeomorphism equivalence. The [parabolic proof note](parabolic-proof.md) explains the construction and the common exactly Minkowski Cauchy slice. [Registered problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-42)

A second [written proof](proof.md) replaces the cyclic shift with the free-group shift and obtains the $E_\infty$ lower bound on isometry among witnesses with the same flat Cauchy data. The Lean submission proves the registered statements using the parabolic construction. The Cauchy-slice and free-group results are in the written arguments.

Han's earlier audited solution settles the registered richness statements by a dense translation action. His later slit construction also obtains a universal countable Borel lower bound. The present proof gives that lower bound within a smooth family sharing a flat Cauchy slice. [Audited solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/156) · [Slit construction](https://github.com/youn34756-ship-it/PC-42/blob/c5f4869334daae4f5fa32b3b5a6741b531d653f1/extensions/Problem6.md)

## Verification

- [ParabolicChart.lean](lean/ParabolicChart.lean) constructs the explicit smooth coordinate map and inverse. [ParabolicMetric.lean](lean/ParabolicMetric.lean) proves continuous dependence and the registered end condition.
- [FlatPullback.lean](lean/FlatPullback.lean) derives the pullback Christoffel formula. [ParabolicCurvature.lean](lean/ParabolicCurvature.lean) proves the registered Ricci tensor vanishes.
- [AffineRigidity.lean](lean/AffineRigidity.lean), [OriginFinish.lean](lean/OriginFinish.lean), and [ParabolicClassification.lean](lean/ParabolicClassification.lean) recover the shift from an arbitrary isometry. [ParabolicShiftIsometry.lean](lean/ParabolicShiftIsometry.lean) proves the converse.
- [FullShift.lean](lean/FullShift.lean) and [CyclicBridge.lean](lean/CyclicBridge.lean) show that the action meets the registered source hypotheses. [Final.lean](lean/Final.lean) gives both exact target names.

The local kernel checks cover both theorem names against the pinned public coordinate interface and the single-file artifact in this package. Both use only Lean's standard axioms `propext`, `Classical.choice` and `Quot.sound`. The official task comparator download returned HTTP 401, so the recorded verdict is a local Lean kernel check. [Run output](check_output.txt) · [Work log](log.md) · [Redacted construction and verification records](trace/)

## Reproduce the checks

Run the disk regression with standard Python.

```sh
python3 check_disks.py
```

For the Lean replay, use Lean 4.35.0 and a Mathlib v4.35.0 checkout at commit `56a005855ea17e0b0958f73ec801ae140b0a1679` with its Lake cache populated.

```sh
python3 lean/build_solution.py --source-dir lean --interface lean/RegisteredInterface.lean --output /tmp/pc42-Solution.lean
cmp /tmp/pc42-Solution.lean submission/Solution.lean
cd /path/to/mathlib4
lake env lean /tmp/pc42-Solution.lean
```

The builder can also hash-check and extract the declaration block from the publicly pinned reference for a local compatibility check. It does not use the reference proof. [Public interface reference](https://github.com/youn34756-ship-it/PC-42/blob/7facc36cad10b42a2173d33243d4f1f55fc1d1d7/submission/Solution.lean#L1-L103)
