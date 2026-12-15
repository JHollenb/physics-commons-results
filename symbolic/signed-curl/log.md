# Verification and provenance

The original Physics Commons proposal is [#704](https://github.com/OpenRSI-Foundation/physics-commons/issues/704). The affirmative answer was first posted in [the author’s follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/704#issuecomment-7680065875). The [editorial reply](https://github.com/OpenRSI-Foundation/physics-commons/issues/704#issuecomment-7682877678) invited a separate write-up. The author’s follow-up pins the original proof and scripts at commit `034ad7f05e08ae1238e7477ee40d81170c9c3cb1`.

The manuscript was checked against the generator formulas and cutoff argument during preparation. An independent advisory review by GPT-6.3 Astra checked the order-by-order pole separation, the missing order-four mass, the orientation criterion and the truncation bound.

Both scripts ran successfully with Python 3 and SymPy 1.14. The rational-function check reconstructed the scalar generating functions for all nine examples, including the free two-sided action of $Q_8\times C_3$. The integer-weight check covered 428 oriented lens classes through order 48. The archived output files contain the same results. The checks reproduce the examples in the manuscript. The argument for all free finite subgroups and the general cutoff is given in the proof.
