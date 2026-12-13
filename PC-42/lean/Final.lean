import OriginFinish
import ParabolicCurvature
import ParabolicAssembly

open PC000042

namespace PC42.Parabolic

theorem registeredSolution : Rich asymptoticallyFlat ∧ Rich asymptoticallyFlatVacuum :=
  richSolutionFromCurvature shift_zero_from_rays metric_ricci_zero

end PC42.Parabolic

theorem PC000042.asymptoticallyFlat_is_rich : Rich asymptoticallyFlat :=
  PC42.Parabolic.registeredSolution.1

theorem PC000042.asymptoticallyFlatVacuum_is_rich : Rich asymptoticallyFlatVacuum :=
  PC42.Parabolic.registeredSolution.2

#print axioms PC000042.asymptoticallyFlat_is_rich
#print axioms PC000042.asymptoticallyFlatVacuum_is_rich
