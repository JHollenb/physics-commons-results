import PC42Interface
import FullShift
import ParabolicProfile
import Mathlib.Basic.Denumerable
import Mathlib.Topology.Instances.CantorSet

open PC000042 Set

noncomputable section
namespace PC42.Parabolic

abbrev Cyclic := Multiplicative ℤ
local instance : Countable Cyclic := Multiplicative.toAdd.injective.countable
local instance : Infinite Cyclic := Infinite.of_injective _ Multiplicative.ofAdd.injective

private theorem cyclicConfigurationPolish : PolishSpace (Configuration Cyclic) := by
  let e : Cyclic ≃ ℕ := Classical.choice inferInstance
  let h : (Configuration Cyclic) ≃ₜ cantorSet :=
    (Homeomorph.piCongrLeft (Y := fun _ : ℕ => Bool) e).trans cantorSetHomeomorphNatToBool.symm
  have : PolishSpace cantorSet := isClosed_cantorSet.polishSpace
  exact h.isClosedEmbedding.polishSpace

def cyclicSource : PolishAction where
  G := Cyclic
  X := Configuration Cyclic
  topologicalGroup := inferInstance
  polishG := inferInstance
  polishX := cyclicConfigurationPolish
  continuousAction := inferInstance

theorem cyclicSource_genericallyErgodic : cyclicSource.GenericallyErgodic :=
  ⟨shiftDenseOrbit, shiftMeagreOrbit⟩

def asLabels (a : Configuration Cyclic) : Labels := fun n => a (Multiplicative.ofAdd n)

theorem asLabels_continuous : Continuous asLabels :=
  continuous_pi fun n => continuous_apply (Multiplicative.ofAdd n)

theorem asLabels_injective : Function.Injective asLabels := by
  intro a b h
  funext i
  simpa [asLabels] using congrFun h i.toAdd

theorem cyclic_orbit (a b : Configuration Cyclic) : b ∈ MulAction.orbit Cyclic a ↔
    ∃ k : ℤ, asLabels b = shiftLabels k (asLabels a) := by
  rw [MulAction.mem_orbit_iff]
  have h (g : Cyclic) : asLabels (g • a) = shiftLabels g.toAdd (asLabels a) := by
    funext n
    rw [asLabels, shift_apply, shiftLabels, asLabels]
    congr 1
    apply Multiplicative.toAdd.injective
    change -g.toAdd + n = n - g.toAdd
    omega
  constructor
  · rintro ⟨g, hg⟩
    exact ⟨g.toAdd, (congrArg asLabels hg.symm).trans (h g)⟩
  · rintro ⟨k, hk⟩
    refine ⟨Multiplicative.ofAdd k, asLabels_injective ?_⟩
    exact (h _).trans hk.symm

theorem cyclicRichFromGeometry
    (g : Labels → LorentzMetric) (continuousG : Continuous g)
    (hasEnd : ∀ a, HasAsymptoticallyFlatEnd (g a))
    (vacuum : ∀ a i j p, ricci (g a) i j p = 0)
    (classification : ∀ a b, (∃ k : ℤ, b = shiftLabels k a) ↔ DiffeomorphEquivalent (g a) (g b)) :
    Rich asymptoticallyFlat ∧ Rich asymptoticallyFlatVacuum := by
  let flatFamily (a : Configuration Cyclic) : asymptoticallyFlat := ⟨g (asLabels a), hasEnd (asLabels a)⟩
  let vacuumFamily (a : Configuration Cyclic) : asymptoticallyFlatVacuum :=
    ⟨g (asLabels a), hasEnd (asLabels a), vacuum (asLabels a)⟩
  have hflat : Continuous flatFamily := (continuousG.comp asLabels_continuous).subtype_mk _
  have hvac : Continuous vacuumFamily := (continuousG.comp asLabels_continuous).subtype_mk _
  have orbitGeometry (a b : Configuration Cyclic) : b ∈ MulAction.orbit Cyclic a ↔
      DiffeomorphEquivalent (g (asLabels a)) (g (asLabels b)) :=
    (cyclic_orbit a b).trans (classification (asLabels a) (asLabels b))
  exact ⟨⟨cyclicSource, cyclicSource_genericallyErgodic, flatFamily, hflat.borel_measurable, orbitGeometry⟩,
    ⟨cyclicSource, cyclicSource_genericallyErgodic, vacuumFamily, hvac.borel_measurable, orbitGeometry⟩⟩

end PC42.Parabolic
