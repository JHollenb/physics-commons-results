import PC42Interface
import FullShift
import Mathlib.Basic.Denumerable
import Mathlib.Topology.Instances.CantorSet
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

open PC000042 Set Filter
open scoped ContDiff Matrix.Norms.Elementwise Topology

noncomputable section

namespace PC42

private theorem minkowski_inverse : minkowski⁻¹ = minkowski := by
  refine Matrix.inv_eq_right_inv ?_
  simp only [minkowski, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
  congr
  funext i
  split <;> norm_num

private theorem minkowski_entry_bound (i j : Index) :
    |minkowski i j| + |minkowski⁻¹ i j| ≤ 2 := by
  rw [minkowski_inverse]
  by_cases hij : i = j
  · subst j
    simp only [minkowski, Matrix.diagonal_apply_eq]
    split <;> norm_num
  · simp [minkowski, hij]

private theorem minkowski_spatial_bound (w : Fin 3 → ℝ) :
    (2 : ℝ)⁻¹ * (∑ i : Fin 3, w i ^ 2) ≤
      ∑ i : Fin 3, ∑ j : Fin 3, minkowski i.succ j.succ * w i * w j := by
  simp [minkowski, Matrix.diagonal_apply, Fin.sum_univ_succ]
  nlinarith [sq_nonneg (w 0), sq_nonneg (w 1), sq_nonneg (w 2)]

/-- A smooth chart with an exactly Minkowskian spatial wedge satisfies the registered end test. -/
theorem hasRegisteredEnd (g : LorentzMetric) (e : OpenPartialHomeomorph Coordinates Coordinates)
    (he : ContDiffOn ℝ ∞ e e.source) (heInv : ContDiffOn ℝ ∞ e.symm e.target)
    (containsWedge : ∀ p, 1 ≤ spatialRadius p → |p 0| ≤ spatialRadius p / 2 → p ∈ e.source)
    (isMinkowski : Set.EqOn (pullback e g) (fun _ => minkowski) e.source) :
    HasAsymptoticallyFlatEnd g := by
  refine ⟨e, 1, 1/2, 3/4, fun _ => 2,
    by norm_num, by norm_num, by norm_num, by norm_num, fun _ => by norm_num,
    he, heInv, ?_⟩
  dsimp only
  intro p hr hp
  have hmem := containsWedge p hr (by linarith)
  refine ⟨hmem, ?_, ?_, ?_, ?_, ?_⟩
  · intro i j m _ axes
    have localZero : (fun q => pullback e g q i j - minkowski i j) =ᶠ[𝓝 p] (0 : Coordinates → ℝ) :=
      (e.open_source.eventually_mem hmem).mono fun q hq => by
        change pullback e g q i j - minkowski i j = 0
        rw [isMinkowski hq, sub_self]
    rw [(localZero.iteratedFDeriv (𝕜 := ℝ) m).self_of_nhds, iteratedFDeriv_zero]
    have hnonneg : 0 ≤ spatialRadius p := Real.sqrt_nonneg _
    simp only [Pi.zero_apply, zero_apply, abs_zero]
    positivity
  · intro i j
    rw [isMinkowski hmem]
    exact minkowski_entry_bound i j
  · rw [isMinkowski hmem]
    norm_num [minkowski]
  · rw [isMinkowski hmem, minkowski_inverse]
    norm_num [minkowski]
  · intro w
    rw [isMinkowski hmem]
    exact minkowski_spatial_bound w

abbrev TwoGeneratorGroup := FreeGroup Bool

local instance : TopologicalSpace TwoGeneratorGroup := ⊥
local instance : DiscreteTopology TwoGeneratorGroup := ⟨rfl⟩
local instance : Countable TwoGeneratorGroup := freeGroupCountable
local instance : Infinite TwoGeneratorGroup := freeGroupInfinite

private theorem configurationPolish : PolishSpace (Configuration TwoGeneratorGroup) := by
  let e : TwoGeneratorGroup ≃ ℕ := Classical.choice inferInstance
  let h : (Configuration TwoGeneratorGroup) ≃ₜ cantorSet :=
    (Homeomorph.piCongrLeft (Y := fun _ : ℕ => Bool) e).trans cantorSetHomeomorphNatToBool.symm
  have : PolishSpace cantorSet := isClosed_cantorSet.polishSpace
  exact h.isClosedEmbedding.polishSpace

def bernoulliSource : PolishAction where
  G := TwoGeneratorGroup
  X := Configuration TwoGeneratorGroup
  topologicalGroup := inferInstance
  polishG := inferInstance
  polishX := configurationPolish
  continuousAction := inferInstance

theorem bernoulliSource_genericallyErgodic : bernoulliSource.GenericallyErgodic :=
  ⟨shiftDenseOrbit, shiftMeagreOrbit⟩

/-- The exact registered conclusions follow from a continuous classification family. -/
theorem registeredRichFromGeometry
    (g : Configuration TwoGeneratorGroup → LorentzMetric) (continuousG : Continuous g)
    (hasEnd : ∀ a, HasAsymptoticallyFlatEnd (g a))
    (vacuum : ∀ a i j p, ricci (g a) i j p = 0)
    (classification : ∀ a b, b ∈ MulAction.orbit TwoGeneratorGroup a ↔
      DiffeomorphEquivalent (g a) (g b)) :
    Rich asymptoticallyFlat ∧ Rich asymptoticallyFlatVacuum := by
  let flatFamily (a : Configuration TwoGeneratorGroup) : asymptoticallyFlat := ⟨g a, hasEnd a⟩
  let vacuumFamily (a : Configuration TwoGeneratorGroup) : asymptoticallyFlatVacuum :=
    ⟨g a, hasEnd a, vacuum a⟩
  have flatContinuous : Continuous flatFamily := continuousG.subtype_mk _
  have vacuumContinuous : Continuous vacuumFamily := continuousG.subtype_mk _
  exact ⟨⟨bernoulliSource, bernoulliSource_genericallyErgodic, flatFamily,
      flatContinuous.borel_measurable, classification⟩,
    ⟨bernoulliSource, bernoulliSource_genericallyErgodic, vacuumFamily,
      vacuumContinuous.borel_measurable, classification⟩⟩

#print axioms hasRegisteredEnd
#print axioms bernoulliSource_genericallyErgodic
#print axioms registeredRichFromGeometry

end PC42
