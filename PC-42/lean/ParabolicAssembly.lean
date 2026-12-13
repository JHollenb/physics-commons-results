import CyclicBridge
import ParabolicClassification
import ParabolicConjugation
import ParabolicShiftIsometry

open PC000042 Set

namespace PC42.Parabolic

def AllOriginsFixed : Prop :=
  ∀ (a b : Labels) (L : Coordinates ≃L[ℝ] Coordinates) (c : Coordinates),
    (∀ p, quadratic (L p) = quadratic p) → (fun x => L x + c) '' removed a = removed b → c = 0

theorem affine_image_complement (L : Coordinates ≃L[ℝ] Coordinates) (c : Coordinates)
    (U : Set Coordinates) : (fun x => L x + c) '' Uᶜ = ((fun x => L x + c) '' U)ᶜ := by
  have hinj : Function.Injective (fun x => L x + c) :=
    fun _ _ h => L.injective (add_right_cancel h)
  have hsur : Function.Surjective (fun x => L x + c) := by
    intro y
    refine ⟨L.symm (y-c), ?_⟩
    simp
  exact (image_compl_subset hinj).antisymm (subset_image_compl hsur)

theorem exactClassification (originFixed : AllOriginsFixed) (a b : Labels) :
    (∃ k : ℤ, b = shiftLabels k a) ↔ DiffeomorphEquivalent (metric a) (metric b) := by
  constructor
  · rintro ⟨k,rfl⟩
    exact equivalent_of_shift a k
  · intro h
    obtain ⟨L,c,hL,hdom⟩ := affine_from_equivalent h
    have hcomp : (fun x => L x + c) '' removed a = removed b := by
      rw [removed, affine_image_complement, hdom, removed]
    have hc := originFixed a b L c hL hcomp
    exact linear_classifies L (by simpa [hc] using hdom) hL

theorem richSolutionFromCurvature (originFixed : AllOriginsFixed)
    (hVac : ∀ (a : Labels) (i j : Index) (x : Coordinates), ricci (metric a) i j x = 0) :
    Rich asymptoticallyFlat ∧ Rich asymptoticallyFlatVacuum :=
  cyclicRichFromGeometry metric metric_continuous metric_exact_end hVac (exactClassification originFixed)

end PC42.Parabolic
