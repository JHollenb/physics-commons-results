import ParabolicOrigin

open PC000042 Set
open scoped RealInnerProductSpace

noncomputable section
namespace PC42.Parabolic

open CutRigidity

private theorem rayQuadChecked {p : Event} (hp : p ∈ causalFuture) (n : ℕ) :
    2 ≤ minkowskiB (baseEvent + (n : ℝ) • p) (baseEvent + (n : ℝ) • p) := by
  have hq := causal_quad_nonneg hp
  rw [minkowskiB, real_inner_self_eq_norm_sq] at hq
  have hn : 0 ≤ (n : ℝ) := Nat.cast_nonneg n
  have h₁ := mul_nonneg (sq_nonneg (n : ℝ)) hq
  have h₂ := mul_nonneg hn hp.1
  simp only [baseEvent, minkowskiB, Prod.fst_add, Prod.snd_add, zero_add,
    real_inner_self_eq_norm_sq]
  change 2 ≤ (2 + (n : ℝ) * p.1) * (2 + (n : ℝ) * p.1) - ‖(n : ℝ) • p.2‖ ^ 2
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hn]
  nlinarith only [h₁,h₂]

private theorem deep_event (a : Labels) (p : Event) (ht : 0 < p.1) (hq : 2 ≤ minkowskiB p p) :
    p ∈ cartToEvent '' removed a := by
  let x := cartToEvent.symm p
  have he : cartToEvent x = p := cartToEvent.apply_symm_apply p
  have ht' : 0 < x 0 := by
    change 0 < (cartToEvent x).1
    rwa [he]
  have hq' : 2 ≤ quadratic x := by rwa [← event_minkowski_quadratic x, he]
  exact ⟨x, deep_future_removed a ht' hq', he⟩

private theorem orient_of_image (a b : Labels) (L : Event ≃ₗ[ℝ] Event) (c : Event)
    (hquad : ∀ p q, minkowskiB (L p) (L q) = minkowskiB p q)
    (himage : (fun p : Event => L p + c) '' (cartToEvent '' removed a) = cartToEvent '' removed b) :
    ∀ p, L p ∈ causalFuture ↔ p ∈ causalFuture := by
  have forward (p : Event) (hp : p ∈ causalFuture) : L p ∈ causalFuture := by
    have htime : 0 ≤ (L p).1 := by
      apply time_slope_nonneg (e := (L baseEvent + c).1)
      intro n
      have hmem := deep_event a _ (base_ray_time hp n) (rayQuadChecked hp n)
      have him : L (baseEvent + (n : ℝ) • p) + c ∈ cartToEvent '' removed b := by
        rw [← himage]
        exact ⟨_,hmem,rfl⟩
      have ht := (removed_event_future b him).1
      simp only [map_add, map_smul, Prod.fst_add] at ht
      change 0 < (L baseEvent).1 + ((n : ℝ) * (L p).1) + c.1 at ht
      change 0 < (L baseEvent).1 + c.1 + (n : ℝ) * (L p).1
      linarith only [ht]
    have hB : 0 ≤ minkowskiB (L p) (L p) := by rw [hquad]; exact causal_quad_nonneg hp
    simp only [minkowskiB, real_inner_self_eq_norm_sq] at hB
    have hs : ‖(L p).2‖ ^ 2 ≤ (L p).1 ^ 2 := by nlinarith only [hB]
    exact ⟨htime, (sq_le_sq₀ (norm_nonneg _) htime).mp hs⟩
  intro p
  refine ⟨?_, forward p⟩
  intro hp
  have hB : 0 ≤ minkowskiB p p := by rw [← hquad p p]; exact causal_quad_nonneg hp
  simp only [minkowskiB, real_inner_self_eq_norm_sq] at hB
  have hs : ‖p.2‖ ^ 2 ≤ p.1 ^ 2 := by nlinarith only [hB]
  by_cases ht : 0 ≤ p.1
  · exact ⟨ht, (sq_le_sq₀ (norm_nonneg _) ht).mp hs⟩
  · have hnt : 0 ≤ (-p).1 := by change 0 ≤ -p.1; linarith only [le_of_not_ge ht]
    have hsq : ‖(-p).2‖^2 ≤ ((-p).1)^2 := by
      simpa only [Prod.snd_neg, Prod.fst_neg, norm_neg, neg_sq] using hs
    have hn : (-p) ∈ causalFuture := ⟨hnt,(sq_le_sq₀ (norm_nonneg _) hnt).mp hsq⟩
    have hout := forward (-p) hn
    rw [map_neg] at hout
    have htneg : 0 ≤ -(L p).1 := hout.1
    have ht0 : (L p).1 = 0 := le_antisymm (nonpos_of_neg_nonneg htneg) hp.1
    have hz : ‖(L p).2‖ = 0 := le_antisymm (hp.2.trans ht0.le) (norm_nonneg _)
    have hzero : L p = 0 := Prod.ext ht0 (norm_eq_zero.mp hz)
    have hp0 : p = 0 := L.injective (hzero.trans L.map_zero.symm)
    exact (ht (by simp [hp0])).elim

theorem shift_zero_from_rays (a b : Labels) (L : Coordinates ≃L[ℝ] Coordinates) (c : Coordinates)
    (hquad : ∀ p, quadratic (L p) = quadratic p)
    (himage : (fun x => L x + c) '' removed a = removed b) : c = 0 := by
  let E := eventLorentz L.toLinearEquiv
  have he : (fun p : Event => E p + cartToEvent c) '' (cartToEvent '' removed a) =
      cartToEvent '' removed b := by
    have hcart : (fun x => L.toLinearEquiv x + c) '' removed a = removed b := himage
    exact (event_affine_image L.toLinearEquiv c (removed a)).symm.trans
      (congrArg (fun S : Set Coordinates => cartToEvent '' S) hcart)
  have hform := eventLorentz_preserves L.toLinearEquiv hquad
  have hor := orient_of_image a b E (cartToEvent c) hform he
  apply cartToEvent.injective
  rw [cartToEvent_zero]
  exact origin_zero_of_orthochronous_lorentz (by norm_num : (0 : ℝ) < 2)
    (removed_event_future a) (hyperboloid_two_event_removed a)
    (removed_event_future b) (hyperboloid_two_event_removed b) E hform hor he.symm

end PC42.Parabolic
