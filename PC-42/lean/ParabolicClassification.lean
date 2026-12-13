import ParabolicAnchorAlgebra

open PC000042 Set

noncomputable section
namespace PC42.Parabolic

private theorem maps_anchor {a b : Labels} (e : Coordinates ≃ₜ Coordinates)
    (hdom : e '' ambientDomain a = ambientDomain b) (hquad : ∀ x, quadratic (e x) = quadratic x)
    (n : ℤ) (i : Fin 4) : ∃ m, e (anchor n i) = anchor m i := by
  have hp : Peak a (anchor n i) := by rw [← anchor_independent a]; exact marked_peak _ _ _
  obtain ⟨m,j,heq⟩ := peak_marker (map_peak e hdom hquad hp)
  have hneq : i.castSucc ≠ (4 : Kind) := by
    intro h
    have he := congrArg Fin.val h
    change i.val = 4 at he
    have hi := i.isLt
    omega
  have hval : quadratic (marked a n i.castSucc) = quadratic (marked b m j) := by
    rw [anchor_independent, ← heq, hquad]
  have hij := anchor_type hneq hval
  subst j
  exact ⟨m, heq.trans (anchor_independent b m i)⟩

theorem linear_classifies {a b : Labels} (L : Coordinates ≃L[ℝ] Coordinates)
    (hdom : L '' ambientDomain a = ambientDomain b) (hquad : ∀ x, quadratic (L x) = quadratic x) :
    ∃ k : ℤ, b = shiftLabels k a := by
  let e : Coordinates ≃ₜ Coordinates := L.toHomeomorph
  have heDom : e '' ambientDomain a = ambientDomain b := hdom
  have heQuad : ∀ x, quadratic (e x) = quadratic x := hquad
  obtain ⟨k,hk⟩ := maps_anchor e heDom heQuad 0 0
  have hInvDom : e.symm '' ambientDomain b = ambientDomain a := by
    rw [← heDom, Set.image_image]
    simp [Function.comp_def]
  have hInvQuad (x : Coordinates) : quadratic (e.symm x) = quadratic x := by
    simpa using (heQuad (e.symm x)).symm
  have hAnchor (i : Fin 4) : L (anchor 0 i) = anchor k i := by
    obtain ⟨m,hm⟩ := maps_anchor e heDom heQuad 0 i
    obtain ⟨l,hl⟩ := maps_anchor e.symm hInvDom hInvQuad k i
    have hli : L (anchor l i) = anchor k i := by
      change e (anchor l i) = anchor k i
      rw [← hl,e.apply_symm_apply]
    have hk' : L (anchor 0 0) = anchor k 0 := hk
    have hm' : L (anchor 0 i) = anchor m i := hm
    have hsep1 := separation_preserved (L := L.toContinuousLinearMap) hquad (anchor 0 0) (anchor 0 i)
    have hsep2 := separation_preserved (L := L.toContinuousLinearMap) hquad (anchor 0 0) (anchor l i)
    change separation (L (anchor 0 0)) (L (anchor 0 i)) = _ at hsep1
    change separation (L (anchor 0 0)) (L (anchor l i)) = _ at hsep2
    rw [hk', hm'] at hsep1
    rw [hk', hli] at hsep2
    by_contra hne
    have hmk : m ≠ k := fun h => hne (h ▸ hm')
    have hstrict := nearest_anchor i hmk
    have hweak : separation (anchor 0 0) (anchor 0 i) ≤ separation (anchor 0 0) (anchor l i) := by
      by_cases h0 : l = 0
      · simp [h0]
      · exact (nearest_anchor i h0).le
    linarith only [hsep1,hsep2,hstrict,hweak]
  have hLRot : L.toContinuousLinearMap = rotationCLM k := by
    apply anchors_determine_linear
    intro i
    change L (anchor 0 i) = rotate k (anchor 0 i)
    rw [hAnchor,rotate_anchor,zero_add]
  have hL (x : Coordinates) : L x = rotate k x := congrArg (fun f : Coordinates →L[ℝ] Coordinates => f x) hLRot
  have hbits (n : ℤ) : a n = b (n+k) := by
    have hp := marked_peak a n 4
    obtain ⟨m,j,heq⟩ := peak_marker (map_peak e heDom heQuad hp)
    have hvalue : quadratic (marked a n 4) = quadratic (marked b m j) := by rw [← heq,heQuad]
    have hj := data_type hvalue
    subst j
    have hmarks : marked (shiftLabels k a) (n+k) 4 = marked b m 4 := by
      change L (marked a n 4) = marked b m 4 at heq
      rwa [hL,rotate_marked] at heq
    have hparam := congrArg boundaryParam hmarks
    change boundaryParam (boundaryPoint (shiftLabels k a) (marker (n+k) 4)) =
      boundaryParam (boundaryPoint b (marker m 4)) at hparam
    rw [boundaryParam_point (marker_pos _ _),boundaryParam_point (marker_pos _ _)] at hparam
    have hcell := congrArg (fun x : ProfilePoint => cell (x 1)) hparam
    simp only [cell_marker] at hcell
    rw [← hcell] at hvalue
    exact bit_of_quad_eq hvalue
  refine ⟨k, ?_⟩
  funext n
  unfold shiftLabels
  simpa using (hbits (n-k)).symm

end PC42.Parabolic
