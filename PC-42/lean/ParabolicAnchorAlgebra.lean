import ParabolicRotation
import ParabolicPeaks

open PC000042 Set

noncomputable section
namespace PC42.Parabolic

def anchor (n : ℤ) (i : Fin 4) : Coordinates := marked (fun _ => false) n i.castSucc

private theorem marker_formula (a : Labels) (n : ℤ) (i : Kind) :
    nullCoords (marked a n i) =
      ![centre i 0,
        (1 + (centre i 0 * ((n : ℝ) + centre i 1))^2 + centre i 2^2 + amplitude * height a n i) /
          centre i 0,
        centre i 0 * ((n : ℝ) + centre i 1), centre i 2] := by
  let p := marker n i
  have hu : p 0 ≠ 0 := (show 0 < p 0 from marker_pos n i).ne'
  have hparam : reducedPoint ![p 0,p 0*p 1,p 2] = p := by
    funext j; fin_cases j <;> simp [reducedPoint,hu]
  rw [marked, null_boundaryPoint]
  change ![p 0,labelCut a ![p 0,p 0*p 1,p 2]/p 0,p 0*p 1,p 2] = _
  simp only [labelCut, hparam]
  rw [show profile a p = height a n i from profile_at_marker a n i]
  simp [p,marker,shiftPoint,add_comm]

theorem anchor_independent (a : Labels) (n : ℤ) (i : Fin 4) : marked a n i.castSucc = anchor n i := by
  apply nullHomeomorph.injective
  change nullCoords (marked a n i.castSucc) = nullCoords (marked (fun _ => false) n i.castSucc)
  rw [marker_formula,marker_formula]
  have hi : i.castSucc ≠ (4 : Kind) := by
    intro h
    have heq := congrArg Fin.val h
    change i.val = 4 at heq
    have hlt := i.isLt
    omega
  simp [height,hi]

theorem rotate_markerPoint (k n : ℤ) (i : Kind) : shiftPoint k (marker n i) = marker (n+k) i := by
  funext j; fin_cases j <;> simp [marker,shiftPoint,Int.cast_add]; ring

theorem rotate_marked (k : ℤ) (a : Labels) (n : ℤ) (i : Kind) :
    rotate k (marked a n i) = marked (shiftLabels k a) (n+k) i := by
  rw [marked,rotateBoundaryPoint (marker_pos n i),rotate_markerPoint,← marked]

theorem rotate_anchor (k n : ℤ) (i : Fin 4) : rotate k (anchor n i) = anchor (n+k) i := by
  change rotate k (marked (fun _ => false) n i.castSucc) = anchor (n+k) i
  rw [rotate_marked, anchor_independent]

def separation (p q : Coordinates) : ℝ := (quadratic (p+q) - quadratic p - quadratic q)/2

theorem separation_preserved {L : Coordinates →L[ℝ] Coordinates}
    (hL : ∀ q, quadratic (L q) = quadratic q) (p q : Coordinates) :
    separation (L p) (L q) = separation p q := by
  rw [separation, ← map_add, hL, hL, hL]
  rfl

theorem separation_rotate (k : ℤ) (p q : Coordinates) :
    separation (rotate k p) (rotate k q) = separation p q :=
  separation_preserved (L := rotationCLM k) (rotation_quad k) p q

private theorem separation_formula (p q : Coordinates) : separation p q =
    (nullCoords p 0 * nullCoords q 1 + nullCoords p 1 * nullCoords q 0)/2 -
      nullCoords p 2 * nullCoords q 2 - nullCoords p 3 * nullCoords q 3 := by
  simp [separation, quadratic, nullCoords]
  ring

private theorem anchor_separation (k : ℤ) (i : Fin 4) :
    separation (anchor 0 0) (anchor k i) - separation (anchor 0 0) (anchor 0 i) =
      centre i.castSucc 0 / 2 * ((k : ℝ)^2 + 2 * (k : ℝ) * centre i.castSucc 1) := by
  unfold anchor
  rw [separation_formula, separation_formula, marker_formula, marker_formula, marker_formula]
  fin_cases i <;> norm_num [centre, height, amplitude] <;> ring

private theorem nearest_initial (i : Fin 4) {k : ℤ} (hk : k ≠ 0) :
    separation (anchor 0 0) (anchor 0 i) < separation (anchor 0 0) (anchor k i) := by
  have hu : 0 < centre i.castSucc 0 := by fin_cases i <;> norm_num [centre]
  have hs : 0 ≤ centre i.castSucc 1 ∧ centre i.castSucc 1 ≤ 1/4 := by
    fin_cases i <;> norm_num [centre]
  have hquad : 0 < (k : ℝ)^2 + 2 * (k : ℝ) * centre i.castSucc 1 := by
    rcases lt_or_gt_of_ne hk with hneg | hpos
    · have hki : k ≤ -1 := by omega
      have hkR : (k : ℝ) ≤ -1 := by exact_mod_cast hki
      have hprod : 0 < (k : ℝ) * ((k : ℝ) + 2 * centre i.castSucc 1) := by
        exact mul_pos_of_neg_of_neg (by linarith only [hkR]) (by linarith only [hkR,hs.2])
      nlinarith only [hprod]
    · have hki : 1 ≤ k := by omega
      have hkR : (1 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hki
      have hprod : 0 < (k : ℝ) * ((k : ℝ) + 2 * centre i.castSucc 1) := by
        exact mul_pos (by linarith only [hkR]) (by linarith only [hkR,hs.1])
      nlinarith only [hprod]
  have hdiff := anchor_separation k i
  have hp := mul_pos (div_pos hu (by norm_num : (0 : ℝ) < 2)) hquad
  linarith only [hdiff,hp]

theorem nearest_anchor (i : Fin 4) {n m : ℤ} (hmn : m ≠ n) :
    separation (anchor n 0) (anchor n i) < separation (anchor n 0) (anchor m i) := by
  have h := nearest_initial i (k := m-n) (sub_ne_zero.mpr hmn)
  have h₁ := separation_rotate n (anchor 0 0) (anchor 0 i)
  have h₂ := separation_rotate n (anchor 0 0) (anchor (m-n) i)
  simp only [rotate_anchor, zero_add, sub_add_cancel] at h₁ h₂
  linarith only [h,h₁,h₂]

private def anchorMatrix : MetricMatrix := fun j i => anchor 0 i j

private theorem anchorMatrix_det : anchorMatrix.det ≠ 0 := by
  have hrow (i : Fin 4) : anchor 0 i = standard
      ![centre i.castSucc 0,
        (1 + (centre i.castSucc 0 * centre i.castSucc 1)^2 + centre i.castSucc 2^2 +
          amplitude * height (fun _ => false) 0 i.castSucc) / centre i.castSucc 0,
        centre i.castSucc 0 * centre i.castSucc 1, centre i.castSucc 2] := by
    conv_lhs => rw [← standard_null (anchor 0 i), anchor, marker_formula]
    simp
  rw [Matrix.det_succ_row_zero]
  simp only [Matrix.det_fin_three, Matrix.submatrix_apply, Fin.sum_univ_succ, anchorMatrix, hrow]
  norm_num [standard, centre, height, amplitude, Fin.succAbove, Fin.castPred, Fin.pred]

theorem anchors_determine_linear {L M : Coordinates →L[ℝ] Coordinates}
    (h : ∀ i : Fin 4, L (anchor 0 i) = M (anchor 0 i)) : L = M := by
  have hA : IsUnit anchorMatrix := (Matrix.isUnit_iff_isUnit_det _).mpr anchorMatrix_det.isUnit
  ext x i
  obtain ⟨v,hv⟩ := Matrix.mulVec_surjective_iff_isUnit.mpr hA x
  have hsum : Matrix.mulVec anchorMatrix v = ∑ j : Fin 4, v j • anchor 0 j := by
    funext k
    simp [Matrix.mulVec, dotProduct, anchorMatrix, Finset.sum_apply, Pi.smul_apply, mul_comm]
  rw [← hv, hsum, map_sum, map_sum]
  simp only [map_smul, h]

end PC42.Parabolic
