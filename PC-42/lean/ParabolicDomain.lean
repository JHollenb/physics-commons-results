import ParabolicChart
import ParabolicProfile

open PC000042 Set Filter
open scoped ContDiff Topology

noncomputable section
namespace PC42.Parabolic

def amplitude : ℝ := 1/1048576

def reducedPoint (p : ProfilePoint) : ProfilePoint := ![p 0, p 1 / p 0, p 2]

def labelCut (a : Labels) (p : ProfilePoint) : ℝ :=
  1 + p 1 ^ 2 + p 2 ^ 2 + amplitude * profile a (reducedPoint p)

theorem cut_lower (a : Labels) (p : ProfilePoint) : 1 + p 1 ^ 2 + p 2 ^ 2 ≤ labelCut a p := by
  unfold labelCut amplitude
  exact le_add_of_nonneg_right (mul_nonneg (by norm_num) (nonneg_profile a _))

theorem cut_upper (a : Labels) (p : ProfilePoint) : labelCut a p ≤ 2 + p 1 ^ 2 + p 2 ^ 2 := by
  unfold labelCut amplitude
  linarith only [profile_le a (reducedPoint p)]

theorem cut_positive (a : Labels) (p : ProfilePoint) : 0 < labelCut a p :=
  lt_of_lt_of_le (by positivity) (cut_lower a p)

private theorem smooth_profileCoord (i : Fin 3) : ContDiff ℝ ∞ (fun p : ProfilePoint => p i) :=
  contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i

theorem reducedPoint_smoothAt {p : ProfilePoint} (hp : p 0 ≠ 0) :
    ContDiffAt ℝ ∞ reducedPoint p := by
  apply contDiffAt_pi.mpr
  intro i
  fin_cases i
  · exact (smooth_profileCoord 0).contDiffAt
  · exact (smooth_profileCoord 1).contDiffAt.div (smooth_profileCoord 0).contDiffAt hp
  · exact (smooth_profileCoord 2).contDiffAt

theorem labelCut_smooth (a : Labels) : ContDiff ℝ ∞ (labelCut a) := by
  have hProfile : ContDiff ℝ ∞ (profile a ∘ reducedPoint) := by
    rw [contDiff_iff_contDiffAt]
    intro p
    by_cases hp : p 0 = 0
    · apply contDiffAt_const.congr_of_eventuallyEq
      have hnear : ∀ᶠ q : ProfilePoint in 𝓝 p, q 0 < 1/2 :=
        (continuous_apply 0).continuousAt.eventually_lt continuousAt_const (by simp [hp])
      exact hnear.mono (fun q hq => profile_zero_low a (p := reducedPoint q) hq.le)
    · exact ((smooth_profile a).contDiffAt (x := reducedPoint p)).comp p (reducedPoint_smoothAt hp)
  exact ((contDiff_const.add ((smooth_profileCoord 1).pow 2)).add
    ((smooth_profileCoord 2).pow 2)).add (contDiff_const.mul hProfile)

/-- One label at most is needed on a neighbourhood of each input point. -/
theorem labelCut_finite (p : ProfilePoint) : ∃ n : ℤ,
    ∀ᶠ q in 𝓝 p, ∀ a b : Labels, a n = b n → labelCut a q = labelCut b q := by
  by_cases hp : p 0 = 0
  · refine ⟨0, ?_⟩
    have hnear : ∀ᶠ q : ProfilePoint in 𝓝 p, q 0 < 1/2 :=
      (continuous_apply 0).continuousAt.eventually_lt continuousAt_const (by simp [hp])
    exact hnear.mono fun q hq a b _ => by
      rw [labelCut, labelCut, profile_zero_low a (p := reducedPoint q) hq.le,
        profile_zero_low b (p := reducedPoint q) hq.le]
  · obtain ⟨n, hnear⟩ := profile_local (reducedPoint p)
    refine ⟨n, ?_⟩
    have h := (reducedPoint_smoothAt hp).continuousAt.tendsto.eventually hnear
    filter_upwards [h] with q hq a b hab
    simp [labelCut, hq a, hq b, cellProfile, height, hab]

def standard (x : Coordinates) : Coordinates := ![(x 0 + x 1)/2, (x 1 - x 0)/2, x 2, x 3]
def nullCoords (x : Coordinates) : Coordinates := ![x 0 - x 1, x 0 + x 1, x 2, x 3]

@[simp] theorem null_standard (x : Coordinates) : nullCoords (standard x) = x := by
  funext i; fin_cases i <;> simp [nullCoords, standard] <;> ring

@[simp] theorem standard_null (x : Coordinates) : standard (nullCoords x) = x := by
  funext i; fin_cases i <;> simp [nullCoords, standard]

private theorem smooth_ambientCoord (i : Index) : ContDiff ℝ ∞ (fun p : Coordinates => p i) :=
  contDiff_apply ℝ (fun _ : Index => ℝ) i

theorem standard_smooth : ContDiff ℝ ∞ standard := by
  apply contDiff_pi.mpr; intro i; fin_cases i
  · exact ((smooth_ambientCoord 0).add (smooth_ambientCoord 1)).div_const 2
  · exact ((smooth_ambientCoord 1).sub (smooth_ambientCoord 0)).div_const 2
  · exact smooth_ambientCoord 2
  · exact smooth_ambientCoord 3

theorem null_smooth : ContDiff ℝ ∞ nullCoords := by
  apply contDiff_pi.mpr; intro i; fin_cases i
  · exact (smooth_ambientCoord 0).sub (smooth_ambientCoord 1)
  · exact (smooth_ambientCoord 0).add (smooth_ambientCoord 1)
  · exact smooth_ambientCoord 2
  · exact smooth_ambientCoord 3

def ambientDomain (a : Labels) : Set Coordinates := nullCoords ⁻¹' domain (labelCut a)
def ambientEncode (a : Labels) : Coordinates → Coordinates := standard ∘ encode (labelCut a)
def ambientDecode (a : Labels) : Coordinates → Coordinates := decode (labelCut a) ∘ nullCoords

theorem ambientEncode_smooth (a : Labels) : ContDiff ℝ ∞ (ambientEncode a) :=
  standard_smooth.comp (smooth_encode (labelCut_smooth a) (cut_positive a))

theorem ambientDecode_smooth (a : Labels) : ContDiffOn ℝ ∞ (ambientDecode a) (ambientDomain a) :=
  (smooth_decode (labelCut_smooth a)).comp null_smooth.contDiffOn (fun _ hx => hx)

theorem ambientDomain_open (a : Labels) : IsOpen (ambientDomain a) :=
  (domain_open (labelCut_smooth a)).preimage null_smooth.continuous

def ambientChart (a : Labels) : OpenPartialHomeomorph Coordinates Coordinates where
  toFun := ambientEncode a
  invFun := ambientDecode a
  source := univ
  target := ambientDomain a
  map_source' := fun {x} _ => by
    change nullCoords (standard (encode (labelCut a) x)) ∈ domain (labelCut a)
    rw [null_standard]
    exact encode_mem (cut_positive a) x
  map_target' := fun {_} _ => mem_univ _
  left_inv' := fun {x} _ => by
    change decode (labelCut a) (nullCoords (standard (encode (labelCut a) x))) = x
    rw [null_standard, decode_encode]
  right_inv' := fun {x} hx => by
    change standard (encode (labelCut a) (decode (labelCut a) (nullCoords x))) = x
    rw [encode_decode hx, standard_null]
  continuousOn_toFun := (ambientEncode_smooth a).continuous.continuousOn
  continuousOn_invFun := (ambientDecode_smooth a).continuousOn
  open_source := isOpen_univ
  open_target := ambientDomain_open a

theorem exactWedge (a : Labels) (x : Coordinates) (hx : |x 0| ≤ spatialRadius x / 2) :
    x ∈ ambientDomain a := by
  right
  have hcut := cut_lower a (base (nullCoords x))
  have hsq : spatialRadius x ^ 2 = x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 := by
    unfold spatialRadius
    rw [Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)]
    simp [Fin.sum_univ_succ, add_assoc]
  have hr : 0 ≤ spatialRadius x := Real.sqrt_nonneg _
  have htime : (x 0) ^ 2 ≤ (spatialRadius x / 2) ^ 2 := by
    rw [← sq_abs (x 0)]
    gcongr
  change 0 < labelCut a (base (nullCoords x)) - (x 0 - x 1) * (x 0 + x 1)
  change 1 + x 2 ^ 2 + x 3 ^ 2 ≤ labelCut a (base (nullCoords x)) at hcut
  nlinarith only [hcut, htime, hsq, sq_nonneg (spatialRadius x)]

end PC42.Parabolic
