import ParabolicProfile
import Mathlib.Topology.Order.LocalExtr

open Set Filter
open scoped ContDiff Topology

noncomputable section
namespace PC42.Parabolic

def marker (n : ℤ) (i : Kind) : ProfilePoint := shiftPoint n (centre i)

private theorem bump_pos_close {i : Kind} {p : ProfilePoint} (hp : 0 < bump i p) (j : Fin 3) :
    |p j - centre i j| < 1/100 := by
  by_contra! h
  rw [bump_zero_of_coordinate i p j h] at hp
  exact (lt_irrefl 0) hp

private theorem centres_separated {i j : Kind} (hne : i ≠ j) :
    (1/12 : ℝ) ≤ |centre i 1 - centre j 1| := by
  fin_cases i <;> fin_cases j <;> first | exact (hne rfl).elim | norm_num [centre]

theorem bump_other_zero {i j : Kind} {p : ProfilePoint} (hp : 0 < bump i p) (hne : j ≠ i) :
    bump j p = 0 := by
  refine le_antisymm ?_ (bump_nonneg _ _)
  by_contra! hpos
  have hi := bump_pos_close hp 1
  have hj := bump_pos_close hpos 1
  have hsep := centres_separated hne
  have htri := abs_sub_le (centre j 1) (p 1) (centre i 1)
  rw [abs_sub_comm (centre j 1) (p 1)] at htri
  linarith only [hi, hj, hsep, htri]

private theorem cellProfile_single {n : ℤ} {p : ProfilePoint} {i : Kind}
    (hi : 0 < bump i (cellPoint n p)) (a : Labels) :
    cellProfile a n p = height a n i * bump i (cellPoint n p) := by
  unfold cellProfile
  apply Finset.sum_eq_single i
  · intro j _ hji
    simp [bump_other_zero hi hji]
  · simp

@[simp] theorem cell_marker (n : ℤ) (i : Kind) : cell ((marker n i) 1) = n := by
  unfold cell
  apply Int.floor_eq_iff.mpr
  constructor <;> fin_cases i <;> norm_num [marker, shiftPoint, centre] <;> linarith

@[simp] theorem cellPoint_marker (n : ℤ) (i : Kind) : cellPoint n (marker n i) = centre i := by
  funext j; fin_cases j <;> simp [cellPoint, marker, shiftPoint]

theorem profile_at_marker (a : Labels) (n : ℤ) (i : Kind) :
    profile a (marker n i) = height a n i := by
  have hb : 0 < bump i (cellPoint n (marker n i)) := by simp
  rw [profile, cell_marker, cellProfile_single hb]
  simp

private theorem bump_strict_of_dist {i : Kind} {p q : ProfilePoint} (hp : 0 < bump i p)
    (hd : squareDist q (centre i) < squareDist p (centre i)) : bump i p < bump i q := by
  have hp' : 0 < 1 - 10000 * squareDist p (centre i) := by
    by_contra! h; simp [bump, expNegInvGlue.zero_of_nonpos h] at hp
  have harg : 1 - 10000 * squareDist p (centre i) < 1 - 10000 * squareDist q (centre i) := by
    linarith only [hd]
  unfold bump
  apply (div_lt_div_iff_of_pos_right (expNegInvGlue.pos_of_pos zero_lt_one)).mpr
  simp only [expNegInvGlue, ite_eq_right hp'.not_ge, ite_eq_right (hp'.trans harg).not_ge]
  exact Real.exp_lt_exp.mpr (neg_lt_neg ((inv_lt_inv₀ (hp'.trans harg) hp').mpr harg))

private theorem bump_peak {i : Kind} {p : ProfilePoint} (hpos : 0 < bump i p)
    (hmax : IsLocalMax (bump i) p) : p = centre i := by
  by_contra hne
  have hdist : 0 < squareDist p (centre i) := by
    obtain ⟨j, hj⟩ := not_forall.mp (fun h : ∀ j, p j = centre i j => hne (funext h))
    exact (sq_pos_of_ne_zero (sub_ne_zero.mpr hj)).trans_le
      (Finset.single_le_sum (f := fun k : Fin 3 => (p k - centre i k)^2)
        (fun k _ => sq_nonneg _) (Finset.mem_univ j))
  let move (t : ℝ) : ProfilePoint := p + t • (centre i - p)
  have hcont : Continuous move := by unfold move; fun_prop
  have htend : Tendsto move (𝓝[>] (0 : ℝ)) (𝓝 p) := by
    have h := (hcont.continuousAt (x := 0)).tendsto.mono_left
      (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
    simpa [move] using h
  have hsoon := htend.eventually hmax
  have hgt : ∀ᶠ t : ℝ in 𝓝[>] (0 : ℝ), 0 < t := self_mem_nhdsWithin
  have hlt : ∀ᶠ t : ℝ in 𝓝[>] (0 : ℝ), t < 1 :=
    (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0) (Iio_mem_nhds zero_lt_one)
  obtain ⟨t, ht, htpos, htlt⟩ := (hsoon.and (hgt.and hlt)).exists
  have hscale : squareDist (move t) (centre i) = (1 - t)^2 * squareDist p (centre i) := by
    unfold squareDist
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    change (p j + t * (centre i j - p j) - centre i j)^2 = _
    ring
  have hsmall : squareDist (move t) (centre i) < squareDist p (centre i) := by
    rw [hscale]
    have hscalar : (1 - t)^2 < (1 : ℝ)^2 :=
      (sq_lt_sq₀ (sub_nonneg.mpr htlt.le) zero_le_one).mpr (by linarith only [htpos])
    simpa using mul_lt_mul_of_pos_right hscalar hdist
  exact (not_le_of_gt (bump_strict_of_dist hpos hsmall)) ht

private theorem continuous_cellPoint (n : ℤ) : Continuous (cellPoint n) := by
  apply continuous_pi
  intro i
  fin_cases i
  · exact continuous_apply 0
  · exact (continuous_apply 1).sub continuous_const
  · exact continuous_apply 2

private theorem continuous_shiftPoint (n : ℤ) : Continuous (shiftPoint n) := by
  apply continuous_pi
  intro i
  fin_cases i
  · exact continuous_apply 0
  · exact (continuous_apply 1).add continuous_const
  · exact continuous_apply 2

@[simp] theorem cellPoint_shiftPoint (n : ℤ) (p : ProfilePoint) :
    cellPoint n (shiftPoint n p) = p := by
  funext i; fin_cases i <;> simp [cellPoint, shiftPoint]

@[simp] theorem shiftPoint_cellPoint (n : ℤ) (p : ProfilePoint) :
    shiftPoint n (cellPoint n p) = p := by
  funext i; fin_cases i <;> simp [cellPoint, shiftPoint]

private theorem profile_locally_single {a : Labels} {p : ProfilePoint} {i : Kind}
    (hi : 0 < bump i (cellPoint (cell (p 1)) p)) :
    profile a =ᶠ[𝓝 p] fun q => height a (cell (p 1)) i * bump i (cellPoint (cell (p 1)) q) := by
  have hcont := (smooth_bump i).continuous.comp (continuous_cellPoint (cell (p 1)))
  have hpos : ∀ᶠ q in 𝓝 p, 0 < bump i (cellPoint (cell (p 1)) q) :=
    continuousAt_const.eventually_lt hcont.continuousAt hi
  filter_upwards [profile_local_cell p, hpos] with q hq hpositive
  exact (hq a).trans (cellProfile_single hpositive a)

theorem positive_profile_peak {a : Labels} {p : ProfilePoint} (hp : 0 < profile a p)
    (hmax : IsLocalMax (profile a) p) : ∃ n i, p = marker n i := by
  let n := cell (p 1)
  have hExists : ∃ i : Kind, 0 < bump i (cellPoint n p) := by
    by_contra! hnone
    have hz : cellProfile a n p = 0 := by
      apply Finset.sum_eq_zero
      intro i _
      simp [le_antisymm (hnone i) (bump_nonneg i _)]
    change 0 < cellProfile a n p at hp
    rw [hz] at hp
    exact (lt_irrefl 0) hp
  obtain ⟨i, hi⟩ := hExists
  have he := profile_locally_single (a := a) hi
  have he0 : profile a p = height a n i * bump i (cellPoint n p) := he.self_of_nhds
  have hlocal : ∀ᶠ q in 𝓝 p, bump i (cellPoint n q) ≤ bump i (cellPoint n p) := by
    filter_upwards [hmax, he] with q hq heq
    have hpos := height_pos a n i
    change profile a q ≤ profile a p at hq
    rw [heq, he0] at hq
    exact le_of_mul_le_mul_left hq hpos
  have hshift : Tendsto (shiftPoint n) (𝓝 (cellPoint n p)) (𝓝 p) := by
    simpa using ((continuous_shiftPoint n).continuousAt (x := cellPoint n p)).tendsto
  have hMaxBump : IsLocalMax (bump i) (cellPoint n p) := by
    have h := hshift.eventually hlocal
    simp only [cellPoint_shiftPoint] at h
    exact h
  exact ⟨n, i, by rw [marker, ← bump_peak hi hMaxBump, shiftPoint_cellPoint]⟩

theorem isLocalMax_marker (a : Labels) (n : ℤ) (i : Kind) : IsLocalMax (profile a) (marker n i) := by
  have hb : 0 < bump i (cellPoint (cell ((marker n i) 1)) (marker n i)) := by simp
  have he := profile_locally_single (a := a) hb
  rw [cell_marker] at he
  filter_upwards [he] with q hq
  rw [hq, profile_at_marker]
  simpa only [mul_one] using mul_le_mul_of_nonneg_left (bump_le_one i (cellPoint n q))
    (height_pos a n i).le

end PC42.Parabolic
