import Mathlib.Analysis.SpecialFunctions.SmoothTransition
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Tactic

open Set Filter
open scoped Topology ContDiff

noncomputable section
namespace PC42.Parabolic

abbrev ProfilePoint := Fin 3 → ℝ
abbrev Labels := ℤ → Bool
abbrev Kind := Fin 5

def centre (i : Kind) : ProfilePoint :=
  ![if i = 3 then 9/8 else 1, (i.val : ℝ)/12, if i = 2 then 1/8 else 0]

def height (a : Labels) (n : ℤ) (i : Kind) : ℝ :=
  if i = 4 then (if a n then 2 else 1) else (i.val : ℝ) + 3

theorem height_pos (a : Labels) (n : ℤ) (i : Kind) : 0 < height a n i := by
  unfold height
  split <;> positivity

theorem height_le (a : Labels) (n : ℤ) (i : Kind) : height a n i ≤ 6 := by
  fin_cases i <;> cases h : a n <;> norm_num [height, h]

def squareDist (p c : ProfilePoint) : ℝ := ∑ j : Fin 3, (p j - c j)^2
def bump (i : Kind) (p : ProfilePoint) : ℝ :=
  expNegInvGlue (1 - 10000 * squareDist p (centre i)) / expNegInvGlue 1

theorem bump_nonneg (i : Kind) (p : ProfilePoint) : 0 ≤ bump i p :=
  div_nonneg (expNegInvGlue.nonneg _) (expNegInvGlue.nonneg _)

theorem bump_le_one (i : Kind) (p : ProfilePoint) : bump i p ≤ 1 := by
  have hs : 0 ≤ squareDist p (centre i) := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  apply (div_le_one (expNegInvGlue.pos_of_pos zero_lt_one)).mpr
  exact expNegInvGlue.monotone (by linarith)

@[simp] theorem bump_centre (i : Kind) : bump i (centre i) = 1 := by
  simp [bump, squareDist, (expNegInvGlue.pos_of_pos zero_lt_one).ne']

theorem bump_zero_of_coordinate (i : Kind) (p : ProfilePoint) (j : Fin 3)
    (hj : 1/100 ≤ |p j - centre i j|) : bump i p = 0 := by
  have hsq : (1/100 : ℝ)^2 ≤ (p j - centre i j)^2 := by
    rw [← sq_abs (p j - centre i j)]
    gcongr
  have hb : (p j - centre i j)^2 ≤ squareDist p (centre i) :=
    Finset.single_le_sum (f := fun k : Fin 3 => (p k - centre i k)^2)
      (fun k _ => sq_nonneg _) (Finset.mem_univ j)
  have hz : 1 - 10000 * squareDist p (centre i) ≤ 0 := by nlinarith only [hsq, hb]
  simp [bump, expNegInvGlue.zero_of_nonpos hz]

private theorem smooth_profile_coord (i : Fin 3) : ContDiff ℝ ∞ (fun p : ProfilePoint => p i) :=
  contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i

theorem smooth_bump (i : Kind) : ContDiff ℝ ∞ (bump i) := by
  unfold bump squareDist
  apply (expNegInvGlue.contDiff.comp ?_).div_const
  exact contDiff_const.sub (contDiff_const.mul (ContDiff.sum fun j _ =>
    ((smooth_profile_coord j).sub contDiff_const).pow 2))

def cell (s : ℝ) : ℤ := ⌊s + 1/2⌋
def cellPoint (n : ℤ) (p : ProfilePoint) : ProfilePoint := ![p 0, p 1 - n, p 2]
def cellProfile (a : Labels) (n : ℤ) (p : ProfilePoint) : ℝ :=
  ∑ i : Kind, height a n i * bump i (cellPoint n p)
def profile (a : Labels) (p : ProfilePoint) : ℝ := cellProfile a (cell (p 1)) p

theorem nonneg_profile (a : Labels) (p : ProfilePoint) : 0 ≤ profile a p := by
  unfold profile cellProfile
  exact Finset.sum_nonneg fun _ _ => mul_nonneg (height_pos _ _ _).le (bump_nonneg _ _)

theorem profile_le (a : Labels) (p : ProfilePoint) : profile a p ≤ 30 := by
  unfold profile cellProfile
  calc
    _ ≤ ∑ _i : Kind, (6 : ℝ) := by
      apply Finset.sum_le_sum
      intro i _
      calc
        _ ≤ height a (cell (p 1)) i * 1 :=
          mul_le_mul_of_nonneg_left (bump_le_one _ _) (height_pos _ _ _).le
        _ ≤ 6 := by simpa only [mul_one] using height_le a (cell (p 1)) i
    _ = 30 := by norm_num

private theorem smooth_cellPoint (n : ℤ) : ContDiff ℝ ∞ (cellPoint n) := by
  apply contDiff_pi.mpr; intro i
  fin_cases i
  · exact smooth_profile_coord 0
  · exact (smooth_profile_coord 1).sub contDiff_const
  · exact smooth_profile_coord 2

theorem smooth_cellProfile (a : Labels) (n : ℤ) : ContDiff ℝ ∞ (cellProfile a n) := by
  apply ContDiff.sum
  intro i _
  exact contDiff_const.mul ((smooth_bump i).comp (smooth_cellPoint n))

private theorem cell_eq {s : ℝ} {n : ℤ} (hleft : (n : ℝ) - 1/2 ≤ s)
    (hright : s < (n : ℝ) + 1/2) : cell s = n := by
  exact Int.floor_eq_iff.mpr ⟨by linarith, by linarith⟩

private theorem small_centre_s (i : Kind) : 0 ≤ centre i 1 ∧ centre i 1 ≤ 1/3 := by
  fin_cases i <;> norm_num [centre]

private theorem cellProfile_zero_at_edge (a : Labels) (n : ℤ) (p : ProfilePoint)
    (h : p 1 - (n : ℝ) ≤ -9/20 ∨ 9/20 ≤ p 1 - (n : ℝ)) : cellProfile a n p = 0 := by
  unfold cellProfile
  apply Finset.sum_eq_zero
  intro i _
  have hc := small_centre_s i
  have hz : (1/100 : ℝ) ≤ |cellPoint n p 1 - centre i 1| := by
    change (1/100 : ℝ) ≤ |p 1 - (n : ℝ) - centre i 1|
    rcases h with hn | hp
    · rw [abs_of_nonpos (by linarith only [hn, hc.1])]
      linarith only [hn, hc.1]
    · rw [abs_of_nonneg (by linarith only [hp, hc.2])]
      linarith only [hp, hc.2]
  simp [bump_zero_of_coordinate i _ 1 hz]

/-- A single cell formula agrees with the profile on a whole neighbourhood, simultaneously for all labels. -/
theorem profile_local_cell (p : ProfilePoint) :
    ∀ᶠ q in 𝓝 p, ∀ a : Labels, profile a q = cellProfile a (cell (p 1)) q := by
  let n := cell (p 1)
  have hp := Int.floor_eq_iff.mp (show ⌊p 1 + (1/2 : ℝ)⌋ = n from rfl)
  have hright : p 1 < (n : ℝ) + 1/2 := by linarith [hp.2]
  by_cases hleft : (n : ℝ) - 1/2 < p 1
  · have hnear : ∀ᶠ q : ProfilePoint in 𝓝 p, (n : ℝ) - 1/2 < q 1 ∧ q 1 < (n : ℝ) + 1/2 :=
      (continuousAt_const.eventually_lt (continuous_apply 1).continuousAt hleft).and
        ((continuous_apply 1).continuousAt.eventually_lt continuousAt_const hright)
    exact hnear.mono (fun q hq a => by rw [profile, cell_eq hq.1.le hq.2])
  · have hboundary : p 1 = (n : ℝ) - 1/2 := by linarith [hp.1, le_of_not_gt hleft]
    have hnear : ∀ᶠ q : ProfilePoint in 𝓝 p, (n : ℝ) - 11/20 < q 1 ∧ q 1 < (n : ℝ) - 9/20 :=
      (continuousAt_const.eventually_lt (continuous_apply 1).continuousAt (by linarith [hboundary])).and
        ((continuous_apply 1).continuousAt.eventually_lt continuousAt_const (by linarith [hboundary]))
    filter_upwards [hnear] with q hq a
    have hn : cellProfile a n q = 0 := cellProfile_zero_at_edge a n q (Or.inl (by linarith [hq.2]))
    by_cases hqn : (n : ℝ) - 1/2 ≤ q 1
    · rw [profile, cell_eq hqn (by linarith [hq.2])]
    · have hqcell : cell (q 1) = n - 1 := by
        apply cell_eq <;> push_cast <;> linarith [hq.1, le_of_not_ge hqn]
      rw [profile, hqcell, hn]
      apply cellProfile_zero_at_edge
      right; push_cast; linarith [hq.1]

theorem profile_local (p : ProfilePoint) : ∃ n : ℤ,
    ∀ᶠ q in 𝓝 p, ∀ a : Labels, profile a q = cellProfile a n q :=
  ⟨cell (p 1), profile_local_cell p⟩

theorem smooth_profile (a : Labels) : ContDiff ℝ ∞ (profile a) := by
  rw [contDiff_iff_contDiffAt]
  intro p
  obtain ⟨n, hnear⟩ := profile_local p
  exact (smooth_cellProfile a n).contDiffAt.congr_of_eventuallyEq (hnear.mono fun _ hq => hq a)

theorem profile_zero_low (a : Labels) {p : ProfilePoint} (hp : p 0 ≤ 1/2) : profile a p = 0 := by
  unfold profile cellProfile
  apply Finset.sum_eq_zero
  intro i _
  have hc : 1 ≤ centre i 0 := by fin_cases i <;> norm_num [centre]
  have hz : 1/100 ≤ |cellPoint (cell (p 1)) p 0 - centre i 0| := by
    change (1/100 : ℝ) ≤ |p 0 - centre i 0|
    rw [abs_of_nonpos (by linarith only [hp, hc])]
    linarith only [hp, hc]
  simp [bump_zero_of_coordinate i _ 0 hz]

def shiftLabels (k : ℤ) (a : Labels) : Labels := fun n => a (n - k)
def shiftPoint (k : ℤ) (p : ProfilePoint) : ProfilePoint := ![p 0, p 1 + k, p 2]

theorem cell_shift (k : ℤ) (s : ℝ) : cell (s + k) = cell s + k := by
  unfold cell
  rw [show s + (k : ℝ) + 1/2 = (s + 1/2) + (k : ℝ) by ring, Int.floor_add_intCast]

theorem profile_shift (k : ℤ) (a : Labels) (p : ProfilePoint) :
    profile (shiftLabels k a) (shiftPoint k p) = profile a p := by
  unfold profile
  change cellProfile (shiftLabels k a) (cell (p 1 + k)) (shiftPoint k p) = _
  rw [cell_shift]
  have hpoint : cellPoint (cell (p 1) + k) (shiftPoint k p) = cellPoint (cell (p 1)) p := by
    funext i; fin_cases i <;> simp [cellPoint, shiftPoint]
  simp [cellProfile, height, shiftLabels, hpoint]

end PC42.Parabolic
