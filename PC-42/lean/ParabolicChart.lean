import PC42Interface
import Mathlib.Analysis.SpecialFunctions.SmoothTransition
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

open PC000042 Set Filter
open scoped ContDiff Topology

noncomputable section
namespace PC42.Parabolic

/-- Null coordinates `(u,v,y,z)` are kept in this order. The second coordinate is the fibre. -/
def base (x : Coordinates) : Fin 3 → ℝ := ![x 0, x 2, x 3]
def fibre (x : Coordinates) (v : ℝ) : Coordinates := ![x 0, v, x 2, x 3]

@[simp] theorem fibre_zero (x : Coordinates) (v : ℝ) : fibre x v 0 = x 0 := rfl
@[simp] theorem fibre_one (x : Coordinates) (v : ℝ) : fibre x v 1 = v := rfl
@[simp] theorem fibre_two (x : Coordinates) (v : ℝ) : fibre x v 2 = x 2 := rfl
@[simp] theorem fibre_three (x : Coordinates) (v : ℝ) : fibre x v 3 = x 3 := rfl
@[simp] theorem base_fibre (x : Coordinates) (v : ℝ) : base (fibre x v) = base x := rfl
@[simp] theorem fibre_self (x : Coordinates) : fibre x (x 1) = x := by
  funext i; fin_cases i <;> rfl
@[simp] theorem fibre_fibre (x : Coordinates) (v w : ℝ) : fibre (fibre x v) w = fibre x w := rfl

private theorem smooth_coord (i : Index) : ContDiff ℝ ∞ (fun x : Coordinates => x i) :=
  contDiff_apply ℝ (fun _ : Index => ℝ) i

theorem smooth_base : ContDiff ℝ ∞ base := by
  apply contDiff_pi.mpr; intro i
  fin_cases i <;> exact smooth_coord _

theorem smooth_fibre : ContDiff ℝ ∞ (fun p : Coordinates × ℝ => fibre p.1 p.2) := by
  apply contDiff_pi.mpr; intro i
  fin_cases i
  · change ContDiff ℝ ∞ (fun p : Coordinates × ℝ => p.1 0)
    exact (smooth_coord 0).comp contDiff_fst
  · exact contDiff_snd
  · change ContDiff ℝ ∞ (fun p : Coordinates × ℝ => p.1 2)
    exact (smooth_coord 2).comp contDiff_fst
  · change ContDiff ℝ ∞ (fun p : Coordinates × ℝ => p.1 3)
    exact (smooth_coord 3).comp contDiff_fst

def slack (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : ℝ := cut (base x) - x 0 * x 1
def domain (cut : (Fin 3 → ℝ) → ℝ) : Set Coordinates := {x | x 0 < 0 ∨ 0 < slack cut x}

theorem domain_mem {cut : (Fin 3 → ℝ) → ℝ} (positiveCut : ∀ p, 0 < cut p) (x : Coordinates) :
    x ∈ domain cut ↔ x 0 ≤ 0 ∨ 0 < slack cut x := by
  constructor
  · rintro (h | h)
    · exact Or.inl h.le
    · exact Or.inr h
  · rintro (h | h)
    · rcases h.lt_or_eq with hneg | hzero
      · exact Or.inl hneg
      · exact Or.inr (by simpa [slack, hzero] using positiveCut (base x))
    · exact Or.inr h

theorem smooth_slack {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) :
    ContDiff ℝ ∞ (slack cut) :=
  (hcut.comp smooth_base).sub ((smooth_coord 0).mul (smooth_coord 1))

theorem domain_open {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) : IsOpen (domain cut) :=
  (isOpen_lt (smooth_coord 0).continuous continuous_const).union
    (isOpen_lt continuous_const (smooth_slack hcut).continuous)

private def glue (x : Coordinates) : ℝ := expNegInvGlue (x 0)
private def discriminant (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : ℝ :=
  slack cut x ^ 2 + 4 * x 0 * glue x
private def radius (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : ℝ :=
  (slack cut x + Real.sqrt (discriminant cut x)) / 2

/-- A global chart for the subgraph in the null fibre, with identity fibres for `u ≤ 0`. -/
def encode (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : Coordinates :=
  fibre x (x 1 - glue x / radius cut x)

def decode (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : Coordinates :=
  fibre x (x 1 + glue x / slack cut x)

theorem encode_congr {cut cut' : (Fin 3 → ℝ) → ℝ} {x : Coordinates}
    (h : cut (base x) = cut' (base x)) : encode cut x = encode cut' x := by
  simp [encode, radius, discriminant, slack, h]

theorem encode_fixed {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : x 0 ≤ 0) : encode cut x = x := by
  simp [encode, glue, expNegInvGlue.zero_of_nonpos hx]

theorem decode_fixed {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : x 0 ≤ 0) : decode cut x = x := by
  simp [decode, glue, expNegInvGlue.zero_of_nonpos hx]

private theorem discriminant_pos {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : 0 < x 0) :
    0 < discriminant cut x := by
  unfold discriminant glue
  exact add_pos_of_nonneg_of_pos (sq_nonneg _) (by positivity [expNegInvGlue.pos_of_pos hx])

private theorem radius_quad {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : 0 < x 0) :
    radius cut x ^ 2 - slack cut x * radius cut x = x 0 * glue x := by
  have hs := Real.sq_sqrt (le_of_lt (discriminant_pos (cut := cut) hx))
  unfold radius
  rw [show discriminant cut x = slack cut x ^ 2 + 4 * x 0 * glue x from rfl] at hs ⊢
  nlinarith only [hs]

private theorem radius_pos {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : 0 < x 0) :
    0 < radius cut x := by
  have hs := Real.sq_sqrt (le_of_lt (discriminant_pos (cut := cut) hx))
  have hg := expNegInvGlue.pos_of_pos hx
  have hprod := mul_pos hx hg
  have hs' : Real.sqrt (discriminant cut x)^2 = slack cut x ^ 2 + 4 * x 0 * glue x := hs
  have hsqr : (slack cut x)^2 < Real.sqrt (discriminant cut x)^2 := by
    have hprod' : 0 < x 0 * glue x := hprod
    nlinarith only [hs', hprod']
  have habs : |slack cut x| < Real.sqrt (discriminant cut x) := by
    apply (sq_lt_sq₀ (abs_nonneg _) (Real.sqrt_nonneg _)).mp
    rwa [sq_abs]
  have hn : -slack cut x < Real.sqrt (discriminant cut x) := (neg_le_abs _).trans_lt habs
  unfold radius
  linarith only [hn]

private theorem slack_encode {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : 0 < x 0) :
    slack cut (encode cut x) = radius cut x := by
  change cut (base x) - x 0 * (x 1 - glue x / radius cut x) = radius cut x
  have hquad := radius_quad (cut := cut) hx
  unfold slack at hquad
  field_simp [(radius_pos (cut := cut) hx).ne']
  nlinarith only [hquad]

theorem encode_mem {cut : (Fin 3 → ℝ) → ℝ} (positiveCut : ∀ p, 0 < cut p) (x : Coordinates) :
    encode cut x ∈ domain cut := by
  apply (domain_mem positiveCut _).mpr
  by_cases hx : x 0 ≤ 0
  · exact Or.inl hx
  · exact Or.inr (by rw [slack_encode (lt_of_not_ge hx)]; exact radius_pos (lt_of_not_ge hx))

theorem decode_encode (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : decode cut (encode cut x) = x := by
  by_cases hx : x 0 ≤ 0
  · rw [encode_fixed hx, decode_fixed hx]
  · rw [decode, slack_encode (lt_of_not_ge hx)]
    simp [encode, glue]

private theorem radius_decode {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates}
    (hu : 0 < x 0) (hd : 0 < slack cut x) : radius cut (decode cut x) = slack cut x := by
  let d := slack cut x
  let k := x 0 * glue x / d
  have hk : 0 ≤ k := div_nonneg (mul_nonneg hu.le (expNegInvGlue.nonneg _)) hd.le
  have hd' : 0 < d := hd
  have hdk : d * k = x 0 * glue x := by
    dsimp [k, d]
    field_simp [hd.ne']
  have hsl : slack cut (decode cut x) = d - k := by
    change cut (base x) - x 0 * (x 1 + glue x / d) = cut (base x) - x 0 * x 1 - x 0 * glue x / d
    ring
  have hdisc : discriminant cut (decode cut x) = (d+k)^2 := by
    rw [discriminant, hsl]
    change (d-k)^2 + 4 * x 0 * glue x = (d+k)^2
    nlinarith only [hdk]
  rw [radius, hsl, hdisc, Real.sqrt_sq (add_nonneg hd'.le hk)]
  ring

theorem encode_decode {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : x ∈ domain cut) :
    encode cut (decode cut x) = x := by
  by_cases hu : x 0 ≤ 0
  · rw [decode_fixed hu, encode_fixed hu]
  · have hd : 0 < slack cut x := hx.resolve_left (fun h => hu h.le)
    rw [encode, radius_decode (lt_of_not_ge hu) hd]
    simp [decode, glue]

private theorem smooth_glue : ContDiff ℝ ∞ glue := expNegInvGlue.contDiff.comp (smooth_coord 0)

private theorem smooth_discriminant {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) :
    ContDiff ℝ ∞ (discriminant cut) :=
  ((smooth_slack hcut).pow 2).add ((contDiff_const.mul (smooth_coord 0)).mul smooth_glue)

theorem smooth_encode {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) (positiveCut : ∀ p, 0 < cut p) :
    ContDiff ℝ ∞ (encode cut) := by
  rw [contDiff_iff_contDiffAt]
  intro x
  by_cases hu : x 0 < 0
  · apply contDiffAt_id.congr_of_eventuallyEq
    have hnear : ∀ᶠ y : Coordinates in 𝓝 x, y 0 < 0 :=
      (continuous_apply 0).continuousAt.eventually_lt continuousAt_const hu
    exact hnear.mono (fun _ hy => encode_fixed hy.le)
  · have hrad : 0 < discriminant cut x := by
      rcases (le_of_not_gt hu).lt_or_eq with h | h
      · exact discriminant_pos h
      · simpa [discriminant, slack, ← h] using sq_pos_of_pos (positiveCut (base x))
    have happ : 0 < radius cut x := by
      rcases (le_of_not_gt hu).lt_or_eq with h | h
      · exact radius_pos h
      · have hs : 0 < slack cut x := by simpa [slack, ← h] using positiveCut (base x)
        exact div_pos (add_pos_of_pos_of_nonneg hs (Real.sqrt_nonneg _)) (by norm_num)
    have hRadius : ContDiffAt ℝ ∞ (radius cut) x :=
      ((smooth_slack hcut).contDiffAt.add ((smooth_discriminant hcut).contDiffAt.sqrt hrad.ne')).div
        contDiffAt_const (by norm_num)
    have hFibre := (smooth_coord 1).contDiffAt.sub (smooth_glue.contDiffAt.div hRadius happ.ne')
    exact smooth_fibre.contDiffAt.comp x (contDiffAt_id.prodMk hFibre)

theorem smooth_decode {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) :
    ContDiffOn ℝ ∞ (decode cut) (domain cut) := by
  intro x hx
  apply ContDiffAt.contDiffWithinAt
  rcases hx with hu | hs
  · apply contDiffAt_id.congr_of_eventuallyEq
    have hnear : ∀ᶠ y : Coordinates in 𝓝 x, y 0 < 0 :=
      (continuous_apply 0).continuousAt.eventually_lt continuousAt_const hu
    exact hnear.mono (fun _ hy => decode_fixed hy.le)
  · have hFibre := (smooth_coord 1).contDiffAt.add
      (smooth_glue.contDiffAt.div (smooth_slack hcut).contDiffAt hs.ne')
    exact smooth_fibre.contDiffAt.comp x (contDiffAt_id.prodMk hFibre)

def chart {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) (positiveCut : ∀ p, 0 < cut p) :
    OpenPartialHomeomorph Coordinates Coordinates where
  toFun := encode cut
  invFun := decode cut
  source := univ
  target := domain cut
  map_source' := fun {_} _ => encode_mem positiveCut _
  map_target' := fun {_} _ => mem_univ _
  left_inv' := fun {_} _ => decode_encode cut _
  right_inv' := fun {_} h => encode_decode h
  continuousOn_toFun := (smooth_encode hcut positiveCut).continuous.continuousOn
  continuousOn_invFun := (smooth_decode hcut).continuousOn
  open_source := isOpen_univ
  open_target := domain_open hcut

end PC42.Parabolic
