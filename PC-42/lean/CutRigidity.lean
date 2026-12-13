import PC42Interface
import Mathlib.Analysis.InnerProductSpace.EuclideanDist
import Mathlib.Tactic

/-!
# Translation rigidity from future-null support infima

The geometric part of the PC-42 cut argument only needs the following small fact.  If
every future null functional has infimum zero on each removed set, an affine map carrying
one removed set to another cannot have a nonzero translation, provided its Lorentz part
pulls a future null functional back to a positive multiple of another one.

`InfZero` is deliberately stated without `sInf`: it is the lower-bound-plus-approximation
form of “the infimum is zero”, and is easier to transport through an affine map.
-/

open Set

noncomputable section

namespace PC42
namespace CutRigidity

def InfZero (S : Set ℝ) : Prop :=
  (∀ y ∈ S, 0 ≤ y) ∧ ∀ ε : ℝ, 0 < ε → ∃ y ∈ S, y < ε

theorem infZero_affine_translation
    {S T : Set ℝ} {r c : ℝ} (hr : 0 < r)
    (hS : InfZero S) (hT : InfZero T)
    (hEq : T = (fun y : ℝ => r * y + c) '' S) :
    c = 0 := by
  have hc_nonneg : 0 ≤ c := by
    by_contra h
    have hc : c < 0 := lt_of_not_ge h
    let ε : ℝ := (-c) / (2 * r)
    have hε : 0 < ε := by
      dsimp [ε]
      exact div_pos (neg_pos.mpr hc) (mul_pos (by norm_num) hr)
    obtain ⟨y, hyS, hy⟩ := hS.2 ε hε
    have hyT : r * y + c ∈ T := by
      rw [hEq]
      exact ⟨y, hyS, rfl⟩
    have hmul : r * y < -c / 2 := by
      have hy' : y < (-c) / (2 * r) := by simpa [ε] using hy
      have hmul' := mul_lt_mul_of_pos_left hy' hr
      have hcancel : r * ((-c) / (2 * r)) = -c / 2 := by
        field_simp
      simpa [hcancel] using hmul'
    have hnonneg := hT.1 (r * y + c) hyT
    dsimp [ε] at hy
    linarith
  have hc_nonpos : c ≤ 0 := by
    by_contra h
    have hc : 0 < c := lt_of_not_ge h
    obtain ⟨z, hzT, hz⟩ := hT.2 (c / 2) (by positivity)
    rw [hEq] at hzT
    obtain ⟨y, hyS, rfl⟩ := hzT
    have hy_nonneg := hS.1 y hyS
    have hcy : c ≤ r * y + c := by
      nlinarith
    linarith
  exact le_antisymm hc_nonpos hc_nonneg

theorem image_nullForm_affine
    {V Λ : Type} [Add V] (forms : Λ → V → ℝ)
    {C C' : Set V} {L : V → V} {a : V}
    {ell mu : Λ} {r : ℝ}
    (hEq : C' = (fun p : V => L p + a) '' C)
    (hpull : ∀ p : V, forms ell (L p + a) = r * forms mu p + forms ell a) :
    forms ell '' C' = (fun y : ℝ => r * y + forms ell a) '' (forms mu '' C) := by
  rw [hEq]
  ext z
  constructor
  · rintro ⟨q, ⟨p, hp, rfl⟩, rfl⟩
    refine ⟨forms mu p, ⟨p, hp, rfl⟩, ?_⟩
    exact (hpull p).symm
  · rintro ⟨y, ⟨p, hp, rfl⟩, rfl⟩
    refine ⟨L p + a, ⟨p, hp, rfl⟩, ?_⟩
    exact hpull p

theorem translation_zero_of_null_infima
    {V Λ : Type} [AddCommGroup V] (forms : Λ → V → ℝ)
    {C C' : Set V} {L : V → V} {a : V}
    (hC : ∀ ell, InfZero (forms ell '' C))
    (hC' : ∀ ell, InfZero (forms ell '' C'))
    (hEq : C' = (fun p : V => L p + a) '' C)
    (hpull : ∀ ell, ∃ mu r, 0 < r ∧
      ∀ p : V, forms ell (L p + a) = r * forms mu p + forms ell a)
    (separates : (∀ ell, forms ell a = 0) → a = 0) :
    a = 0 := by
  apply separates
  intro ell
  obtain ⟨mu, r, hr, hpull'⟩ := hpull ell
  apply infZero_affine_translation hr (hC mu) (hC' ell)
  exact image_nullForm_affine forms hEq hpull'

end CutRigidity

/-!
## Concrete Minkowski support calculation

The following uses the standard spatial Euclidean norm.  The six axis directions are
enough to separate a translation, while the statements are phrased for every unit
future-null direction because that is exactly what an orthochronous Lorentz map acts on.
-/

namespace CutRigidity

abbrev Spatial := EuclideanSpace ℝ (Fin 3)
abbrev Event := ℝ × Spatial

def nullForm (ω : Spatial) (p : Event) : ℝ :=
  p.1 - inner ℝ ω p.2

def futureCone : Set Event :=
  {p | 0 < p.1 ∧ ‖p.2‖ < p.1}

def hyperboloid (M : ℝ) : Set Event :=
  {p | 0 < p.1 ∧ p.1 ^ 2 - ‖p.2‖ ^ 2 = M ^ 2}

def boostPoint (M : ℝ) (ω : Spatial) (n : ℕ) : Event :=
  let r : ℝ := n
  (M * (r + r⁻¹) / 2, (M * (r - r⁻¹) / 2) • ω)

theorem nullForm_nonneg_of_future
    {p : Event} (hp : p ∈ futureCone) {ω : Spatial} (hω : ‖ω‖ = 1) :
    0 ≤ nullForm ω p := by
  have hinner : inner ℝ ω p.2 ≤ ‖ω‖ * ‖p.2‖ := real_inner_le_norm ω p.2
  have hinner' : inner ℝ ω p.2 ≤ ‖p.2‖ := by simpa [hω] using hinner
  have hlt : inner ℝ ω p.2 < p.1 := lt_of_le_of_lt hinner' hp.2
  dsimp [nullForm]
  linarith

theorem boostPoint_mem_hyperboloid
    {M : ℝ} (hM : 0 < M) {ω : Spatial} (hω : ‖ω‖ = 1)
    {n : ℕ} (hn : 0 < n) :
    boostPoint M ω n ∈ hyperboloid M := by
  let r : ℝ := n
  have hr : 0 < r := by
    dsimp [r]
    exact_mod_cast hn
  have hr0 : r ≠ 0 := ne_of_gt hr
  dsimp [boostPoint, hyperboloid]
  constructor
  · have hinv : 0 < r⁻¹ := inv_pos.mpr hr
    positivity
  · rw [norm_smul, hω, mul_one, Real.norm_eq_abs, sq_abs]
    field_simp [hr0]
    ring

theorem nullForm_boostPoint
    {M : ℝ} {ω : Spatial} (hω : ‖ω‖ = 1) {n : ℕ} (hn : 0 < n) :
    nullForm ω (boostPoint M ω n) = M / (n : ℝ) := by
  let r : ℝ := n
  have hr : (n : ℝ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hn)
  dsimp [nullForm, boostPoint]
  rw [real_inner_smul_right, real_inner_self_eq_norm_sq, hω]
  field_simp [hr]
  ring

theorem infZero_nullForm_of_future_cut
    {M : ℝ} (hM : 0 < M) {C : Set Event}
    (hCfuture : C ⊆ futureCone)
    (hChyper : hyperboloid M ⊆ C)
    {ω : Spatial} (hω : ‖ω‖ = 1) :
    InfZero (nullForm ω '' C) := by
  constructor
  · intro y hy
    obtain ⟨p, hp, rfl⟩ := hy
    exact nullForm_nonneg_of_future (hCfuture hp) hω
  · intro ε hε
    obtain ⟨n, hn⟩ := exists_nat_gt (M / ε)
    have hn0 : 0 < (n : ℝ) := by
      have hratio : 0 < M / ε := div_pos hM hε
      exact lt_trans hratio hn
    have hnNat : 0 < n := by exact_mod_cast hn0
    have hpH : boostPoint M ω n ∈ hyperboloid M :=
      boostPoint_mem_hyperboloid hM hω hnNat
    have hpC : boostPoint M ω n ∈ C := hChyper hpH
    refine ⟨nullForm ω (boostPoint M ω n), ⟨_, hpC, rfl⟩, ?_⟩
    rw [nullForm_boostPoint hω hnNat]
    apply (div_lt_iff₀ hn0).2
    have hmul : M < ε * (n : ℝ) := by
      have := (div_lt_iff₀ hε).mp hn
      simpa [mul_comm] using this
    exact hmul

abbrev UnitDirection := {ω : Spatial // ‖ω‖ = 1}

def unitNullForm (ω : UnitDirection) (p : Event) : ℝ :=
  nullForm ω.1 p

def axisDirection (q : Fin 3 × Bool) : Spatial :=
  if q.2 then EuclideanSpace.single q.1 1 else -EuclideanSpace.single q.1 1

theorem axisDirection_norm (q : Fin 3 × Bool) : ‖axisDirection q‖ = 1 := by
  unfold axisDirection
  split
  · rw [EuclideanSpace.norm_eq]
    simp
  · rw [norm_neg, EuclideanSpace.norm_eq]
    simp

theorem unitForms_separate {a : Event}
    (h : ∀ ω : UnitDirection, unitNullForm ω a = 0) :
    a = 0 := by
  have hplus (i : Fin 3) :
      a.1 - a.2 i = 0 := by
    have hi : unitNullForm
        ⟨EuclideanSpace.single i 1, by
          rw [EuclideanSpace.norm_eq]
          simp⟩ a = 0 := h _
    simpa [unitNullForm, nullForm, EuclideanSpace.inner_single_left] using hi
  have hminus (i : Fin 3) :
      a.1 + a.2 i = 0 := by
    have hi : unitNullForm
        ⟨-EuclideanSpace.single i 1, by
          rw [norm_neg, EuclideanSpace.norm_eq]
          simp⟩ a = 0 := h _
    simpa [unitNullForm, nullForm, inner_neg_left, EuclideanSpace.inner_single_left] using hi
  have ht : a.1 = 0 := by
    nlinarith [hplus 0, hminus 0]
  apply Prod.ext
  · exact ht
  · ext i
    change a.2.ofLp i = 0
    nlinarith [hplus i, hminus i]

theorem unitNullForm_infZero_of_future_cut
    {M : ℝ} (hM : 0 < M) {C : Set Event}
    (hCfuture : C ⊆ futureCone)
    (hChyper : hyperboloid M ⊆ C) :
    ∀ ω : UnitDirection, InfZero (unitNullForm ω '' C) := by
  intro ω
  exact infZero_nullForm_of_future_cut hM hCfuture hChyper ω.property

theorem origin_zero_of_future_null_rigidity
    {M : ℝ} (hM : 0 < M) {C C' : Set Event}
    (hCfuture : C ⊆ futureCone) (hChyper : hyperboloid M ⊆ C)
    (hC'future : C' ⊆ futureCone) (hC'hyper : hyperboloid M ⊆ C')
    {L : Event → Event} {a : Event}
    (hEq : C' = (fun p : Event => L p + a) '' C)
    (hpull : ∀ ω : UnitDirection, ∃ μ r, 0 < r ∧
      ∀ p : Event,
        unitNullForm ω (L p + a) = r * unitNullForm μ p + unitNullForm ω a) :
    a = 0 := by
  apply translation_zero_of_null_infima unitNullForm
    (unitNullForm_infZero_of_future_cut hM hCfuture hChyper)
    (unitNullForm_infZero_of_future_cut hM hC'future hC'hyper)
    hEq hpull
  exact unitForms_separate

def minkowskiB (p q : Event) : ℝ :=
  p.1 * q.1 - inner ℝ p.2 q.2

def causalFuture : Set Event :=
  {p | 0 ≤ p.1 ∧ ‖p.2‖ ≤ p.1}

theorem nullVector_causal (ω : UnitDirection) :
    (1, ω.1) ∈ causalFuture := by
  constructor
  · norm_num
  · simp [ω.property]

theorem nullVector_isNull (ω : UnitDirection) :
    minkowskiB (1, ω.1) (1, ω.1) = 0 := by
  dsimp [minkowskiB]
  rw [real_inner_self_eq_norm_sq, ω.property]
  norm_num

theorem nullForm_eq_minkowskiB (ω : Spatial) (p : Event) :
    nullForm ω p = minkowskiB (1, ω) p := by
  simp [nullForm, minkowskiB]

theorem lorentz_null_pullback
    (L : Event ≃ₗ[ℝ] Event)
    (preserves : ∀ p q, minkowskiB (L p) (L q) = minkowskiB p q)
    (future_iff : ∀ p, L p ∈ causalFuture ↔ p ∈ causalFuture)
    (ω : UnitDirection) :
    ∃ μ : UnitDirection, ∃ r : ℝ, 0 < r ∧
      ∀ p : Event, unitNullForm ω (L p) = r * unitNullForm μ p := by
  let n : Event := (1, ω.1)
  let q : Event := L.symm n
  have hLq : L q = n := by
    dsimp [q]
    simp
  have hnFuture : n ∈ causalFuture := nullVector_causal ω
  have hqFuture : q ∈ causalFuture := by
    apply (future_iff q).mp
    simpa [hLq] using hnFuture
  have hqNull : minkowskiB q q = 0 := by
    rw [← preserves q q, hLq]
    exact nullVector_isNull ω
  have hqNorm : ‖q.2‖ = q.1 := by
    have hqt : 0 ≤ q.1 := hqFuture.1
    have hqx : 0 ≤ ‖q.2‖ := norm_nonneg _
    dsimp [minkowskiB] at hqNull
    rw [real_inner_self_eq_norm_sq] at hqNull
    nlinarith
  have hqTime : 0 < q.1 := by
    have hqne : q ≠ 0 := by
      intro hzero
      have hnzero : n ≠ 0 := by
        intro hnzero
        have : (1 : ℝ) = 0 := by simpa [n] using congrArg Prod.fst hnzero
        norm_num at this
      apply hnzero
      rw [← hLq, hzero]
      simp
    by_contra hnot
    have hzero : q.1 = 0 := le_antisymm (le_of_not_gt hnot) hqFuture.1
    have hqzero : q = 0 := by
      apply Prod.ext
      · change q.1 = 0
        exact hzero
      · exact norm_eq_zero.mp (by simpa [hzero] using hqNorm)
    exact hqne hqzero
  let r : ℝ := q.1
  let μ : UnitDirection :=
    ⟨(r⁻¹) • q.2, by
      have hr : 0 < r := by dsimp [r]; exact hqTime
      rw [norm_smul, hqNorm, norm_inv, Real.norm_eq_abs, abs_of_pos hr]
      dsimp [r]
      field_simp [ne_of_gt hqTime]⟩
  refine ⟨μ, r, hqTime, ?_⟩
  intro p
  have hB : minkowskiB n (L p) = minkowskiB q p := by
    rw [← hLq]
    exact preserves q p
  have hqform : minkowskiB q p = r * unitNullForm μ p := by
    dsimp [minkowskiB, r, μ, unitNullForm, nullForm]
    rw [real_inner_smul_left]
    field_simp [ne_of_gt hqTime]
  change nullForm ω.1 (L p) = r * unitNullForm μ p
  calc
    nullForm ω.1 (L p) = minkowskiB (1, ω.1) (L p) := nullForm_eq_minkowskiB _ _
    _ = minkowskiB n (L p) := by rfl
    _ = minkowskiB q p := hB
    _ = r * unitNullForm μ p := hqform

theorem unitNullForm_add (ω : UnitDirection) (p a : Event) :
    unitNullForm ω (p + a) = unitNullForm ω p + unitNullForm ω a := by
  simp [unitNullForm, nullForm, inner_add_right]
  ring

theorem origin_zero_of_orthochronous_lorentz
    {M : ℝ} (hM : 0 < M) {C C' : Set Event}
    (hCfuture : C ⊆ futureCone) (hChyper : hyperboloid M ⊆ C)
    (hC'future : C' ⊆ futureCone) (hC'hyper : hyperboloid M ⊆ C')
    (L : Event ≃ₗ[ℝ] Event)
    (preserves : ∀ p q, minkowskiB (L p) (L q) = minkowskiB p q)
    (future_iff : ∀ p, L p ∈ causalFuture ↔ p ∈ causalFuture)
    {a : Event}
    (hEq : C' = (fun p : Event => L p + a) '' C) :
    a = 0 := by
  apply origin_zero_of_future_null_rigidity hM hCfuture hChyper hC'future hC'hyper hEq
  intro ω
  obtain ⟨μ, r, hr, hpull⟩ := lorentz_null_pullback L preserves future_iff ω
  refine ⟨μ, r, hr, ?_⟩
  intro p
  rw [unitNullForm_add]
  exact congrArg (fun z : ℝ => z + unitNullForm ω a) (hpull p)

end CutRigidity
end PC42
