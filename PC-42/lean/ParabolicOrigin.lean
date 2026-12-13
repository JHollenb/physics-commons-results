import ParabolicBoundary
import CutRigidity

open PC000042 Set Filter
open scoped Topology ContDiff

noncomputable section
namespace PC42.Parabolic

open PC42.CutRigidity

/-! A coordinate-level bridge to the `(time, space)` product used by `CutRigidity`. -/

def cartToEvent : Coordinates ≃ₗ[ℝ] Event where
  toFun x := (x 0, WithLp.toLp 2 (fun i : Fin 3 => x i.succ))
  invFun p := ![p.1, p.2.ofLp 0, p.2.ofLp 1, p.2.ofLp 2]
  left_inv x := by
    funext i
    fin_cases i <;> rfl
  right_inv p := by
    apply Prod.ext
    · rfl
    · ext i
      fin_cases i <;> rfl
  map_add' x y := by
    apply Prod.ext
    · rfl
    · ext i
      rfl
  map_smul' c x := by
    apply Prod.ext
    · rfl
    · ext i
      rfl

def eventLorentz (L : Coordinates ≃ₗ[ℝ] Coordinates) : Event ≃ₗ[ℝ] Event :=
  (cartToEvent.symm.trans L).trans cartToEvent

@[simp] theorem eventLorentz_apply (L : Coordinates ≃ₗ[ℝ] Coordinates) (x : Coordinates) :
    eventLorentz L (cartToEvent x) = cartToEvent (L x) := by
  simp [eventLorentz]

@[simp] theorem cartToEvent_zero : cartToEvent (0 : Coordinates) = (0 : Event) := by
  ext <;> simp [cartToEvent]

@[simp] theorem cartToEvent_add (x y : Coordinates) :
    cartToEvent (x + y) = cartToEvent x + cartToEvent y := by
  ext <;> simp [cartToEvent]

@[simp] theorem cartToEvent_smul (c : ℝ) (x : Coordinates) :
    cartToEvent (c • x) = c • cartToEvent x := by
  ext <;> simp [cartToEvent]

theorem event_minkowski_quadratic (x : Coordinates) :
    minkowskiB (cartToEvent x) (cartToEvent x) = quadratic x := by
  simp [minkowskiB, cartToEvent, quadratic, EuclideanSpace.real_norm_sq_eq,
    Fin.sum_univ_succ]
  ring

theorem event_minkowski_symm (p q : Event) :
    minkowskiB p q = minkowskiB q p := by
  simp only [minkowskiB, real_inner_comm]
  ring

def cartB (x y : Coordinates) : ℝ := minkowskiB (cartToEvent x) (cartToEvent y)

theorem cartB_symm (x y : Coordinates) : cartB x y = cartB y x := by
  exact event_minkowski_symm _ _

theorem cartB_polarization (x y : Coordinates) :
    cartB x y = (quadratic (x + y) - quadratic x - quadratic y) / 2 := by
  have hsum := event_minkowski_quadratic (x + y)
  rw [cartToEvent_add] at hsum
  have hexpand :
      minkowskiB (cartToEvent x + cartToEvent y) (cartToEvent x + cartToEvent y) =
        minkowskiB (cartToEvent x) (cartToEvent x) +
          minkowskiB (cartToEvent x) (cartToEvent y) +
          minkowskiB (cartToEvent y) (cartToEvent x) +
          minkowskiB (cartToEvent y) (cartToEvent y) := by
    simp only [minkowskiB, Prod.fst_add, Prod.snd_add, inner_add_left, inner_add_right]
    ring
  rw [hexpand, event_minkowski_quadratic x, event_minkowski_quadratic y] at hsum
  dsimp [cartB]
  rw [event_minkowski_symm (cartToEvent y) (cartToEvent x)] at hsum
  linarith

theorem cartSpatial_norm_sq (x : Coordinates) :
    ‖(cartToEvent x).2‖ ^ 2 = x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 := by
  simp [cartToEvent, EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_succ]
  ring

theorem removed_event_future (a : Labels) :
    cartToEvent '' removed a ⊆ futureCone := by
  rintro p ⟨q, hq, rfl⟩
  have ht : 0 < q 0 := removed_time_positive hq
  have hquad : 1 ≤ quadratic q := removed_tau_lower hq
  have hquad' : 1 ≤ (cartToEvent q).1 ^ 2 - ‖(cartToEvent q).2‖ ^ 2 := by
    rw [← event_minkowski_quadratic q] at hquad
    have hquad'' : 1 ≤ (cartToEvent q).1 * (cartToEvent q).1 -
        ‖(cartToEvent q).2‖ ^ 2 := by
      simpa only [minkowskiB, real_inner_self_eq_norm_sq] using hquad
    nlinarith only [hquad'']
  have hnorm : 0 ≤ ‖(cartToEvent q).2‖ := norm_nonneg _
  change 0 < q 0 ∧ ‖(cartToEvent q).2‖ < q 0
  constructor
  · exact ht
  · have hsq : ‖(cartToEvent q).2‖ ^ 2 < (q 0) ^ 2 := by
      change ‖(cartToEvent q).2‖ ^ 2 < (cartToEvent q).1 ^ 2
      nlinarith only [hquad']
    nlinarith only [hsq, hnorm, ht]

theorem hyperboloid_two_event_removed (a : Labels) :
    hyperboloid 2 ⊆ cartToEvent '' removed a := by
  intro p hp
  change 0 < p.1 ∧ p.1 ^ 2 - ‖p.2‖ ^ 2 = (2 : ℝ) ^ 2 at hp
  let q : Coordinates := cartToEvent.symm p
  have hcart : cartToEvent q = p := by
    simp [q]
  have ht : 0 < q 0 := by
    simpa [cartToEvent, q] using hp.1
  have hquad : quadratic q = 4 := by
    rw [← event_minkowski_quadratic q]
    have hform : minkowskiB p p = (2 : ℝ) ^ 2 := by
      simp only [minkowskiB, real_inner_self_eq_norm_sq]
      nlinarith only [hp.2]
    rw [hcart]
    have hform' : p.1 * p.1 - ‖p.2‖ ^ 2 = 4 := by
      norm_num at hform
      simpa only [minkowskiB, real_inner_self_eq_norm_sq] using hform
    simpa only [minkowskiB, real_inner_self_eq_norm_sq] using hform'
  refine ⟨q, deep_future_removed a ht (by nlinarith only [hquad]), hcart⟩

theorem eventLorentz_preserves
    (L : Coordinates ≃ₗ[ℝ] Coordinates)
    (hquad : ∀ x, quadratic (L x) = quadratic x) :
    ∀ p q : Event,
      minkowskiB (eventLorentz L p) (eventLorentz L q) = minkowskiB p q := by
  intro p q
  obtain ⟨x, rfl⟩ := cartToEvent.surjective p
  obtain ⟨y, rfl⟩ := cartToEvent.surjective q
  rw [eventLorentz_apply, eventLorentz_apply]
  change cartB (L x) (L y) = cartB x y
  rw [cartB_polarization, cartB_polarization]
  rw [← L.map_add]
  rw [hquad, hquad, hquad]

theorem event_affine_image
    (L : Coordinates ≃ₗ[ℝ] Coordinates) (c : Coordinates) (S : Set Coordinates) :
    cartToEvent '' ((fun x => L x + c) '' S) =
      (fun p : Event => eventLorentz L p + cartToEvent c) '' (cartToEvent '' S) := by
  ext y
  constructor
  · rintro ⟨z, ⟨x, hx, rfl⟩, rfl⟩
    refine ⟨cartToEvent x, ⟨x, hx, rfl⟩, ?_⟩
    change eventLorentz L (cartToEvent x) + cartToEvent c = cartToEvent (L x + c)
    rw [eventLorentz_apply, cartToEvent_add]
  · rintro ⟨p, ⟨x, hx, rfl⟩, rfl⟩
    refine ⟨L x + c, ⟨x, hx, rfl⟩, ?_⟩
    change cartToEvent (L x + c) = eventLorentz L (cartToEvent x) + cartToEvent c
    rw [eventLorentz_apply, cartToEvent_add]

def baseEvent : Event := (2, 0)

theorem causal_quad_nonneg {p : Event} (hp : p ∈ causalFuture) :
    0 ≤ minkowskiB p p := by
  change 0 ≤ p.1 * p.1 - inner ℝ p.2 p.2
  rw [real_inner_self_eq_norm_sq]
  nlinarith only [hp.1, hp.2, norm_nonneg p.2]

theorem base_ray_time {p : Event} (hp : p ∈ causalFuture) (n : ℕ) :
    0 < (baseEvent + (n : ℝ) • p).1 := by
  simp [baseEvent]
  nlinarith only [hp.1]

theorem base_ray_quad {p : Event} (hp : p ∈ causalFuture) (n : ℕ) :
    2 ≤ minkowskiB (baseEvent + (n : ℝ) • p) (baseEvent + (n : ℝ) • p) := by
  have hq := causal_quad_nonneg hp
  have hq' : 0 ≤ p.1 ^ 2 - ‖p.2‖ ^ 2 := by
    have hq'' := hq
    simp only [minkowskiB, real_inner_self_eq_norm_sq] at hq''
    nlinarith only [hq'']
  have hn : 0 ≤ (n : ℝ) := Nat.cast_nonneg n
  simp only [baseEvent, minkowskiB, Prod.fst_add, Prod.snd_add, zero_add,
    real_inner_self_eq_norm_sq]
  change 2 ≤ (2 + (n : ℝ) * p.1) * (2 + (n : ℝ) * p.1) -
    ‖(n : ℝ) • p.2‖ ^ 2
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hn]
  nlinarith only [hq', hn, hp.1, sq_nonneg (n : ℝ)]

theorem time_slope_nonneg {e d : ℝ}
    (h : ∀ n : ℕ, 0 < e + (n : ℝ) * d) : 0 ≤ d := by
  by_contra! hd
  obtain ⟨n, hn⟩ := exists_nat_gt (e / (-d))
  have hmul := (div_lt_iff₀ (neg_pos.mpr hd)).mp hn
  linarith only [h n, hmul]

end PC42.Parabolic
