import ParabolicDomain
import ParabolicMarkers

open PC000042 Set Filter
open scoped Topology ContDiff

noncomputable section
namespace PC42.Parabolic

def quadratic (x : Coordinates) : ℝ := x 0 ^ 2 - x 1 ^ 2 - x 2 ^ 2 - x 3 ^ 2
def removed (a : Labels) : Set Coordinates := (ambientDomain a)ᶜ
def front (a : Labels) : Set Coordinates := frontier (ambientDomain a)
def positiveU : Set ProfilePoint := {p | 0 < p 0}

theorem quadratic_standard (x : Coordinates) :
    quadratic (standard x) = x 0 * x 1 - x 2 ^ 2 - x 3 ^ 2 := by
  unfold quadratic standard
  simp
  ring

theorem quadratic_null (x : Coordinates) :
    quadratic x = nullCoords x 0 * nullCoords x 1 - nullCoords x 2 ^ 2 - nullCoords x 3 ^ 2 := by
  simpa using quadratic_standard (nullCoords x)

theorem removed_test (a : Labels) (q : Coordinates) : q ∈ removed a ↔
    0 < nullCoords q 0 ∧ slack (labelCut a) (nullCoords q) ≤ 0 := by
  change nullCoords q ∉ domain (labelCut a) ↔ _
  rw [domain_mem (cut_positive a)]
  push Not
  tauto

theorem removed_tau_lower {a : Labels} {q : Coordinates} (hq : q ∈ removed a) : 1 ≤ quadratic q := by
  have hs := ((removed_test a q).mp hq).2
  have hb := cut_lower a (base (nullCoords q))
  rw [quadratic_null]
  change labelCut a (base (nullCoords q)) - nullCoords q 0 * nullCoords q 1 ≤ 0 at hs
  change 1 + nullCoords q 2 ^ 2 + nullCoords q 3 ^ 2 ≤ labelCut a (base (nullCoords q)) at hb
  linarith only [hs, hb]

theorem removed_time_positive {a : Labels} {q : Coordinates} (hq : q ∈ removed a) : 0 < q 0 := by
  have hu := ((removed_test a q).mp hq).1
  have hquad := removed_tau_lower hq
  rw [quadratic_null] at hquad
  have hp : 0 < nullCoords q 0 * nullCoords q 1 := by
    nlinarith only [hquad, sq_nonneg (nullCoords q 2), sq_nonneg (nullCoords q 3)]
  have hv : 0 < nullCoords q 1 := pos_of_mul_pos_right hp hu.le
  change 0 < q 0 - q 1 at hu
  change 0 < q 0 + q 1 at hv
  linarith only [hu,hv]

theorem deep_future_removed (a : Labels) {q : Coordinates} (ht : 0 < q 0) (hquad : 2 ≤ quadratic q) :
    q ∈ removed a := by
  apply (removed_test a q).mpr
  have hu : 0 < nullCoords q 0 := by
    by_contra! h
    change q 0 - q 1 ≤ 0 at h
    have hx1 : 0 < q 1 := by linarith only [ht,h]
    have hs : (q 0)^2 ≤ (q 1)^2 := (sq_le_sq₀ ht.le hx1.le).mpr (by linarith only [h])
    unfold quadratic at hquad
    nlinarith only [hs, hquad, sq_nonneg (q 2), sq_nonneg (q 3)]
  have hcut := cut_upper a (base (nullCoords q))
  rw [quadratic_null] at hquad
  change labelCut a (base (nullCoords q)) ≤ 2 + nullCoords q 2^2 + nullCoords q 3^2 at hcut
  exact ⟨hu, by unfold slack; linarith only [hcut,hquad]⟩

private theorem nullFront_test {cut : ProfilePoint → ℝ} (hc : ContDiff ℝ ∞ cut) (hp : ∀ x, 0 < cut x)
    (q : Coordinates) : q ∈ frontier (domain cut) ↔ 0 < q 0 ∧ slack cut q = 0 := by
  rw [(domain_open hc).frontier_eq]
  constructor
  · rintro ⟨hclosure, hout⟩
    rw [domain_mem hp] at hout
    push Not at hout
    refine ⟨hout.1, le_antisymm hout.2 ?_⟩
    by_contra! hneg
    have hnear : ∀ᶠ x : Coordinates in 𝓝 q, 0 < x 0 ∧ slack cut x < 0 :=
      (continuousAt_const.eventually_lt (continuous_apply 0).continuousAt hout.1).and
        ((smooth_slack hc).continuous.continuousAt.eventually_lt continuousAt_const hneg)
    obtain ⟨x, ⟨hx0,hxsl⟩, hx⟩ := mem_closure_iff_nhds.mp hclosure _ hnear
    rcases (domain_mem hp x).mp hx with h | h
    · exact hx0.not_ge h
    · exact hxsl.not_gt h
  · rintro ⟨hu,hzero⟩
    refine ⟨?_, ?_⟩
    · rw [mem_closure_iff_nhds]
      intro V hV
      let move (t : ℝ) := fibre q (q 1 - t)
      have hcMove : Continuous move := by
        have hpair : Continuous (fun t : ℝ => (q,q 1-t)) := continuous_const.prodMk
          (continuous_const.sub continuous_id)
        exact smooth_fibre.continuous.comp hpair
      have hLimit : Tendsto move (𝓝[>] (0 : ℝ)) (𝓝 q) := by
        simpa [move] using (hcMove.continuousAt (x := 0)).tendsto.mono_left
          (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
      have hV' := hLimit.eventually hV
      have hpos : ∀ᶠ t : ℝ in 𝓝[>] (0 : ℝ), 0 < t := self_mem_nhdsWithin
      obtain ⟨t,htV,ht⟩ := (hV'.and hpos).exists
      refine ⟨move t, htV, Or.inr ?_⟩
      change 0 < cut (base q) - q 0 * (q 1-t)
      have hpos := mul_pos hu ht
      unfold slack at hzero
      nlinarith only [hzero, hpos]
    · rw [domain_mem hp]
      exact fun h => h.elim hu.not_ge (by simp [hzero])

def nullHomeomorph : Coordinates ≃ₜ Coordinates where
  toFun := nullCoords
  invFun := standard
  left_inv := standard_null
  right_inv := null_standard
  continuous_toFun := null_smooth.continuous
  continuous_invFun := standard_smooth.continuous

theorem front_test (a : Labels) (q : Coordinates) : q ∈ front a ↔
    0 < nullCoords q 0 ∧ slack (labelCut a) (nullCoords q) = 0 := by
  have e : front a = nullHomeomorph ⁻¹' frontier (domain (labelCut a)) :=
    (nullHomeomorph.isOpenMap.preimage_frontier_eq_frontier_preimage null_smooth.continuous _).symm
  rw [e]
  exact nullFront_test (labelCut_smooth a) (cut_positive a) _

def boundaryPoint (a : Labels) (p : ProfilePoint) : Coordinates :=
  standard ![p 0, labelCut a ![p 0, p 0 * p 1, p 2] / p 0, p 0 * p 1, p 2]

def boundaryParam (q : Coordinates) : ProfilePoint := reducedPoint (base (nullCoords q))

@[simp] theorem null_boundaryPoint (a : Labels) (p : ProfilePoint) :
    nullCoords (boundaryPoint a p) = ![p 0, labelCut a ![p 0, p 0 * p 1, p 2] / p 0, p 0 * p 1, p 2] :=
  null_standard _

@[simp] theorem boundaryParam_point {a : Labels} {p : ProfilePoint} (hp : p ∈ positiveU) :
    boundaryParam (boundaryPoint a p) = p := by
  change 0 < p 0 at hp
  unfold boundaryParam
  rw [null_boundaryPoint]
  funext j; fin_cases j <;> simp [reducedPoint, base, hp.ne']

theorem boundaryPoint_param {a : Labels} {q : Coordinates} (hq : q ∈ front a) :
    boundaryPoint a (boundaryParam q) = q := by
  obtain ⟨hu,hs⟩ := (front_test a q).mp hq
  let x := nullCoords q
  have hk : x 0 * (x 2 / x 0) = x 2 := by
    field_simp [(show x 0 ≠ 0 from hu.ne')]
  have hEq : labelCut a (base x) / x 0 = x 1 := by
    change labelCut a (base x) - x 0 * x 1 = 0 at hs
    apply (div_eq_iff hu.ne').mpr
    linarith only [hs, mul_comm (x 0) (x 1)]
  unfold boundaryPoint boundaryParam
  change standard ![x 0, labelCut a ![x 0,x 0*(x 2/x 0),x 3]/x 0,x 0*(x 2/x 0),x 3] = q
  rw [hk, show (![x 0,x 2,x 3] : ProfilePoint) = base x from rfl, hEq]
  convert standard_null q using 1
  funext i; fin_cases i <;> rfl

theorem boundaryPoint_mem {a : Labels} {p : ProfilePoint} (hp : p ∈ positiveU) :
    boundaryPoint a p ∈ front a := by
  change 0 < p 0 at hp
  rw [front_test, null_boundaryPoint]
  refine ⟨hp, ?_⟩
  change labelCut a ![p 0,p 0*p 1,p 2] - p 0 * (labelCut a ![p 0,p 0*p 1,p 2] / p 0) = 0
  field_simp [hp.ne']
  ring

theorem boundaryParam_mem {a : Labels} {q : Coordinates} (hq : q ∈ front a) :
    boundaryParam q ∈ positiveU := (front_test a q).mp hq |>.1

theorem boundary_quad {a : Labels} {p : ProfilePoint} (hp : p ∈ positiveU) :
    quadratic (boundaryPoint a p) = 1 + amplitude * profile a p := by
  have hfront := boundaryPoint_mem (a := a) hp
  have hzero := (front_test a _).mp hfront |>.2
  let x := nullCoords (boundaryPoint a p)
  change labelCut a (base x) - x 0 * x 1 = 0 at hzero
  have hprofile : reducedPoint (base x) = p := boundaryParam_point hp
  have hcut : labelCut a (base x) = 1 + x 2 ^ 2 + x 3 ^ 2 + amplitude * profile a p := by
    unfold labelCut
    rw [hprofile]
    rfl
  rw [quadratic_null]
  change x 0 * x 1 - x 2^2 - x 3^2 = _
  linarith only [hzero,hcut]

private theorem continuous_boundaryPoint (a : Labels) : ContinuousOn (boundaryPoint a) positiveU := by
  intro p hp
  have h0 : (p 0) ≠ 0 := (show 0 < p 0 from hp).ne'
  apply standard_smooth.continuous.continuousAt.comp_continuousWithinAt
  apply ContinuousAt.continuousWithinAt
  apply continuousAt_pi.mpr; intro i
  have hbase : ContinuousAt (fun q : ProfilePoint => (![q 0,q 0*q 1,q 2] : ProfilePoint)) p := by
    apply continuousAt_pi.mpr; intro j
    fin_cases j
    · exact (continuous_apply 0).continuousAt
    · exact (continuous_apply 0).continuousAt.mul (continuous_apply 1).continuousAt
    · exact (continuous_apply 2).continuousAt
  fin_cases i
  · exact (continuous_apply 0).continuousAt
  · exact ((labelCut_smooth a).continuous.continuousAt.comp hbase).div
      (continuous_apply 0).continuousAt h0
  · exact (continuous_apply 0).continuousAt.mul (continuous_apply 1).continuousAt
  · exact (continuous_apply 2).continuousAt

private theorem continuous_boundaryParam (a : Labels) : ContinuousOn boundaryParam (front a) := by
  intro q hq
  apply ContinuousAt.continuousWithinAt
  have hu : nullCoords q 0 ≠ 0 := (((front_test a q).mp hq).1).ne'
  have hbase : ContinuousAt (base ∘ nullCoords) q :=
    smooth_base.continuous.continuousAt.comp null_smooth.continuous.continuousAt
  exact (reducedPoint_smoothAt hu).continuousAt.comp hbase

set_option maxHeartbeats 900000 in
theorem localMax_boundaryPoint {a : Labels} {p : ProfilePoint} (hp : p ∈ positiveU) :
    IsLocalMaxOn quadratic (front a) (boundaryPoint a p) ↔ IsLocalMax (profile a) p := by
  have hpos : 0 < amplitude := by norm_num [amplitude]
  have hpfront := boundaryPoint_mem (a := a) hp
  constructor
  · intro hmax
    have hlocal := hmax.comp_continuousOn (fun _ hx => boundaryPoint_mem hx)
      (continuous_boundaryPoint a) hp
    have hU : positiveU ∈ 𝓝 p := (isOpen_lt continuous_const (continuous_apply 0)).mem_nhds hp
    have hh := hlocal.isLocalMax hU
    filter_upwards [hh,hU] with q hl hq
    change quadratic (boundaryPoint a q) ≤ quadratic (boundaryPoint a p) at hl
    rw [boundary_quad hq, boundary_quad hp] at hl
    exact le_of_mul_le_mul_left (le_of_add_le_add_left hl) hpos
  · intro hmax
    have hmax' : IsLocalMax (profile a) (boundaryParam (boundaryPoint a p)) := by
      simpa only [boundaryParam_point hp] using hmax
    have hlocal : IsLocalMaxOn (profile a ∘ boundaryParam) (front a) (boundaryPoint a p) :=
      hmax'.comp_continuousOn (continuous_boundaryParam a) hpfront
    have hs : ∀ᶠ q in 𝓝[front a] (boundaryPoint a p), q ∈ front a := self_mem_nhdsWithin
    filter_upwards [hlocal,hs] with q hq hfront
    change profile a (boundaryParam q) ≤ profile a (boundaryParam (boundaryPoint a p)) at hq
    rw [boundaryParam_point hp] at hq
    rw [← boundaryPoint_param hfront, boundary_quad (boundaryParam_mem hfront), boundary_quad hp]
    exact add_le_add_right (mul_le_mul_of_nonneg_left hq hpos.le) 1

end PC42.Parabolic
