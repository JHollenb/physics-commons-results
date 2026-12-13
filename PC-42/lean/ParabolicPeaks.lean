import ParabolicBoundary

open PC000042 Set Filter
open scoped Topology

noncomputable section
namespace PC42.Parabolic

def marked (a : Labels) (n : ℤ) (i : Kind) : Coordinates := boundaryPoint a (marker n i)

theorem marker_pos (n : ℤ) (i : Kind) : marker n i ∈ positiveU := by
  change 0 < marker n i 0
  fin_cases i <;> norm_num [marker, shiftPoint, centre]

theorem marked_quad (a : Labels) (n : ℤ) (i : Kind) :
    quadratic (marked a n i) = 1 + amplitude * height a n i := by
  rw [marked, boundary_quad (marker_pos n i), profile_at_marker]

def Peak (a : Labels) (q : Coordinates) : Prop :=
  q ∈ front a ∧ IsLocalMaxOn quadratic (front a) q ∧ 1 < quadratic q

theorem marked_peak (a : Labels) (n : ℤ) (i : Kind) : Peak a (marked a n i) := by
  refine ⟨boundaryPoint_mem (marker_pos n i),
    (localMax_boundaryPoint (marker_pos n i)).mpr (isLocalMax_marker a n i), ?_⟩
  rw [marked_quad]
  exact lt_add_of_pos_right 1 (mul_pos (by norm_num [amplitude]) (height_pos a n i))

theorem peak_marker {a : Labels} {q : Coordinates} (hq : Peak a q) : ∃ n i, q = marked a n i := by
  let p := boundaryParam q
  have hp := boundaryParam_mem hq.1
  have hqeq : boundaryPoint a p = q := boundaryPoint_param hq.1
  have hmax : IsLocalMaxOn quadratic (front a) (boundaryPoint a p) := hqeq ▸ hq.2.1
  have hpos : 0 < profile a p := by
    have h : 1 < quadratic (boundaryPoint a p) := hqeq ▸ hq.2.2
    rw [boundary_quad hp] at h
    have hmul : 0 < amplitude * profile a p := by linarith only [h]
    exact pos_of_mul_pos_right hmul (by norm_num [amplitude])
  obtain ⟨n,i,he⟩ := positive_profile_peak hpos ((localMax_boundaryPoint hp).mp hmax)
  exact ⟨n,i,by rw [← hqeq,he,marked]⟩

theorem map_peak {a b : Labels} (e : Coordinates ≃ₜ Coordinates)
    (hdom : e '' ambientDomain a = ambientDomain b)
    (hquad : ∀ x, quadratic (e x) = quadratic x) {q : Coordinates} (hq : Peak a q) : Peak b (e q) := by
  have hfront : e '' front a = front b := by
    rw [front, e.image_frontier, hdom]
    rfl
  have hq' : e q ∈ front b := by rw [← hfront]; exact mem_image_of_mem e hq.1
  have hqmax : IsLocalMaxOn quadratic (front a) (e.symm (e q)) := by simpa using hq.2.1
  have hmap : front b ⊆ e.symm ⁻¹' front a := by
    rw [← hfront]
    rintro y ⟨x,hx,rfl⟩
    simpa only [mem_preimage,e.symm_apply_apply] using hx
  have hl := hqmax.comp_continuousOn hmap e.symm.continuous.continuousOn hq'
  have heq : quadratic ∘ e.symm = quadratic := by
    funext x
    simpa using (hquad (e.symm x)).symm
  rw [heq] at hl
  exact ⟨hq', hl, (hquad q).symm ▸ hq.2.2⟩

theorem anchor_type {a b : Labels} {n m : ℤ} {i j : Kind} (hi : i ≠ 4)
    (h : quadratic (marked a n i) = quadratic (marked b m j)) : i = j := by
  rw [marked_quad, marked_quad] at h
  have hh : height a n i = height b m j := by unfold amplitude at h; linarith only [h]
  fin_cases i <;> fin_cases j <;> first | rfl | exact (hi rfl).elim | cases hbit : b m <;> norm_num [height,hbit] at hh

theorem data_type {a b : Labels} {n m : ℤ} {j : Kind}
    (h : quadratic (marked a n 4) = quadratic (marked b m j)) : j = 4 := by
  by_contra hj
  exact hj (anchor_type hj h.symm)

theorem bit_of_quad_eq {a b : Labels} {n m : ℤ}
    (h : quadratic (marked a n 4) = quadratic (marked b m 4)) : a n = b m := by
  rw [marked_quad, marked_quad] at h
  have hh : height a n 4 = height b m 4 := by unfold amplitude at h; linarith only [h]
  cases ha : a n <;> cases hb : b m <;> simp [height,ha,hb] at hh ⊢

end PC42.Parabolic
