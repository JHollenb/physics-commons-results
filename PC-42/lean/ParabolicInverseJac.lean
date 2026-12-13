import ParabolicMetric

open PC000042 Set
open scoped ContDiff Matrix.Norms.Elementwise

noncomputable section
namespace PC42.Parabolic

theorem jacobian_smoothOn {F : ChartMap} {U : Set Coordinates} (hU : IsOpen U)
    (hF : ContDiffOn ℝ ∞ F U) : ContDiffOn ℝ ∞ (jacobian F) U := by
  have hD : ContDiffOn ℝ ∞ (fderiv ℝ F) U := hF.fderiv_of_isOpen hU (by simp)
  apply contDiffOn_pi.mpr
  intro i
  apply contDiffOn_pi.mpr
  intro j
  change ContDiffOn ℝ ∞ (fun x => fderiv ℝ F x (basisVector j) i) U
  have hEval : ContDiffOn ℝ ∞ (fun x => fderiv ℝ F x (basisVector j)) U :=
    hD.clm_apply contDiffOn_const
  exact (contDiff_apply ℝ (fun _ : Index => ℝ) i).comp_contDiffOn hEval

theorem ambientJac_inverse_smooth (a : Labels) :
    ContDiff ℝ ∞ (fun x => (jacobian (ambientEncode a) x)⁻¹) := by
  have hEq : (fun x => (jacobian (ambientEncode a) x)⁻¹) =
      jacobian (ambientDecode a) ∘ ambientEncode a := by
    funext x
    exact Matrix.inv_eq_left_inv (ambientJac_decode_encode a x)
  rw [hEq, ← contDiffOn_univ]
  apply (jacobian_smoothOn (ambientDomain_open a) (ambientDecode_smooth a)).comp
      (ambientEncode_smooth a).contDiffOn
  intro x _
  exact (ambientChart a).map_source (mem_univ x)

end PC42.Parabolic
