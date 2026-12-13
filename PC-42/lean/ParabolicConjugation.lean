import ParabolicMetric
import ParabolicBoundary
import AffineRigidity

open PC000042 Set
open scoped ContDiff Manifold Matrix.Norms.Elementwise Matrix

noncomputable section
namespace PC42.Parabolic

theorem ambientDomain_preconnected (a : Labels) : IsPreconnected (ambientDomain a) := by
  have himage : ambientEncode a '' univ = ambientDomain a := (ambientChart a).image_source_eq_target
  rw [← himage]
  exact isPreconnected_univ.image _ (ambientEncode_smooth a).continuous.continuousOn

private theorem expand_basis (v : Coordinates) : ∑ j : Index, v j • basisVector j = v := by
  classical
  funext i
  simp [basisVector, Pi.single_apply, Finset.sum_apply, Pi.smul_apply, mul_ite]

private theorem jac_mulVec (F : ChartMap) (x v : Coordinates) :
    jacobian F x *ᵥ v = fderiv ℝ F x v := by
  funext i
  change (∑ j : Index, (fderiv ℝ F x) (basisVector j) i * v j) = (fderiv ℝ F x) v i
  conv_rhs => rw [← expand_basis v]
  simp [Finset.sum_apply, Pi.smul_apply, mul_comm]

theorem minkowskiForm_matrix (v w : Coordinates) :
    minkowskiForm v w = v ⬝ᵥ (minkowski *ᵥ w) := by
  rw [minkowskiForm_apply]
  simp [minkowskiFun, minkowski, Matrix.mulVec_diagonal, dotProduct, mul_comm]

theorem minkowskiForm_quadratic (q : Coordinates) : minkowskiForm q q = -quadratic q := by
  simp [minkowskiForm_apply, minkowskiFun, quadratic, Fin.sum_univ_succ]
  ring

private theorem jac_identity_implies_metric {F : ChartMap} {p : Coordinates}
    (h : (jacobian F p).transpose * minkowski * jacobian F p = minkowski) (v w : Coordinates) :
    minkowskiForm (fderiv ℝ F p v) (fderiv ℝ F p w) = minkowskiForm v w := by
  let J := jacobian F p
  rw [minkowskiForm_matrix, minkowskiForm_matrix, ← jac_mulVec F p v, ← jac_mulVec F p w]
  change (J *ᵥ v) ⬝ᵥ (minkowski *ᵥ (J *ᵥ w)) = v ⬝ᵥ (minkowski *ᵥ w)
  rw [dotProduct_comm, ← Matrix.dotProduct_transpose_mulVec J v,
    Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, h]

theorem conjugated_jacobian_lorentz {a b : Labels} {A : Coordinates ≃ₘ[ℝ] Coordinates}
    (hequiv : pullback A (metric b) = (metric a).components) {p : Coordinates} (hp : p ∈ ambientDomain a) :
    ∀ v w, minkowskiForm (fderiv ℝ (ambientEncode b ∘ A ∘ ambientDecode a) p v)
        (fderiv ℝ (ambientEncode b ∘ A ∘ ambientDecode a) p w) = minkowskiForm v w := by
  let F := ambientEncode b ∘ A ∘ ambientDecode a
  let x := ambientDecode a p
  let D := jacobian (ambientDecode a) p
  let G := jacobian A x
  let B := jacobian (ambientEncode b) (A x)
  let U := jacobian (ambientEncode a) x
  have hDecode : DifferentiableAt ℝ (ambientDecode a) p :=
    ((ambientDecode_smooth a p hp).contDiffAt ((ambientDomain_open a).mem_nhds hp)).differentiableAt (by simp)
  have hA : Differentiable ℝ (A : Coordinates → Coordinates) := A.contMDiff.contDiff.differentiable (by simp)
  have hB : Differentiable ℝ (ambientEncode b) := (ambientEncode_smooth b).differentiable (by simp)
  have hJ : jacobian F p = (B * G) * D := by
    unfold F
    rw [parabolicJacComp (hB _) ((hA _).comp p hDecode), parabolicJacComp (hA _) hDecode]
    exact (Matrix.mul_assoc _ _ _).symm
  have hmodel : G.transpose * ((B.transpose * minkowski) * B) * G = (U.transpose * minkowski) * U :=
    congrFun hequiv x
  have hinverse : U * D = 1 := ambientJac_encode_decode a hp
  have hisometry : (jacobian F p).transpose * minkowski * jacobian F p = minkowski := by
    calc
      _ = D.transpose * (G.transpose * ((B.transpose * minkowski) * B) * G) * D := by
        simp [hJ, Matrix.transpose_mul, Matrix.mul_assoc]
      _ = (U * D).transpose * minkowski * (U * D) := by
        rw [hmodel]
        simp [Matrix.transpose_mul, Matrix.mul_assoc]
      _ = _ := by simp [hinverse]
  exact jac_identity_implies_metric hisometry

theorem affine_from_equivalent {a b : Labels} (h : DiffeomorphEquivalent (metric a) (metric b)) :
    ∃ L : Coordinates ≃L[ℝ] Coordinates, ∃ c : Coordinates,
      (∀ p, quadratic (L p) = quadratic p) ∧
      (fun x => L x + c) '' ambientDomain a = ambientDomain b := by
  obtain ⟨A,hAmetric⟩ := h
  let f : Coordinates → Coordinates := ambientEncode b ∘ A ∘ ambientDecode a
  let g : Coordinates → Coordinates := ambientEncode a ∘ A.symm ∘ ambientDecode b
  have hA : ContDiff ℝ ∞ (A : Coordinates → Coordinates) := A.contMDiff.contDiff
  have hAi : ContDiff ℝ ∞ (A.symm : Coordinates → Coordinates) := A.symm.contMDiff.contDiff
  have hf : ContDiffOn ℝ 2 f (ambientDomain a) := by
    apply ContDiffOn.of_le _ (show (2 : ℕ∞ω) ≤ ∞ by norm_num)
    exact ((ambientEncode_smooth b).comp hA).comp_contDiffOn (ambientDecode_smooth a)
  have hg : ContDiffOn ℝ 2 g (ambientDomain b) := by
    apply ContDiffOn.of_le _ (show (2 : ℕ∞ω) ≤ ∞ by norm_num)
    exact ((ambientEncode_smooth a).comp hAi).comp_contDiffOn (ambientDecode_smooth b)
  have hmapf : MapsTo f (ambientDomain a) (ambientDomain b) := fun _ _ =>
    (ambientChart b).map_source (mem_univ _)
  have hmapg : MapsTo g (ambientDomain b) (ambientDomain a) := fun _ _ =>
    (ambientChart a).map_source (mem_univ _)
  have hleft : EqOn (g ∘ f) id (ambientDomain a) := by
    intro x hx
    change ambientEncode a (A.symm (ambientDecode b (ambientEncode b (A (ambientDecode a x))))) = x
    have hB := (ambientChart b).left_inv (mem_univ (A (ambientDecode a x)))
    change ambientDecode b (ambientEncode b (A (ambientDecode a x))) = _ at hB
    rw [hB,A.symm_apply_apply]
    exact (ambientChart a).right_inv hx
  have hright : EqOn (f ∘ g) id (ambientDomain b) := by
    intro x hx
    change ambientEncode b (A (ambientDecode a (ambientEncode a (A.symm (ambientDecode b x))))) = x
    have hB := (ambientChart a).left_inv (mem_univ (A.symm (ambientDecode b x)))
    change ambientDecode a (ambientEncode a (A.symm (ambientDecode b x))) = _ at hB
    rw [hB,A.apply_symm_apply]
    exact (ambientChart b).right_inv hx
  have hx₀ : (0 : Coordinates) ∈ ambientDomain a := exactWedge a 0 (by simp [spatialRadius])
  exact affine_image_of_inverse_minkowski (ambientDomain_open a) (ambientDomain_preconnected a)
    (ambientDomain_open b) hf hg hmapf hmapg hleft hright
    (fun _ hx => conjugated_jacobian_lorentz hAmetric hx)
    (fun q => by rw [minkowskiForm_quadratic, neg_neg]) hx₀

end PC42.Parabolic
