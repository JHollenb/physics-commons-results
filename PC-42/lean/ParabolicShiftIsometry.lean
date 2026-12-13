import ParabolicMetric
import ParabolicRotation

open PC000042 Set
open scoped ContDiff Manifold Matrix.Norms.Elementwise

noncomputable section
namespace PC42.Parabolic

private theorem rotation_smooth (k : ℤ) : ContDiff ℝ ∞ (rotate k) := (rotationCLM k).contDiff

private theorem rotation_jacobian_lorentz (k : ℤ) (x : Coordinates) :
    (jacobian (rotate k) x).transpose * minkowski * jacobian (rotate k) x = minkowski := by
  have hf : fderiv ℝ (rotate k) x = rotationCLM k := (rotationCLM k).fderiv
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [jacobian, hf, rotationCLM, rotationLinear, rotate, rotateNull, standard, nullCoords,
      basisVector, Pi.single_apply, Matrix.mul_apply, Matrix.diagonal_apply, minkowski,
      Fin.sum_univ_succ] <;> ring

def shiftConjugate (a : Labels) (k : ℤ) : Coordinates → Coordinates :=
  ambientDecode (shiftLabels k a) ∘ rotate k ∘ ambientEncode a

def shiftConjugateInv (a : Labels) (k : ℤ) : Coordinates → Coordinates :=
  ambientDecode a ∘ rotate (-k) ∘ ambientEncode (shiftLabels k a)

private theorem ambientEncode_mem (a : Labels) (x : Coordinates) : ambientEncode a x ∈ ambientDomain a :=
  (ambientChart a).map_source (mem_univ x)

theorem shiftEncode_eq (a : Labels) (k : ℤ) (x : Coordinates) :
    ambientEncode (shiftLabels k a) (shiftConjugate a k x) = rotate k (ambientEncode a x) := by
  have hx := (rotation_domain_iff k a _).mpr (ambientEncode_mem a x)
  exact (ambientChart (shiftLabels k a)).right_inv hx

private theorem inverseEncode_eq (a : Labels) (k : ℤ) (x : Coordinates) :
    ambientEncode a (shiftConjugateInv a k x) = rotate (-k) (ambientEncode (shiftLabels k a) x) := by
  have hrot : rotate k (rotate (-k) (ambientEncode (shiftLabels k a) x)) =
      ambientEncode (shiftLabels k a) x := by simpa using rotation_inverse (-k) (ambientEncode (shiftLabels k a) x)
  have hx := (rotation_domain_iff k a _).mp (hrot.symm ▸ ambientEncode_mem (shiftLabels k a) x)
  exact (ambientChart a).right_inv hx

private theorem conjugate_smooth (a : Labels) (k : ℤ) : ContDiff ℝ ∞ (shiftConjugate a k) := by
  apply contDiffOn_univ.mp
  exact (ambientDecode_smooth (shiftLabels k a)).comp
    ((rotation_smooth k).comp (ambientEncode_smooth a)).contDiffOn
    (fun x _ => (rotation_domain_iff k a _).mpr (ambientEncode_mem a x))

private theorem shift_back (a : Labels) (k : ℤ) : shiftLabels (-k) (shiftLabels k a) = a := by
  funext n
  simp [shiftLabels]

private theorem conjugateInv_smooth (a : Labels) (k : ℤ) : ContDiff ℝ ∞ (shiftConjugateInv a k) := by
  have h := conjugate_smooth (shiftLabels k a) (-k)
  unfold shiftConjugate at h
  rw [shift_back] at h
  exact h

def shiftDiffeomorph (a : Labels) (k : ℤ) : Coordinates ≃ₘ[ℝ] Coordinates where
  toFun := shiftConjugate a k
  invFun := shiftConjugateInv a k
  left_inv := by
    intro x
    unfold shiftConjugateInv Function.comp
    rw [shiftEncode_eq, rotation_inverse]
    exact (ambientChart a).left_inv (mem_univ x)
  right_inv := by
    intro x
    unfold shiftConjugate Function.comp
    rw [inverseEncode_eq]
    have h := rotation_inverse (-k) (ambientEncode (shiftLabels k a) x)
    rw [neg_neg] at h
    rw [h]
    exact (ambientChart (shiftLabels k a)).left_inv (mem_univ x)
  contMDiff_toFun := (conjugate_smooth a k).contMDiff
  contMDiff_invFun := (conjugateInv_smooth a k).contMDiff

theorem equivalent_of_shift (a : Labels) (k : ℤ) : DiffeomorphEquivalent (metric a) (metric (shiftLabels k a)) := by
  refine ⟨shiftDiffeomorph a k, ?_⟩
  funext x
  let F := ambientEncode a
  let G := ambientEncode (shiftLabels k a)
  let H := shiftConjugate a k
  let A := jacobian F x
  let B := jacobian G (H x)
  let T := jacobian H x
  let R := jacobian (rotate k) (F x)
  have hBT : B * T = R * A := by
    have heq : G ∘ H = rotate k ∘ F := funext (shiftEncode_eq a k)
    rw [← parabolicJacComp ((ambientEncode_smooth _).differentiable (by simp) _)
        ((conjugate_smooth _ _).differentiable (by simp) _), heq,
      parabolicJacComp ((rotation_smooth _).differentiable (by simp) _)
        ((ambientEncode_smooth _).differentiable (by simp) _)]
  have hR : R.transpose * minkowski * R = minkowski := rotation_jacobian_lorentz k (F x)
  change (T.transpose * ((B.transpose * minkowski) * B)) * T = A.transpose * minkowski * A
  calc
    _ = (B * T).transpose * minkowski * (B * T) := by simp [Matrix.transpose_mul, Matrix.mul_assoc]
    _ = A.transpose * (R.transpose * minkowski * R) * A := by simp [hBT, Matrix.transpose_mul, Matrix.mul_assoc]
    _ = _ := by rw [hR]

end PC42.Parabolic
