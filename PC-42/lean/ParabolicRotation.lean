import ParabolicBoundary

open PC000042 Set Filter
open scoped ContDiff Topology

noncomputable section
namespace PC42.Parabolic

def rotateNull (k : ℤ) (x : Coordinates) : Coordinates :=
  ![x 0, x 1 + 2 * (k : ℝ) * x 2 + (k : ℝ)^2 * x 0, x 2 + (k : ℝ) * x 0, x 3]

def rotate (k : ℤ) (q : Coordinates) : Coordinates := standard (rotateNull k (nullCoords q))

@[simp] theorem null_rotate (k : ℤ) (q : Coordinates) : nullCoords (rotate k q) = rotateNull k (nullCoords q) :=
  null_standard _

@[simp] theorem null_rotation_zero (q : Coordinates) : rotateNull 0 q = q := by
  funext i; fin_cases i <;> simp [rotateNull]

theorem null_rotation_add (k l : ℤ) (q : Coordinates) :
    rotateNull k (rotateNull l q) = rotateNull (k+l) q := by
  funext i; fin_cases i <;> simp [rotateNull, Int.cast_add] <;> ring

theorem rotation_add (k l : ℤ) (q : Coordinates) : rotate k (rotate l q) = rotate (k+l) q := by
  rw [rotate, null_rotate, null_rotation_add, ← rotate]

@[simp] theorem rotation_zero (q : Coordinates) : rotate 0 q = q := by
  rw [rotate, null_rotation_zero, standard_null]

theorem rotation_inverse (k : ℤ) (q : Coordinates) : rotate (-k) (rotate k q) = q := by
  rw [rotation_add, neg_add_cancel, rotation_zero]

theorem rotation_quad (k : ℤ) (q : Coordinates) : quadratic (rotate k q) = quadratic q := by
  rw [rotate, quadratic_standard, quadratic_null q]
  simp [rotateNull]
  ring

def rotationLinear (k : ℤ) : Coordinates →ₗ[ℝ] Coordinates where
  toFun := rotate k
  map_add' x y := by
    funext i; fin_cases i <;> simp [rotate, standard, rotateNull, nullCoords] <;> ring
  map_smul' c x := by
    funext i; fin_cases i <;> simp [rotate, standard, rotateNull, nullCoords] <;> ring

def rotationCLM (k : ℤ) : Coordinates →L[ℝ] Coordinates := (rotationLinear k).toContinuousLinearMap

theorem rotation_continuous (k : ℤ) : Continuous (rotate k) := (rotationCLM k).continuous

def rotationHomeomorph (k : ℤ) : Coordinates ≃ₜ Coordinates where
  toFun := rotate k
  invFun := rotate (-k)
  left_inv := rotation_inverse k
  right_inv := by intro x; simpa using rotation_inverse (-k) x
  continuous_toFun := rotation_continuous k
  continuous_invFun := rotation_continuous (-k)

theorem rotation_removed_iff (k : ℤ) (a : Labels) (x : Coordinates) :
    rotate k x ∈ removed (shiftLabels k a) ↔ x ∈ removed a := by
  rw [removed_test, removed_test, null_rotate]
  let q := nullCoords x
  change (0 < q 0 ∧ slack (labelCut (shiftLabels k a)) (rotateNull k q) ≤ 0) ↔
    (0 < q 0 ∧ slack (labelCut a) q ≤ 0)
  by_cases hq : 0 < q 0
  · have hp : reducedPoint (base (rotateNull k q)) = shiftPoint k (reducedPoint (base q)) := by
      funext i
      fin_cases i
      · rfl
      · change (q 2 + (k : ℝ) * q 0) / q 0 = q 2 / q 0 + k
        field_simp [hq.ne']
      · rfl
    have hsl : slack (labelCut (shiftLabels k a)) (rotateNull k q) = slack (labelCut a) q := by
      unfold slack labelCut
      rw [hp, profile_shift]
      change 1 + (q 2 + (k : ℝ) * q 0)^2 + q 3^2 + amplitude * profile a (reducedPoint (base q)) -
          q 0 * (q 1 + 2 * (k : ℝ) * q 2 + (k : ℝ)^2 * q 0) =
        1 + q 2^2 + q 3^2 + amplitude * profile a (reducedPoint (base q)) - q 0 * q 1
      ring
    rw [hsl]
  · simp [hq]

theorem rotation_domain_iff (k : ℤ) (a : Labels) (x : Coordinates) :
    rotate k x ∈ ambientDomain (shiftLabels k a) ↔ x ∈ ambientDomain a := by
  simpa [removed] using not_congr (rotation_removed_iff k a x)

theorem rotation_domain_image (k : ℤ) (a : Labels) :
    rotate k '' ambientDomain a = ambientDomain (shiftLabels k a) := by
  ext y
  constructor
  · rintro ⟨x,hx,rfl⟩
    exact (rotation_domain_iff k a x).mpr hx
  · intro hy
    have heq : rotate k (rotate (-k) y) = y := by simpa using rotation_inverse (-k) y
    refine ⟨rotate (-k) y, (rotation_domain_iff k a _).mp (heq.symm ▸ hy), heq⟩

theorem rotateBoundaryPoint {k : ℤ} {a : Labels} {p : ProfilePoint} (hp : p ∈ positiveU) :
    rotate k (boundaryPoint a p) = boundaryPoint (shiftLabels k a) (shiftPoint k p) := by
  change 0 < p 0 at hp
  have hu : p 0 ≠ 0 := hp.ne'
  rw [rotate, null_boundaryPoint, boundaryPoint]
  congr 1
  let localBase : ProfilePoint := ![p 0,p 0 * p 1,p 2]
  let rotatedBase : ProfilePoint := ![p 0,p 0 * (p 1 + k),p 2]
  have ho : reducedPoint localBase = p := by
    funext i; fin_cases i <;> simp [reducedPoint,localBase,hu]
  have hr : reducedPoint rotatedBase = shiftPoint k p := by
    funext i; fin_cases i <;> simp [reducedPoint,rotatedBase,shiftPoint,hu]
  have hcut : labelCut (shiftLabels k a) rotatedBase =
      labelCut a localBase + p 0 ^ 2 * (2 * (k : ℝ) * p 1 + (k : ℝ)^2) := by
    unfold labelCut
    rw [ho,hr,profile_shift]
    change 1+(p 0*(p 1+k))^2+p 2^2+amplitude*profile a p =
      1+(p 0*p 1)^2+p 2^2+amplitude*profile a p+p 0^2*(2*(k:ℝ)*p 1+(k:ℝ)^2)
    ring
  funext i
  fin_cases i
  · rfl
  · change labelCut a localBase / p 0 + 2 * (k : ℝ) * (p 0*p 1) + (k : ℝ)^2 * p 0 =
      labelCut (shiftLabels k a) rotatedBase / p 0
    rw [hcut]
    field_simp [hu]
    ring
  · change p 0*p 1 + (k : ℝ)*p 0 = p 0*(p 1+k)
    ring
  · rfl

end PC42.Parabolic
