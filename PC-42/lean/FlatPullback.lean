import PC42Interface
import Mathlib.Analysis.Calculus.VectorField

open scoped ContDiff Manifold Matrix.Norms.Elementwise
noncomputable section

namespace PC000042

abbrev ChartMap := Coordinates → Coordinates

lemma minkowski_mul_self : minkowski * minkowski = (1 : MetricMatrix) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [minkowski, Matrix.mul_apply, Matrix.diagonal_apply]

lemma isUnit_minkowski_det : IsUnit (Matrix.det minkowski) := by
  simp [minkowski, Matrix.det_diagonal]

lemma minkowski_inv : minkowski⁻¹ = (minkowski : MetricMatrix) := by
  calc
    minkowski⁻¹ = minkowski⁻¹ * (1 : MetricMatrix) := by simp
    _ = minkowski⁻¹ * (minkowski * minkowski) := by rw [minkowski_mul_self]
    _ = (minkowski⁻¹ * minkowski) * minkowski := by rw [Matrix.mul_assoc]
    _ = (1 : MetricMatrix) * minkowski := by
      rw [Matrix.nonsing_inv_mul minkowski isUnit_minkowski_det]
    _ = minkowski := by simp

def jacobian (F : ChartMap) (x : Coordinates) : MetricMatrix :=
  fun row col => (fderiv ℝ F x) (basisVector col) row

def pullbackComponents (F : ChartMap) (x : Coordinates) : MetricMatrix :=
  (jacobian F x).transpose * minkowski * jacobian F x

lemma isUnit_pullbackComponents_det (F : ChartMap)
    (hJ : ∀ x, IsUnit (Matrix.det (jacobian F x))) (x : Coordinates) :
    IsUnit (Matrix.det (pullbackComponents F x)) := by
  rw [pullbackComponents, Matrix.det_mul, Matrix.det_mul]
  simpa [mul_assoc] using
    (Matrix.isUnit_det_transpose (jacobian F x) (hJ x)).mul
      (isUnit_minkowski_det.mul (hJ x))

lemma pullbackComponents_inv (F : ChartMap)
    (_hJ : ∀ x, IsUnit (Matrix.det (jacobian F x))) (x : Coordinates) :
    (pullbackComponents F x)⁻¹ =
      (jacobian F x)⁻¹ * minkowski * (jacobian F x)⁻¹.transpose := by
  rw [pullbackComponents, Matrix.mul_inv_rev, Matrix.mul_inv_rev,
    minkowski_inv, Matrix.transpose_nonsing_inv]
  rw [Matrix.mul_assoc]

lemma pullbackInverseTimesDerivative (F : ChartMap)
    (hJ : ∀ x, IsUnit (Matrix.det (jacobian F x))) (x : Coordinates) :
    (pullbackComponents F x)⁻¹ * ((jacobian F x).transpose * minkowski) =
      (jacobian F x)⁻¹ := by
  rw [pullbackComponents_inv F hJ x]
  calc
    (jacobian F x)⁻¹ * minkowski * (jacobian F x)⁻¹.transpose *
        ((jacobian F x).transpose * minkowski) =
        (jacobian F x)⁻¹ * minkowski *
          ((jacobian F x)⁻¹.transpose * (jacobian F x).transpose) * minkowski := by
      simp only [Matrix.mul_assoc]
    _ = (jacobian F x)⁻¹ * minkowski *
          ((jacobian F x * (jacobian F x)⁻¹).transpose) * minkowski := by
      rw [← Matrix.transpose_mul]
    _ = (jacobian F x)⁻¹ * minkowski * (1 : MetricMatrix) * minkowski := by
      rw [Matrix.mul_nonsing_inv (jacobian F x) (hJ x), Matrix.transpose_one]
    _ = (jacobian F x)⁻¹ := by
      rw [Matrix.mul_one, Matrix.mul_assoc, minkowski_mul_self, Matrix.mul_one]

def jacobianDerivative (F : ChartMap) (i a j : Index) (x : Coordinates) : ℝ :=
  coordinateDerivative (fun y => jacobian F y a j) i x

private theorem contDiffJacobian (F : ChartMap) (hF : ContDiff ℝ ∞ F) :
    ContDiff ℝ ∞ (jacobian F) := by
  change ContDiff ℝ ∞ (fun x => fun row col =>
    (fderiv ℝ F x) (basisVector col) row)
  rw [contDiff_pi]
  intro row
  rw [contDiff_pi]
  intro col
  let hfd : ContDiff ℝ ∞ (fun p : Coordinates × Coordinates =>
      (fderiv ℝ F p.1) p.2) :=
    hF.contDiff_fderiv_apply (m := ∞) (n := ∞) (by simp)
  let hp : Coordinates → Coordinates × Coordinates := fun x => (x, basisVector col)
  have hhp : ContDiff ℝ ∞ hp := contDiff_id.prodMk contDiff_const
  have hentry : ContDiff ℝ ∞ (fun x : Coordinates =>
      (fderiv ℝ F x) (basisVector col)) := by
    simpa [hp, Function.comp_def] using hfd.comp hhp
  have hproj := ((ContinuousLinearMap.proj row : Coordinates →L[ℝ] ℝ).contDiff
    (n := ∞))
  exact hproj.comp hentry

private theorem contDiffTranspose (F : ChartMap) (hF : ContDiff ℝ ∞ F) :
    ContDiff ℝ ∞ (fun x => (jacobian F x).transpose) := by
  change ContDiff ℝ ∞ (fun x => fun row col =>
    (jacobian F x) col row)
  rw [contDiff_pi]
  intro row
  rw [contDiff_pi]
  intro col
  have hJ := contDiffJacobian F hF
  have hrow : ContDiff ℝ ∞ (fun x => jacobian F x col) :=
    (contDiff_pi.mp hJ) col
  have hcell : ContDiff ℝ ∞ (fun x => jacobian F x col row) :=
    (contDiff_pi.mp hrow) row
  simpa [Matrix.transpose_apply] using hcell

private theorem contDiffMatrixMul {A B : Coordinates → MetricMatrix}
    (hA : ContDiff ℝ ∞ A) (hB : ContDiff ℝ ∞ B) :
    ContDiff ℝ ∞ (fun x => A x * B x) := by
  change ContDiff ℝ ∞ (fun x => fun i k =>
    ∑ j : Index, A x i j * B x j k)
  rw [contDiff_pi]
  intro i
  rw [contDiff_pi]
  intro k
  apply ContDiff.sum
  intro j hj
  have hAi : ContDiff ℝ ∞ (fun x => A x i) := (contDiff_pi.mp hA) i
  have hBi : ContDiff ℝ ∞ (fun x => B x j) := (contDiff_pi.mp hB) j
  exact (contDiff_pi.mp hAi j).mul (contDiff_pi.mp hBi k)

theorem contDiffPullbackComponents (F : ChartMap) (hF : ContDiff ℝ ∞ F) :
    ContDiff ℝ ∞ (pullbackComponents F) := by
  have hJ := contDiffJacobian F hF
  have hJT := contDiffTranspose F hF
  have hη : ContDiff ℝ ∞ (fun _ : Coordinates => minkowski) := contDiff_const
  have h₁ : ContDiff ℝ ∞ (fun x => (jacobian F x).transpose * minkowski) := by
    exact contDiffMatrixMul hJT hη
  change ContDiff ℝ ∞ (fun x =>
    ((jacobian F x).transpose * minkowski) * jacobian F x)
  exact contDiffMatrixMul h₁ hJ

def pullbackMetric (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (hJ : ∀ x, IsUnit (Matrix.det (jacobian F x))) : LorentzMetric where
  components := pullbackComponents F
  smooth := contDiffPullbackComponents F hF
  lorentzian x := by
    refine ⟨jacobian F x, hJ x, ?_⟩
    rfl

theorem pullbackMetric_components (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (hJ : ∀ x, IsUnit (Matrix.det (jacobian F x))) :
    (pullbackMetric F hF hJ).components = pullbackComponents F := rfl

lemma fderiv_apply_const (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (v : Coordinates) (x : Coordinates) :
    fderiv ℝ (fun y => (fderiv ℝ F y) v) x =
      (fderiv ℝ (fderiv ℝ F) x).flip v := by
  have hdf : ContDiffAt ℝ 1 (fderiv ℝ F) x :=
    hF.contDiffAt.fderiv_right (m := 1) (n := ∞) (by simp)
  have hconst : DifferentiableAt ℝ (fun _ : Coordinates => v) x :=
    (contDiff_const : ContDiff ℝ 1 (fun _ : Coordinates => v)).contDiffAt.differentiableAt
      one_ne_zero
  rw [fderiv_clm_apply (hdf.differentiableAt one_ne_zero) hconst]
  simp

lemma jacobianDerivative_eq (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (i a j : Index) (x : Coordinates) :
    jacobianDerivative F i a j x =
      (fderiv ℝ (fderiv ℝ F) x) (basisVector i) (basisVector j) a := by
  unfold jacobianDerivative coordinateDerivative jacobian
  have hdf : ContDiffAt ℝ 1 (fderiv ℝ F) x :=
    hF.contDiffAt.fderiv_right (m := 1) (n := ∞) (by simp)
  have hconst : DifferentiableAt ℝ (fun _ : Coordinates => basisVector j) x :=
    ((contDiff_const : ContDiff ℝ 1 (fun _ : Coordinates => basisVector j)).contDiffAt).differentiableAt
      one_ne_zero
  have hvec : HasFDerivAt (fun y : Coordinates => (fderiv ℝ F y) (basisVector j))
      ((fderiv ℝ (fderiv ℝ F) x).flip (basisVector j)) x := by
    have h :=
      (hdf.differentiableAt one_ne_zero).hasFDerivAt.clm_apply hconst.hasFDerivAt
    simpa using h
  have hscalar :=
    (ContinuousLinearMap.proj a : Coordinates →L[ℝ] ℝ).hasFDerivAt.comp x hvec
  have hscalar' := hscalar.fderiv
  have hscalar'' := congrArg (fun L => L (basisVector i)) hscalar'
  simpa [Function.comp_def] using hscalar''

lemma jacobianDerivative_symm (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (i a j : Index) (x : Coordinates) :
    jacobianDerivative F i a j x = jacobianDerivative F j a i x := by
  rw [jacobianDerivative_eq F hF, jacobianDerivative_eq F hF]
  have hs : IsSymmSndFDerivAt ℝ F x :=
    hF.contDiffAt.isSymmSndFDerivAt (by simp)
  have h := hs (basisVector i) (basisVector j)
  exact congrArg (fun z : Coordinates => z a) h

lemma coordinateDerivative_mul {f g : Coordinates → ℝ}
    (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Index) :
    coordinateDerivative (fun y => f y * g y) i x =
      f x * coordinateDerivative g i x + g x * coordinateDerivative f i x := by
  unfold coordinateDerivative
  change (fderiv ℝ (f * g) x) (basisVector i) = _
  have h := congrArg (fun L => L (basisVector i)) (fderiv_mul hf hg)
  simpa [Pi.mul_apply, add_apply, smul_eq_mul] using h

lemma coordinateDerivative_add {f g : Coordinates → ℝ}
    (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Index) :
    coordinateDerivative (fun y => f y + g y) i x =
      coordinateDerivative f i x + coordinateDerivative g i x := by
  unfold coordinateDerivative
  change (fderiv ℝ (f + g) x) (basisVector i) = _
  have h := congrArg (fun L => L (basisVector i)) (fderiv_add hf hg)
  simpa [Pi.add_apply, add_apply] using h

lemma coordinateDerivative_sum {ι : Type*} [Fintype ι]
    (f : ι → Coordinates → ℝ) (hf : ∀ k, DifferentiableAt ℝ (f k) x)
    (i : Index) :
    coordinateDerivative (fun y => ∑ k, f k y) i x =
      ∑ k, coordinateDerivative (f k) i x := by
  classical
  unfold coordinateDerivative
  have h := congrArg (fun L => L (basisVector i))
    (fderiv_sum (u := (Finset.univ : Finset ι)) (A := f)
      (fun k _ => hf k))
  have hfun : (fun y => ∑ k, f k y) = ∑ k, f k := by
    funext y
    simp [Finset.sum_apply]
  rw [hfun]
  simpa [Finset.sum_apply] using h

private lemma contDiffJacobianEntry (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (a j : Index) : ContDiff ℝ ∞ (fun y => jacobian F y a j) := by
  have hJ := contDiffJacobian F hF
  exact (contDiff_pi.mp (contDiff_pi.mp hJ a) j)

private lemma differentiableJacobianEntry (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (a j : Index) (x : Coordinates) :
    DifferentiableAt ℝ (fun y => jacobian F y a j) x :=
  (contDiffJacobianEntry F hF a j).contDiffAt.differentiableAt (by simp)

private lemma differentiableConst (c : ℝ) (x : Coordinates) :
    DifferentiableAt ℝ (fun _ : Coordinates => c) x :=
  ((contDiff_const : ContDiff ℝ 1 (fun _ : Coordinates => c)).contDiffAt).differentiableAt
    one_ne_zero

lemma coordinateDerivative_pullbackComponents (F : ChartMap)
    (hF : ContDiff ℝ ∞ F) (i m j : Index) (x : Coordinates) :
    coordinateDerivative (fun y => pullbackComponents F y m j) i x =
      ∑ a : Index, ∑ b : Index,
        ((jacobianDerivative F i a m x) * minkowski a b * jacobian F x b j
          + jacobian F x a m * minkowski a b * jacobianDerivative F i b j x) := by
  have hfun : (fun y => pullbackComponents F y m j) =
      (fun y => ∑ a : Index, ∑ b : Index,
        jacobian F y a m * minkowski a b * jacobian F y b j) := by
    funext y
    simp only [pullbackComponents, Matrix.mul_apply, Matrix.transpose_apply]
    simp_rw [Finset.sum_mul]
    rw [Finset.sum_comm]
  rw [hfun]
  calc
    _ = ∑ a : Index, coordinateDerivative
        (fun y => ∑ b : Index,
          jacobian F y a m * minkowski a b * jacobian F y b j) i x := by
      apply coordinateDerivative_sum
      intro a
      have hinner :
          (fun y => ∑ b : Index,
            jacobian F y a m * minkowski a b * jacobian F y b j) =
            ∑ b : Index, (fun y =>
              jacobian F y a m * minkowski a b * jacobian F y b j) := by
        funext y
        simp [Finset.sum_apply]
      rw [hinner]
      apply DifferentiableAt.sum
      intro b hb
      exact ((differentiableJacobianEntry F hF a m x).mul
        (differentiableConst (minkowski a b) x)).mul
        (differentiableJacobianEntry F hF b j x)
    _ = ∑ a : Index, ∑ b : Index,
        coordinateDerivative
          (fun y => jacobian F y a m * minkowski a b * jacobian F y b j) i x := by
      apply Finset.sum_congr rfl
      intro a ha
      apply coordinateDerivative_sum
      intro b
      exact ((differentiableJacobianEntry F hF a m x).mul
        (differentiableConst (minkowski a b) x)).mul
        (differentiableJacobianEntry F hF b j x)
    _ = ∑ a : Index, ∑ b : Index,
        ((jacobianDerivative F i a m x) * minkowski a b * jacobian F x b j
          + jacobian F x a m * minkowski a b * jacobianDerivative F i b j x) := by
      refine Finset.sum_congr (M := ℝ)
        (f := fun a => ∑ b : Index,
          coordinateDerivative
            (fun y => jacobian F y a m * minkowski a b * jacobian F y b j) i x)
        (g := fun a => ∑ b : Index,
          ((jacobianDerivative F i a m x) * minkowski a b * jacobian F x b j
            + jacobian F x a m * minkowski a b * jacobianDerivative F i b j x))
        (s₁ := (Finset.univ : Finset Index)) (s₂ := Finset.univ) rfl ?_
      intro a ha
      refine Finset.sum_congr (M := ℝ)
        (f := fun b => coordinateDerivative
          (fun y => jacobian F y a m * minkowski a b * jacobian F y b j) i x)
        (g := fun b =>
          ((jacobianDerivative F i a m x) * minkowski a b * jacobian F x b j
            + jacobian F x a m * minkowski a b * jacobianDerivative F i b j x))
        (s₁ := (Finset.univ : Finset Index)) (s₂ := Finset.univ) rfl ?_
      intro b hb
      have hterm := coordinateDerivative_mul
        (f := fun y => jacobian F y a m * minkowski a b)
        (g := fun y => jacobian F y b j)
        (((differentiableJacobianEntry F hF a m x).mul
          (differentiableConst (minkowski a b) x)))
        (differentiableJacobianEntry F hF b j x) i
      have hleft := coordinateDerivative_mul
        (f := fun y => jacobian F y a m)
        (g := fun _ : Coordinates => minkowski a b)
        (differentiableJacobianEntry F hF a m x)
        (differentiableConst (minkowski a b) x) i
      have hconst : coordinateDerivative (fun _ : Coordinates => minkowski a b) i x = 0 := by
        simp [coordinateDerivative]
      rw [hterm, hleft, hconst]
      simp [jacobianDerivative]
      ring

private lemma minkowski_symm (p q : Index) : minkowski p q = minkowski q p := by
  by_cases hpq : p = q
  · subst q
    rfl
  · simp [minkowski, hpq, Ne.symm hpq]

private lemma sum₂_congr {f g : Index → Index → ℝ}
    (h : ∀ p q, f p q = g p q) :
    (∑ p : Index, ∑ q : Index, f p q) = ∑ p : Index, ∑ q : Index, g p q := by
  refine Finset.sum_congr (M := ℝ) (s₁ := (Finset.univ : Finset Index))
    (s₂ := Finset.univ) rfl ?_
  intro p hp
  refine Finset.sum_congr (M := ℝ) (s₁ := (Finset.univ : Finset Index))
    (s₂ := Finset.univ) rfl ?_
  intro q hq
  exact h p q

private lemma sum₂_swap (f : Index → Index → ℝ) :
    (∑ p : Index, ∑ q : Index, f p q) = ∑ p : Index, ∑ q : Index, f q p := by
  rw [Finset.sum_comm]

lemma metricDerivative_combination (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (i j m : Index) (x : Coordinates) :
    coordinateDerivative (fun u => pullbackComponents F u m j) i x
      + coordinateDerivative (fun u => pullbackComponents F u m i) j x
      - coordinateDerivative (fun u => pullbackComponents F u i j) m x =
      2 * ∑ p : Index, ∑ q : Index,
        jacobian F x p m * minkowski p q * jacobianDerivative F i q j x := by
  rw [coordinateDerivative_pullbackComponents F hF i m j x,
    coordinateDerivative_pullbackComponents F hF j m i x,
    coordinateDerivative_pullbackComponents F hF m i j x]
  simp only [Finset.sum_add_distrib]
  have hE :
      (∑ p : Index, ∑ q : Index,
        jacobianDerivative F m p i x * minkowski p q * jacobian F x q j) =
      ∑ p : Index, ∑ q : Index,
        jacobianDerivative F i p m x * minkowski p q * jacobian F x q j := by
    apply sum₂_congr
    intro p q
    rw [jacobianDerivative_symm F hF m p i x]
  have hC :
      (∑ p : Index, ∑ q : Index,
        jacobianDerivative F j p m x * minkowski p q * jacobian F x q i) =
      ∑ p : Index, ∑ q : Index,
        jacobian F x p i * minkowski p q * jacobianDerivative F m q j x := by
    calc
      (∑ p : Index, ∑ q : Index,
        jacobianDerivative F j p m x * minkowski p q * jacobian F x q i) =
          ∑ p : Index, ∑ q : Index,
            jacobianDerivative F j q m x * minkowski q p * jacobian F x p i :=
        sum₂_swap (fun p q => jacobianDerivative F j p m x * minkowski p q * jacobian F x q i)
      _ = ∑ p : Index, ∑ q : Index,
          jacobian F x p i * minkowski p q * jacobianDerivative F m q j x := by
        apply sum₂_congr
        intro p q
        rw [jacobianDerivative_symm F hF j q m x, minkowski_symm q p]
        ring
  have hD :
      (∑ p : Index, ∑ q : Index,
        jacobian F x p m * minkowski p q * jacobianDerivative F j q i x) =
      ∑ p : Index, ∑ q : Index,
        jacobian F x p m * minkowski p q * jacobianDerivative F i q j x := by
    apply sum₂_congr
    intro p q
    rw [jacobianDerivative_symm F hF j q i x]
  rw [hE, hC, hD]
  ring

private lemma metricDerivative_combination_mulVec (F : ChartMap)
    (hF : ContDiff ℝ ∞ F) (i j m : Index) (x : Coordinates) :
    coordinateDerivative (fun u => pullbackComponents F u m j) i x
      + coordinateDerivative (fun u => pullbackComponents F u m i) j x
      - coordinateDerivative (fun u => pullbackComponents F u i j) m x =
      2 * Matrix.mulVec ((jacobian F x).transpose * minkowski)
        (fun q => jacobianDerivative F i q j x) m := by
  rw [metricDerivative_combination F hF i j m x]
  simp only [Matrix.mulVec, dotProduct, Matrix.mul_apply, Matrix.transpose_apply]
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]

lemma christoffel_pullback (F : ChartMap) (hF : ContDiff ℝ ∞ F)
    (hJ : ∀ x, IsUnit (Matrix.det (jacobian F x)))
    (a i j : Index) (x : Coordinates) :
    christoffel (pullbackMetric F hF hJ) a i j x =
      ∑ p : Index, (jacobian F x)⁻¹ a p * jacobianDerivative F i p j x := by
  change (1 / 2 : ℝ) * ∑ m : Index, (pullbackComponents F x)⁻¹ a m *
    (coordinateDerivative (fun u => pullbackComponents F u m j) i x
      + coordinateDerivative (fun u => pullbackComponents F u m i) j x
      - coordinateDerivative (fun u => pullbackComponents F u i j) m x) = _
  rw [pullbackComponents_inv F hJ x]
  simp_rw [metricDerivative_combination_mulVec F hF i j]
  let K : MetricMatrix := (jacobian F x)⁻¹
  let N : MetricMatrix := K * minkowski * K.transpose
  let B : MetricMatrix := (jacobian F x).transpose * minkowski
  let q : Index → ℝ := fun p => jacobianDerivative F i p j x
  have hprod : N * B = K := by
    dsimp [N, B, K]
    have hp := pullbackInverseTimesDerivative F hJ x
    rw [pullbackComponents_inv F hJ x] at hp
    exact hp
  calc
    (1 / 2 : ℝ) * ∑ m : Index,
        N a m * (2 * Matrix.mulVec B q m) =
        ∑ m : Index, N a m * Matrix.mulVec B q m := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr (M := ℝ) (s₁ := (Finset.univ : Finset Index))
        (s₂ := Finset.univ) rfl
      intro m hm
      ring
    _ = Matrix.mulVec N (Matrix.mulVec B q) a := by
      rfl
    _ = Matrix.mulVec (N * B) q a := by
      rw [Matrix.mulVec_mulVec]
    _ = Matrix.mulVec K q a := by rw [hprod]
    _ = ∑ p : Index, K a p * q p := by
      rfl

end PC000042
