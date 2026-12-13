import ParabolicInverseJac

open PC000042 Set
open scoped ContDiff Matrix.Norms.Elementwise

noncomputable section
namespace PC42.Parabolic

def matrixPartial (M : Coordinates → MetricMatrix) (i : Index) (x : Coordinates) : MetricMatrix :=
  fun a b => coordinateDerivative (fun y => M y a b) i x

private theorem entrySmooth {M : Coordinates → MetricMatrix} (hM : ContDiff ℝ ∞ M) (a b : Index) :
    ContDiff ℝ ∞ (fun x => M x a b) := (contDiff_pi.mp (contDiff_pi.mp hM a) b)

private theorem smoothPartial {M : Coordinates → MetricMatrix} (hM : ContDiff ℝ ∞ M) (i : Index) :
    ContDiff ℝ ∞ (matrixPartial M i) := by
  apply contDiff_pi.mpr; intro a
  apply contDiff_pi.mpr; intro b
  let scalar (x : Coordinates) := M x a b
  have hscalar : ContDiff ℝ ∞ scalar := entrySmooth hM a b
  have hEval : ContDiff ℝ ∞ (fun p : Coordinates × Coordinates => fderiv ℝ scalar p.1 p.2) :=
    hscalar.contDiff_fderiv_apply (m := ∞) (n := ∞) (by simp)
  exact hEval.comp (contDiff_id.prodMk contDiff_const)

private theorem partialMul {M N : Coordinates → MetricMatrix} (hM : ContDiff ℝ ∞ M)
    (hN : ContDiff ℝ ∞ N) (i : Index) (x : Coordinates) :
    matrixPartial (fun y => M y * N y) i x =
      matrixPartial M i x * N x + M x * matrixPartial N i x := by
  ext a b
  have hdM (k : Index) := (entrySmooth hM a k).contDiffAt (x := x).differentiableAt (by simp)
  have hdN (k : Index) := (entrySmooth hN k b).contDiffAt (x := x).differentiableAt (by simp)
  change coordinateDerivative (fun y => ∑ k : Index, M y a k * N y k b) i x =
    (∑ k : Index, coordinateDerivative (fun y => M y a k) i x * N x k b) +
      ∑ k : Index, M x a k * coordinateDerivative (fun y => N y k b) i x
  rw [coordinateDerivative_sum (fun k y => M y a k * N y k b) (fun k => (hdM k).mul (hdN k)),
    ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro k _
  rw [coordinateDerivative_mul (hdM k) (hdN k)]
  ring

private theorem partialConst (C : MetricMatrix) (i : Index) (x : Coordinates) :
    matrixPartial (fun _ => C) i x = 0 := by
  ext a b
  simp [matrixPartial, coordinateDerivative]

private theorem partialComm {M : Coordinates → MetricMatrix} (hM : ContDiff ℝ ∞ M) (i j : Index)
    (x : Coordinates) : matrixPartial (matrixPartial M j) i x = matrixPartial (matrixPartial M i) j x := by
  ext a b
  let f := fun y => M y a b
  have hf := entrySmooth hM a b
  change fderiv ℝ (fun y => fderiv ℝ f y (basisVector j)) x (basisVector i) =
    fderiv ℝ (fun y => fderiv ℝ f y (basisVector i)) x (basisVector j)
  have formula (v : Coordinates) :
      fderiv ℝ (fun y => fderiv ℝ f y v) x = (fderiv ℝ (fderiv ℝ f) x).flip v := by
    have hdf : ContDiffAt ℝ 1 (fderiv ℝ f) x := hf.contDiffAt.fderiv_right (m := 1) (n := ∞) (by simp)
    have hc : DifferentiableAt ℝ (fun _ : Coordinates => v) x := differentiableAt_const _
    rw [fderiv_clm_apply (hdf.differentiableAt one_ne_zero) hc]
    simp
  rw [formula, formula]
  exact (hf.contDiffAt.isSymmSndFDerivAt (by simp)) (basisVector i) (basisVector j)

private theorem partialInverse {J K : Coordinates → MetricMatrix}
    (hJ : ContDiff ℝ ∞ J) (hK : ContDiff ℝ ∞ K) (hKJ : ∀ x, K x * J x = 1)
    (hJK : ∀ x, J x * K x = 1) (i : Index) (x : Coordinates) :
    matrixPartial K i x = -(K x * matrixPartial J i x * K x) := by
  have h0 : matrixPartial (fun y => K y * J y) i x = 0 := by
    rw [show (fun y => K y * J y) = (fun _ => 1) from funext hKJ, partialConst]
  rw [partialMul hK hJ] at h0
  have h1 := congrArg (fun M : MetricMatrix => M * K x) h0
  rw [Matrix.add_mul, Matrix.zero_mul, Matrix.mul_assoc, hJK, Matrix.mul_one] at h1
  exact eq_neg_of_add_eq_zero_left h1

/-- A matrix-valued `J⁻¹ dJ` is flat, contracted in the registered Ricci convention. -/
theorem ricci_of_matrixGauge {g : LorentzMetric} {J K : Coordinates → MetricMatrix}
    (hJ : ContDiff ℝ ∞ J) (hK : ContDiff ℝ ∞ K) (hKJ : ∀ x, K x * J x = 1)
    (hJK : ∀ x, J x * K x = 1)
    (hGauge : ∀ x a i j, christoffel g a i j x = (K x * matrixPartial J i x) a j)
    (hSymm : ∀ x a i j, christoffel g a i j x = christoffel g a j i x) :
    ∀ i j x, ricci g i j x = 0 := by
  intro i j x
  let Γ (k : Index) (y : Coordinates) := K y * matrixPartial J k y
  have hDerivative (m k : Index) : matrixPartial (Γ k) m x =
      matrixPartial K m x * matrixPartial J k x + K x * matrixPartial (matrixPartial J k) m x :=
    partialMul hK (smoothPartial hJ k) m x
  have zeroCurvature (m k : Index) :
      matrixPartial (Γ k) m x - matrixPartial (Γ m) k x + Γ m x * Γ k x - Γ k x * Γ m x = 0 := by
    rw [hDerivative, hDerivative, partialComm hJ m k x, partialInverse hJ hK hKJ hJK,
      partialInverse hJ hK hKJ hJK]
    dsimp [Γ]
    noncomm_ring
  have hΓ (a k l : Index) : (fun y => Γ k y a l) = fun y => christoffel g a k l y :=
    funext fun y => (hGauge y a k l).symm
  unfold ricci
  apply Finset.sum_eq_zero
  intro m _
  have hcurv := congrArg (fun M : MetricMatrix => M m i) (zeroCurvature m j)
  simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.mul_apply, Matrix.zero_apply, matrixPartial] at hcurv
  simp only [hΓ] at hcurv
  have hfirst : (fun y => christoffel g m j i y) = fun y => christoffel g m i j y :=
    funext fun y => hSymm y m j i
  have hsecond : (fun y => christoffel g m m i y) = fun y => christoffel g m i m y :=
    funext fun y => hSymm y m m i
  rw [hfirst,hsecond] at hcurv
  have hΓat (a k l : Index) : Γ k x a l = christoffel g a k l x := congrFun (hΓ a k l) x
  simp_rw [hΓat, hSymm x _ j i, hSymm x _ m i] at hcurv
  rw [Finset.sum_sub_distrib]
  linarith only [hcurv]

theorem metric_ricci_zero (a : Labels) (i j : Index) (x : Coordinates) :
    ricci (metric a) i j x = 0 := by
  let F := ambientEncode a
  let J := jacobian F
  let K := fun y => (J y)⁻¹
  have hF := ambientEncode_smooth a
  have hJ : ContDiff ℝ ∞ J := contDiffOn_univ.mp (jacobian_smoothOn isOpen_univ hF.contDiffOn)
  have hK : ContDiff ℝ ∞ K := ambientJac_inverse_smooth a
  have hgauge (y : Coordinates) (p q r : Index) :
      christoffel (metric a) p q r y = (K y * matrixPartial J q y) p r :=
    christoffel_pullback F hF (ambientJac_unit a) p q r y
  apply ricci_of_matrixGauge hJ hK (fun y => Matrix.nonsing_inv_mul _ (ambientJac_unit a y))
    (fun y => Matrix.mul_nonsing_inv _ (ambientJac_unit a y)) hgauge
  intro y p q r
  rw [hgauge, hgauge]
  change (∑ k : Index, K y p k * jacobianDerivative F q k r y) =
    ∑ k : Index, K y p k * jacobianDerivative F r k q y
  exact Finset.sum_congr rfl (fun k _ => congrArg (K y p k * ·) (jacobianDerivative_symm F hF _ _ _ _))

end PC42.Parabolic
