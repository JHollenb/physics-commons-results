import PC42Interface
import Mathlib.Analysis.Calculus.FDeriv.Bilinear
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.ContDiff.FiniteDimension
import Mathlib.Analysis.Normed.Operator.Bilinear

open Set Filter
open scoped ContDiff Topology Manifold Matrix.Norms.Elementwise

noncomputable section

namespace PC42

abbrev V := PC000042.Coordinates

def minkowskiFun (v w : V) : ℝ :=
  ∑ i : PC000042.Index, (if i = 0 then -1 else 1) * v i * w i

def minkowskiLinear : V →ₗ[ℝ] V →ₗ[ℝ] ℝ :=
  LinearMap.mk₂ ℝ minkowskiFun
    (by
      intro v₁ v₂ w
      simp only [minkowskiFun, Pi.add_apply]
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro i hi
      ring)
    (by
      intro c v w
      simp only [minkowskiFun, Pi.smul_apply, smul_eq_mul]
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i hi
      ring)
    (by
      intro v w₁ w₂
      simp only [minkowskiFun, Pi.add_apply]
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro i hi
      ring)
    (by
      intro c v w
      simp only [minkowskiFun, Pi.smul_apply, smul_eq_mul]
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i hi
      ring)

lemma minkowskiFun_symm (v w : V) : minkowskiFun v w = minkowskiFun w v := by
  simp only [minkowskiFun]
  apply Finset.sum_congr rfl
  intro i hi
  ring

lemma minkowskiFun_bound (v w : V) : ‖minkowskiFun v w‖ ≤ 4 * ‖v‖ * ‖w‖ := by
  calc
    ‖minkowskiFun v w‖ ≤ ∑ i : PC000042.Index,
        ‖(if i = 0 then -1 else 1) * v i * w i‖ := by
      exact norm_sum_le _ _
    _ ≤ ∑ _i : PC000042.Index, ‖v‖ * ‖w‖ := by
      apply Finset.sum_le_sum
      intro i hi
      have hcoef : ‖(if i = 0 then (-1 : ℝ) else 1)‖ = 1 := by
        split_ifs <;> simp
      rw [norm_mul, norm_mul, hcoef, one_mul]
      exact mul_le_mul (norm_le_pi_norm v i) (norm_le_pi_norm w i)
        (norm_nonneg _) (norm_nonneg _)
    _ = 4 * ‖v‖ * ‖w‖ := by
      rw [Finset.sum_const, Finset.card_univ]
      norm_num
      ring

def minkowskiForm : V →L[ℝ] V →L[ℝ] ℝ :=
  minkowskiLinear.mkContinuous₂ 4 (by intro v w; exact minkowskiFun_bound v w)

@[simp] lemma minkowskiForm_apply (v w : V) : minkowskiForm v w = minkowskiFun v w := by
  rfl

lemma minkowskiForm_symm (v w : V) : minkowskiForm v w = minkowskiForm w v := by
  rw [minkowskiForm_apply, minkowskiForm_apply, minkowskiFun_symm]

lemma minkowskiForm_nondegenerate (z : V) (hz : ∀ y, minkowskiForm z y = 0) : z = 0 := by
  funext i
  have hi := hz (PC000042.basisVector i)
  simp [minkowskiForm_apply, minkowskiFun, PC000042.basisVector, Pi.single_apply] at hi
  by_cases h0 : i = 0
  · subst i
    simpa using hi
  · simp [h0] at hi
    simpa using hi

def Hessian (f : V → V) (x u v : V) : V :=
  (fderiv ℝ (fderiv ℝ f) x) u v

lemma hessian_symm {f : V → V} {x : V} (hf : ContDiffAt ℝ 2 f x) (u v : V) :
    Hessian f x u v = Hessian f x v u := by
  exact hf.isSymmSndFDerivAt (by norm_num) u v

lemma fderiv_fderiv_apply_const {f : V → V} {x v : V}
    (hf : ContDiffAt ℝ 1 (fderiv ℝ f) x) :
    fderiv ℝ (fun y => fderiv ℝ f y v) x = (fderiv ℝ (fderiv ℝ f) x).flip v := by
  rw [fderiv_clm_apply (hf.differentiableAt one_ne_zero)
    (contDiffAt_const.differentiableAt one_ne_zero)]
  simp

lemma differentiated_metric
    {B : V →L[ℝ] V →L[ℝ] ℝ} {U : Set V} {f : V → V}
    (hU : IsOpen U) (hf : ContDiffOn ℝ 2 f U)
    (hmetric : ∀ x ∈ U, ∀ v w, B (fderiv ℝ f x v) (fderiv ℝ f x w) = B v w)
    {x : V} (hx : x ∈ U) (u v w : V) :
    B (Hessian f x u v) (fderiv ℝ f x w) +
      B (fderiv ℝ f x v) (Hessian f x u w) = 0 := by
  have hDfOn : ContDiffOn ℝ 1 (fderiv ℝ f) U :=
    hf.fderiv_of_isOpen hU (by norm_num)
  have hDfAt : ContDiffAt ℝ 1 (fderiv ℝ f) x :=
    hDfOn.contDiffAt (hU.mem_nhds hx)
  have hfv : DifferentiableAt ℝ (fun y => fderiv ℝ f y v) x :=
    (hDfAt.clm_apply contDiffAt_const).differentiableAt one_ne_zero
  have hfw : DifferentiableAt ℝ (fun y => fderiv ℝ f y w) x :=
    (hDfAt.clm_apply contDiffAt_const).differentiableAt one_ne_zero
  have hbilin := B.hasFDerivAt_of_bilinear hfv.hasFDerivAt hfw.hasFDerivAt
  have hevent : (fun y => B (fderiv ℝ f y v) (fderiv ℝ f y w)) =ᶠ[𝓝 x]
      (fun _ => B v w) := by
    filter_upwards [hU.mem_nhds hx] with y hy
    exact hmetric y hy v w
  have hzero : fderiv ℝ (fun y => B (fderiv ℝ f y v) (fderiv ℝ f y w)) x = 0 := by
    rw [hevent.fderiv_eq]
    simp
  have hv' : fderiv ℝ (fun y => fderiv ℝ f y v) x =
      (fderiv ℝ (fderiv ℝ f) x).flip v :=
    fderiv_fderiv_apply_const hDfAt
  have hw' : fderiv ℝ (fun y => fderiv ℝ f y w) x =
      (fderiv ℝ (fderiv ℝ f) x).flip w :=
    fderiv_fderiv_apply_const hDfAt
  have hsum := hbilin.fderiv
  have hsum0 :
      B.precompR V (fderiv ℝ f x v) (fderiv ℝ (fun y => fderiv ℝ f y w) x) +
          B.precompL V (fderiv ℝ (fun y => fderiv ℝ f y v) x)
            (fderiv ℝ f x w) = 0 := by
    rw [← hsum]
    exact hzero
  have hsum1 := congrArg (fun L => L u) hsum0
  simpa [hv', hw', Hessian, add_comm, add_left_comm, add_assoc] using hsum1

lemma hessian_eq_zero_of_metric
    {B : V →L[ℝ] V →L[ℝ] ℝ} {U : Set V} {f : V → V}
    (hU : IsOpen U) (hf : ContDiffOn ℝ 2 f U)
    (hmetric : ∀ x ∈ U, ∀ v w, B (fderiv ℝ f x v) (fderiv ℝ f x w) = B v w)
    (hBsymm : ∀ v w, B v w = B w v)
    (hBnondeg : ∀ z, (∀ y, B z y = 0) → z = 0)
    (hsurj : ∀ x ∈ U, Function.Surjective (fderiv ℝ f x)) :
    ∀ x ∈ U, ∀ u v, Hessian f x u v = 0 := by
  intro x hx u v
  let C : V → V → V → ℝ := fun a b c =>
    B (Hessian f x a b) (fderiv ℝ f x c)
  have hskew : ∀ a b c, C a b c + C a c b = 0 := by
    intro a b c
    have h := differentiated_metric hU hf hmetric hx a b c
    dsimp [C]
    rw [hBsymm (fderiv ℝ f x b) (Hessian f x a c)] at h
    exact h
  have hCsymm : ∀ a b c, C a b c = C b a c := by
    intro a b c
    dsimp [C]
    rw [hessian_symm (hf.contDiffAt (hU.mem_nhds hx)) a b]
  have hCzero : ∀ a b c, C a b c = 0 := by
    intro a b c
    have h1 : C a b c = -C a c b := by linarith [hskew a b c]
    have h2 : C a c b = C c a b := hCsymm a c b
    have h3 : C c a b = -C c b a := by linarith [hskew c a b]
    have h4 : C c b a = C b c a := hCsymm c b a
    have h5 : C b c a = -C b a c := by linarith [hskew b c a]
    have h6 : C b a c = C a b c := hCsymm b a c
    have hneg : C a b c = -C a b c := by
      calc
        C a b c = -C a c b := h1
        _ = -C c a b := by rw [h2]
        _ = C c b a := by rw [h3]; ring
        _ = C b c a := h4
        _ = -C b a c := h5
        _ = -C a b c := by rw [h6]
    linarith
  apply hBnondeg
  intro z
  obtain ⟨w, hw⟩ := hsurj x hx z
  rw [← hw]
  exact hCzero u v w

theorem affine_of_smooth_isometry
    {B : V →L[ℝ] V →L[ℝ] ℝ} {U : Set V} {f : V → V}
    (hU : IsOpen U) (hUconn : IsPreconnected U) (hf : ContDiffOn ℝ 2 f U)
    (hmetric : ∀ x ∈ U, ∀ v w, B (fderiv ℝ f x v) (fderiv ℝ f x w) = B v w)
    (hBsymm : ∀ v w, B v w = B w v)
    (hBnondeg : ∀ z, (∀ y, B z y = 0) → z = 0)
    (hsurj : ∀ x ∈ U, Function.Surjective (fderiv ℝ f x))
    {x₀ : V} (hx₀ : x₀ ∈ U) :
    ∃ L : V →L[ℝ] V, ∀ x ∈ U, f x = f x₀ + L (x - x₀) := by
  have hHzero : ∀ x ∈ U, ∀ u v, Hessian f x u v = 0 :=
    hessian_eq_zero_of_metric hU hf hmetric hBsymm hBnondeg hsurj
  have hDfOn : ContDiffOn ℝ 1 (fderiv ℝ f) U :=
    hf.fderiv_of_isOpen hU (by norm_num)
  have hDfDiff : DifferentiableOn ℝ (fderiv ℝ f) U := hDfOn.differentiableOn_one
  have hDfZero : U.EqOn (fderiv ℝ (fderiv ℝ f)) 0 := by
    intro x hx
    apply ContinuousLinearMap.ext
    intro u
    apply ContinuousLinearMap.ext
    intro v
    exact hHzero x hx u v
  let L : V →L[ℝ] V := fderiv ℝ f x₀
  have hDfEq : ∀ x ∈ U, fderiv ℝ f x = L := by
    intro x hx
    exact hU.is_const_of_fderiv_eq_zero hUconn hDfDiff hDfZero hx hx₀
  have hgDiff : DifferentiableOn ℝ (fun x => f x - L x) U := by
    apply (hf.differentiableOn (by norm_num)).sub
    intro x hx
    exact L.differentiableAt.differentiableWithinAt
  have hgZero : U.EqOn (fderiv ℝ (fun x => f x - L x)) 0 := by
    intro x hx
    have hfx : DifferentiableAt ℝ f x :=
      (hf x hx).contDiffAt (hU.mem_nhds hx) |>.differentiableAt (by norm_num)
    rw [fderiv_fun_sub hfx L.differentiableAt, hDfEq x hx]
    simp [L]
  refine ⟨L, ?_⟩
  intro x hx
  have hconst := hU.is_const_of_fderiv_eq_zero hUconn hgDiff hgZero hx₀ hx
  have hdiff : f x - f x₀ = L x - L x₀ := by
    calc
      f x - f x₀ = (f x - L x) - (f x₀ - L x₀) + (L x - L x₀) := by abel
      _ = L x - L x₀ := by rw [hconst]; simp
  calc
    f x = f x₀ + (f x - f x₀) := by abel
    _ = f x₀ + (L x - L x₀) := by rw [hdiff]
    _ = f x₀ + L (x - x₀) := by rw [map_sub]

theorem minkowski_affine_rigidity
    {U : Set V} {f : V → V} (hU : IsOpen U) (hUconn : IsPreconnected U)
    (hf : ContDiffOn ℝ 2 f U)
    (hmetric : ∀ x ∈ U, ∀ v w,
      minkowskiForm (fderiv ℝ f x v) (fderiv ℝ f x w) = minkowskiForm v w)
    (hsurj : ∀ x ∈ U, Function.Surjective (fderiv ℝ f x))
    {x₀ : V} (hx₀ : x₀ ∈ U) :
    ∃ L : V →L[ℝ] V, ∀ x ∈ U, f x = f x₀ + L (x - x₀) := by
  exact affine_of_smooth_isometry hU hUconn hf hmetric minkowskiForm_symm
    minkowskiForm_nondegenerate hsurj hx₀

theorem minkowski_affine_rigidity_of_inverse
    {U W : Set V} {f g : V → V}
    (hU : IsOpen U) (hUconn : IsPreconnected U) (hW : IsOpen W)
    (hf : ContDiffOn ℝ 2 f U) (hg : ContDiffOn ℝ 2 g W)
    (hmapf : Set.MapsTo f U W) (_hmapg : Set.MapsTo g W U)
    (hleft : Set.EqOn (g ∘ f) id U) (hright : Set.EqOn (f ∘ g) id W)
    (hmetric : ∀ x ∈ U, ∀ v w,
      minkowskiForm (fderiv ℝ f x v) (fderiv ℝ f x w) = minkowskiForm v w)
    {x₀ : V} (hx₀ : x₀ ∈ U) :
    ∃ L : V →L[ℝ] V, ∀ x ∈ U, f x = f x₀ + L (x - x₀) := by
  have hsurj : ∀ x ∈ U, Function.Surjective (fderiv ℝ f x) := by
    intro x hx z
    have hfx : DifferentiableAt ℝ f x :=
      (hf x hx).contDiffAt (hU.mem_nhds hx) |>.differentiableAt (by norm_num)
    have hgfx : DifferentiableAt ℝ g (f x) := by
      have hmem : f x ∈ W := hmapf hx
      exact (hg (f x) hmem).contDiffAt (hW.mem_nhds hmem) |>.differentiableAt (by norm_num)
    have hleftx : g (f x) = x := by
      simpa using hleft hx
    have hfx' : DifferentiableAt ℝ f (g (f x)) := by
      simpa [hleftx] using hfx
    have hcomp :
        (fderiv ℝ f x).comp (fderiv ℝ g (f x)) = ContinuousLinearMap.id ℝ V := by
      have hevent : (f ∘ g) =ᶠ[𝓝 (f x)] id := by
        filter_upwards [hW.mem_nhds (hmapf hx)] with y hy
        exact hright hy
      have hderiv_id : fderiv ℝ (f ∘ g) (f x) = ContinuousLinearMap.id ℝ V := by
        rw [hevent.fderiv_eq]
        simp
      calc
        (fderiv ℝ f x).comp (fderiv ℝ g (f x)) = fderiv ℝ (f ∘ g) (f x) := by
          symm
          simpa [hleftx] using
            (fderiv_comp (x := f x) (f := g) (g := f) hfx' hgfx)
        _ = ContinuousLinearMap.id ℝ V := hderiv_id
    refine ⟨fderiv ℝ g (f x) z, ?_⟩
    have hz := congrArg (fun L => L z) hcomp
    simpa using hz
  exact minkowski_affine_rigidity hU hUconn hf hmetric hsurj hx₀

theorem minkowski_affine_rigidity_of_inverse_equiv
    {U W : Set V} {f g : V → V}
    (hU : IsOpen U) (hUconn : IsPreconnected U) (hW : IsOpen W)
    (hf : ContDiffOn ℝ 2 f U) (hg : ContDiffOn ℝ 2 g W)
    (hmapf : Set.MapsTo f U W) (_hmapg : Set.MapsTo g W U)
    (hleft : Set.EqOn (g ∘ f) id U) (hright : Set.EqOn (f ∘ g) id W)
    (hmetric : ∀ x ∈ U, ∀ v w,
      minkowskiForm (fderiv ℝ f x v) (fderiv ℝ f x w) = minkowskiForm v w)
    {x₀ : V} (hx₀ : x₀ ∈ U) :
    ∃ L : V ≃L[ℝ] V, ∀ x ∈ U, f x = f x₀ + L (x - x₀) := by
  have hsurj : ∀ x ∈ U, Function.Surjective (fderiv ℝ f x) := by
    intro x hx z
    have hfx : DifferentiableAt ℝ f x :=
      (hf x hx).contDiffAt (hU.mem_nhds hx) |>.differentiableAt (by norm_num)
    have hgfx : DifferentiableAt ℝ g (f x) := by
      have hmem : f x ∈ W := hmapf hx
      exact (hg (f x) hmem).contDiffAt (hW.mem_nhds hmem) |>.differentiableAt (by norm_num)
    have hleftx : g (f x) = x := by
      simpa using hleft hx
    have hfx' : DifferentiableAt ℝ f (g (f x)) := by
      simpa [hleftx] using hfx
    have hcomp :
        (fderiv ℝ f x).comp (fderiv ℝ g (f x)) = ContinuousLinearMap.id ℝ V := by
      have hevent : (f ∘ g) =ᶠ[𝓝 (f x)] id := by
        filter_upwards [hW.mem_nhds (hmapf hx)] with y hy
        exact hright hy
      have hderiv_id : fderiv ℝ (f ∘ g) (f x) = ContinuousLinearMap.id ℝ V := by
        rw [hevent.fderiv_eq]
        simp
      calc
        (fderiv ℝ f x).comp (fderiv ℝ g (f x)) = fderiv ℝ (f ∘ g) (f x) := by
          symm
          simpa [hleftx] using
            (fderiv_comp (x := f x) (f := g) (g := f) hfx' hgfx)
        _ = ContinuousLinearMap.id ℝ V := hderiv_id
    refine ⟨fderiv ℝ g (f x) z, ?_⟩
    have hz := congrArg (fun L => L z) hcomp
    simpa using hz
  obtain ⟨L₀, hL₀⟩ := minkowski_affine_rigidity hU hUconn hf hmetric hsurj hx₀
  have hLderiv : fderiv ℝ f x₀ = L₀ := by
    have hevent : f =ᶠ[𝓝 x₀] (fun x => f x₀ + L₀ (x - x₀)) := by
      filter_upwards [hU.mem_nhds hx₀] with x hx
      exact hL₀ x hx
    have hfd : fderiv ℝ f x₀ =
        fderiv ℝ (fun x => f x₀ + L₀ (x - x₀)) x₀ := hevent.fderiv_eq
    simpa [fderiv_const_add, fderiv_sub_const] using hfd
  have hLker : L₀.toLinearMap.ker = ⊥ := by
    rw [LinearMap.ker_eq_bot]
    intro x y hxy
    have hzero : ∀ z, minkowskiForm (x - y) z = 0 := by
      intro z
      have hm := hmetric x₀ hx₀ (x - y) z
      rw [hLderiv] at hm
      have hsub : L₀ (x - y) = 0 := by
        calc
          L₀ (x - y) = L₀ x - L₀ y := map_sub L₀ x y
          _ = 0 := sub_eq_zero.mpr hxy
      rw [hsub] at hm
      simpa using hm.symm
    have hxy0 : x - y = 0 := minkowskiForm_nondegenerate (x - y) hzero
    exact sub_eq_zero.mp hxy0
  have hLrange : L₀.toLinearMap.range = ⊤ := by
    apply top_unique
    rintro y -
    obtain ⟨x, hx⟩ := hsurj x₀ hx₀ y
    refine ⟨x, ?_⟩
    simpa [hLderiv] using hx
  let L : V ≃L[ℝ] V := ContinuousLinearEquiv.ofBijective L₀ hLker hLrange
  refine ⟨L, ?_⟩
  intro x hx
  simpa [L, hLderiv] using hL₀ x hx

theorem affine_image_of_inverse_minkowski
    {U W : Set V} {f g : V → V} {q : V → ℝ}
    (hU : IsOpen U) (hUconn : IsPreconnected U) (hW : IsOpen W)
    (hf : ContDiffOn ℝ 2 f U) (hg : ContDiffOn ℝ 2 g W)
    (hmapf : Set.MapsTo f U W) (hmapg : Set.MapsTo g W U)
    (hleft : Set.EqOn (g ∘ f) id U) (hright : Set.EqOn (f ∘ g) id W)
    (hmetric : ∀ x ∈ U, ∀ v w,
      minkowskiForm (fderiv ℝ f x v) (fderiv ℝ f x w) = minkowskiForm v w)
    (hq : ∀ p, q p = -minkowskiForm p p)
    {x₀ : V} (hx₀ : x₀ ∈ U) :
    ∃ L : V ≃L[ℝ] V, ∃ c : V,
      (∀ p, q (L p) = q p) ∧ (fun x => L x + c) '' U = W := by
  obtain ⟨L, hL⟩ := minkowski_affine_rigidity_of_inverse_equiv
    hU hUconn hW hf hg hmapf hmapg hleft hright hmetric hx₀
  let c : V := f x₀ - L x₀
  have haff : ∀ x ∈ U, f x = L x + c := by
    intro x hx
    calc
      f x = f x₀ + L (x - x₀) := hL x hx
      _ = L x + c := by
        dsimp [c]
        rw [map_sub]
        abel
  have hLderiv : fderiv ℝ f x₀ = L := by
    have hevent : f =ᶠ[𝓝 x₀] (fun x => L x + c) := by
      filter_upwards [hU.mem_nhds hx₀] with x hx
      exact haff x hx
    have hfd : fderiv ℝ f x₀ = fderiv ℝ (fun x => L x + c) x₀ :=
      hevent.fderiv_eq
    rw [fderiv_add_const] at hfd
    exact hfd.trans L.fderiv
  have hqL : ∀ p, q (L p) = q p := by
    intro p
    have hm := hmetric x₀ hx₀ p p
    rw [hLderiv] at hm
    rw [hq (L p), hq p]
    exact congrArg (fun r : ℝ => -r) hm
  have himagef : f '' U = W := by
    ext y
    constructor
    · rintro ⟨x, hx, rfl⟩
      exact hmapf hx
    · intro hy
      exact ⟨g y, hmapg hy, hright hy⟩
  have himage_aff : (fun x => L x + c) '' U = f '' U := by
    ext y
    constructor
    · rintro ⟨x, hx, rfl⟩
      exact ⟨x, hx, haff x hx⟩
    · rintro ⟨x, hx, hxy⟩
      exact ⟨x, hx, (haff x hx).symm.trans hxy⟩
  exact ⟨L, c, hqL, himage_aff.trans himagef⟩

/--
The chart-conjugation half of the PC-42 bridge.  A registered global
manifold diffeomorphism `A` acts between the model coordinates of two open
charts; conjugating by the charts gives the ambient map.  Once the registered
metric identity has been transported to the pointwise Minkowski identity
`hmetric`, the rigidity theorem above makes that ambient map affine.

The smoothness hypotheses are stated on the actual chart source/target sets,
so this lemma applies directly to `OpenPartialHomeomorph` charts whose source
is `univ` (as in the parabolic ambient chart), without relying on a particular
chart implementation.
-/
theorem ambient_chart_conjugate_affine
    {e₁ e₂ : OpenPartialHomeomorph V V} {A : V ≃ₘ[ℝ] V}
    (hsrc₁ : e₁.source = univ) (hsrc₂ : e₂.source = univ)
    (he₁ : ContDiffOn ℝ 2 e₁ e₁.source)
    (he₁symm : ContDiffOn ℝ 2 e₁.symm e₁.target)
    (he₂ : ContDiffOn ℝ 2 e₂ e₂.source)
    (he₂symm : ContDiffOn ℝ 2 e₂.symm e₂.target)
    (hconn : IsPreconnected e₁.target)
    (hmetric : ∀ x ∈ e₁.target, ∀ v w,
      minkowskiForm (fderiv ℝ (e₂ ∘ A ∘ e₁.symm) x v)
        (fderiv ℝ (e₂ ∘ A ∘ e₁.symm) x w) = minkowskiForm v w)
    {x₀ : V} (hx₀ : x₀ ∈ e₁.target) :
    ∃ L : V →L[ℝ] V, ∀ x ∈ e₁.target,
      (e₂ ∘ A ∘ e₁.symm) x = (e₂ ∘ A ∘ e₁.symm) x₀ + L (x - x₀) := by
  let f : V → V := e₂ ∘ A ∘ e₁.symm
  let g : V → V := e₁ ∘ A.symm ∘ e₂.symm
  have hA : ContDiff ℝ ∞ (A : V → V) := by
    exact A.contMDiff.contDiff
  have hAsymm : ContDiff ℝ ∞ (A.symm : V → V) := by
    exact A.symm.contMDiff.contDiff
  have hA2 : ContDiffOn ℝ 2 (A : V → V) univ :=
    hA.of_le (by norm_num) |>.contDiffOn
  have hAsymm2 : ContDiffOn ℝ 2 (A.symm : V → V) univ :=
    hAsymm.of_le (by norm_num) |>.contDiffOn
  have he₁symm_map : Set.MapsTo (e₁.symm : V → V) e₁.target univ := by
    intro x hx
    simp
  have he₂symm_map : Set.MapsTo (e₂.symm : V → V) e₂.target univ := by
    intro x hx
    simp
  have he₁u : ContDiffOn ℝ 2 (e₁ : V → V) univ := by
    simpa [hsrc₁] using he₁
  have he₂u : ContDiffOn ℝ 2 (e₂ : V → V) univ := by
    simpa [hsrc₂] using he₂
  have hf : ContDiffOn ℝ 2 f e₁.target := by
    dsimp [f]
    apply he₂u.comp
    · apply hA2.comp he₁symm he₁symm_map
    · intro x hx
      trivial
  have hg : ContDiffOn ℝ 2 g e₂.target := by
    dsimp [g]
    apply he₁u.comp
    · apply hAsymm2.comp he₂symm he₂symm_map
    · intro x hx
      trivial
  have hmapf : Set.MapsTo f e₁.target e₂.target := by
    intro x hx
    dsimp [f]
    apply e₂.map_source
    rw [hsrc₂]
    exact mem_univ _
  have hmapg : Set.MapsTo g e₂.target e₁.target := by
    intro x hx
    dsimp [g]
    apply e₁.map_source
    rw [hsrc₁]
    exact mem_univ _
  have hleft : Set.EqOn (g ∘ f) id e₁.target := by
    intro x hx
    dsimp [f, g]
    rw [e₂.left_inv (by rw [hsrc₂]; exact mem_univ _)]
    rw [A.symm_apply_apply]
    exact e₁.right_inv hx
  have hright : Set.EqOn (f ∘ g) id e₂.target := by
    intro x hx
    dsimp [f, g]
    rw [e₁.left_inv (by rw [hsrc₁]; exact mem_univ _)]
    rw [A.apply_symm_apply]
    exact e₂.right_inv hx
  have hresult := minkowski_affine_rigidity_of_inverse
    (U := e₁.target) (W := e₂.target) (f := f) (g := g)
    e₁.open_target hconn e₂.open_target hf hg hmapf hmapg hleft hright
    (by simpa [f] using hmetric) hx₀
  simpa [f] using hresult

end PC42
