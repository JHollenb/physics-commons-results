import ParabolicDomain
import FlatPullback
import FiniteDependence
import RegisteredBridge

open PC000042 Set Filter
open scoped ContDiff Topology Matrix.Norms.Elementwise

noncomputable section
namespace PC42.Parabolic

private theorem expandCoordinates (v : Coordinates) : ∑ j : Index, v j • basisVector j = v := by
  classical
  funext i
  simp [basisVector, Pi.single_apply, Finset.sum_apply, Pi.smul_apply, mul_ite]

theorem parabolicJacComp {f g : Coordinates → Coordinates} {x : Coordinates}
    (hf : DifferentiableAt ℝ f (g x)) (hg : DifferentiableAt ℝ g x) :
    jacobian (f ∘ g) x = jacobian f (g x) * jacobian g x := by
  ext i j
  change (fderiv ℝ (f ∘ g) x) (basisVector j) i =
    ∑ k : Index, (fderiv ℝ f (g x)) (basisVector k) i * (fderiv ℝ g x) (basisVector j) k
  rw [fderiv_comp x hf hg, ContinuousLinearMap.comp_apply]
  let v := (fderiv ℝ g x) (basisVector j)
  change (fderiv ℝ f (g x)) v i = ∑ k : Index, (fderiv ℝ f (g x)) (basisVector k) i * v k
  conv_lhs => rw [← expandCoordinates v]
  simp [map_sum, Finset.sum_apply, Pi.smul_apply, mul_comm]

private theorem parabolicJacId (x : Coordinates) : jacobian id x = 1 := by
  classical
  ext i j
  simp [jacobian, basisVector, Pi.single_apply, Matrix.one_apply]

private theorem parabolicJacCongr {f g : Coordinates → Coordinates} {x : Coordinates}
    (h : f =ᶠ[𝓝 x] g) : jacobian f x = jacobian g x := by
  ext i j
  change (fderiv ℝ f x) (basisVector j) i = (fderiv ℝ g x) (basisVector j) i
  rw [h.fderiv_eq]

private theorem ambientDecode_differentiableAt {a : Labels} {x : Coordinates}
    (hx : x ∈ ambientDomain a) : DifferentiableAt ℝ (ambientDecode a) x :=
  ((ambientDecode_smooth a x hx).contDiffAt ((ambientDomain_open a).mem_nhds hx)).differentiableAt (by simp)

theorem ambientJac_encode_decode (a : Labels) {x : Coordinates} (hx : x ∈ ambientDomain a) :
    jacobian (ambientEncode a) (ambientDecode a x) * jacobian (ambientDecode a) x = 1 := by
  have h : (ambientEncode a ∘ ambientDecode a) =ᶠ[𝓝 x] id :=
    ((ambientDomain_open a).eventually_mem hx).mono fun y hy => (ambientChart a).right_inv hy
  rw [← parabolicJacComp ((ambientEncode_smooth a).differentiable (by simp) _)
      (ambientDecode_differentiableAt hx), parabolicJacCongr h, parabolicJacId]

theorem ambientJac_decode_encode (a : Labels) (x : Coordinates) :
    jacobian (ambientDecode a) (ambientEncode a x) * jacobian (ambientEncode a) x = 1 := by
  have h : (ambientDecode a ∘ ambientEncode a) =ᶠ[𝓝 x] id :=
    Filter.Eventually.of_forall fun y => (ambientChart a).left_inv (mem_univ y)
  have hx : ambientEncode a x ∈ ambientDomain a := (ambientChart a).map_source (mem_univ x)
  rw [← parabolicJacComp (ambientDecode_differentiableAt hx)
      ((ambientEncode_smooth a).differentiable (by simp) _), parabolicJacCongr h, parabolicJacId]

theorem ambientJac_unit (a : Labels) (x : Coordinates) :
    IsUnit (Matrix.det (jacobian (ambientEncode a) x)) := by
  have h := congrArg Matrix.det (ambientJac_decode_encode a x)
  rw [Matrix.det_mul, Matrix.det_one] at h
  exact IsUnit.of_mul_eq_one_right _ h

def metric (a : Labels) : LorentzMetric :=
  pullbackMetric (ambientEncode a) (ambientEncode_smooth a) (ambientJac_unit a)

theorem exterior_flat (a : Labels) {x : Coordinates} (hx : x ∈ ambientDomain a) :
    pullback (ambientDecode a) (metric a) x = minkowski := by
  let A := jacobian (ambientEncode a) (ambientDecode a x)
  let D := jacobian (ambientDecode a) x
  change (D.transpose * ((A.transpose * minkowski) * A)) * D = minkowski
  calc
    _ = (A * D).transpose * minkowski * (A * D) := by simp [Matrix.transpose_mul, Matrix.mul_assoc]
    _ = _ := by
      have h : A * D = 1 := ambientJac_encode_decode a hx
      simp [h]

theorem metric_exact_end (a : Labels) : HasAsymptoticallyFlatEnd (metric a) :=
  hasRegisteredEnd (metric a) (ambientChart a).symm (ambientDecode_smooth a)
    (ambientEncode_smooth a).contDiffOn (fun p _ hp => exactWedge a p hp) (fun _ hx => exterior_flat a hx)

theorem metric_finiteLocalDependence : FiniteLocalDependence metric := by
  intro x
  obtain ⟨n, hnear⟩ := labelCut_finite (base x)
  have hdep := smooth_base.continuous.continuousAt.tendsto.eventually hnear
  obtain ⟨U, hUdep, hUopen, hx⟩ := mem_nhds_iff.mp hdep
  refine ⟨U, hUopen, hx, {n}, ?_⟩
  intro a b hab y hy
  have hEncode : ambientEncode a =ᶠ[𝓝 y] ambientEncode b := by
    filter_upwards [hUopen.eventually_mem hy] with z hz
    exact congrArg standard (encode_congr (hUdep hz a b (hab n (Finset.mem_singleton_self n))))
  change pullbackComponents (ambientEncode a) y = pullbackComponents (ambientEncode b) y
  simp only [pullbackComponents, parabolicJacCongr hEncode]

theorem metric_continuous : Continuous metric :=
  continuous_of_finiteLocalDependence metric_finiteLocalDependence

end PC42.Parabolic
