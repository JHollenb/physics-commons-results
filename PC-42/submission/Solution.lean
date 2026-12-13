/- Independent Lean solution of PC-42, using the registered coordinate convention.
   The separately pinned audited submission is used to cross-check the interface. -/
import Mathlib
section RegisteredCoordinateDefinitions
/- The PC-42 coordinate interface, expressed here for a standalone submission.
   The problem and coordinate convention are from OpenRSI Physics Commons. -/

open scoped ContDiff Manifold Matrix.Norms.Elementwise

noncomputable section
namespace PC000042

abbrev Index := Fin 4
abbrev Coordinates := Index → ℝ
abbrev MetricMatrix := Matrix Index Index ℝ

def minkowski : MetricMatrix := Matrix.diagonal fun i => if i = 0 then -1 else 1

structure LorentzMetric where
  components : Coordinates → MetricMatrix
  smooth : ContDiff ℝ ∞ components
  lorentzian (p : Coordinates) : ∃ J : MetricMatrix,
    IsUnit J.det ∧ J.transpose * minkowski * J = components p

def LorentzMetric.derivative (n : ℕ) (g : LorentzMetric) :
    C(Coordinates, Coordinates [×n]→L[ℝ] MetricMatrix) :=
  ⟨iteratedFDeriv ℝ n g.components, g.smooth.continuous_iteratedFDeriv (by simp)⟩

instance : TopologicalSpace LorentzMetric :=
  TopologicalSpace.induced (fun g n => g.derivative n) inferInstance

def basisVector (i : Index) : Coordinates := Pi.single i 1

def coordinateDerivative (u : Coordinates → ℝ) (i : Index) (p : Coordinates) : ℝ :=
  fderiv ℝ u p (basisVector i)

def pullback (f : Coordinates → Coordinates) (g : LorentzMetric) (p : Coordinates) : MetricMatrix :=
  let D : MetricMatrix := fun i j => fderiv ℝ f p (basisVector j) i
  D.transpose * g.components (f p) * D

def DiffeomorphEquivalent (g h : LorentzMetric) : Prop :=
  ∃ ψ : Coordinates ≃ₘ[ℝ] Coordinates, pullback ψ h = g.components

def christoffel (g : LorentzMetric) (k i j : Index) (p : Coordinates) : ℝ :=
  (1 / 2 : ℝ) * ∑ m : Index, (g.components p)⁻¹ k m *
    (coordinateDerivative (fun z => g.components z m j) i p +
      coordinateDerivative (fun z => g.components z m i) j p -
      coordinateDerivative (fun z => g.components z i j) m p)

def ricci (g : LorentzMetric) (i j : Index) (p : Coordinates) : ℝ :=
  ∑ m : Index, (coordinateDerivative (christoffel g m i j) m p -
      coordinateDerivative (christoffel g m i m) j p +
      ∑ n : Index, (christoffel g m m n p * christoffel g n i j p -
        christoffel g m j n p * christoffel g n i m p))

def spatialRadius (p : Coordinates) : ℝ := Real.sqrt (∑ i : Fin 3, p i.succ ^ 2)

def HasAsymptoticallyFlatEnd (g : LorentzMetric) : Prop :=
  ∃ e : OpenPartialHomeomorph Coordinates Coordinates, ∃ r s α : ℝ, ∃ K : ℝ → ℝ,
    0 < r ∧ 0 < s ∧ 1/2 < α ∧ α < 1 ∧ (∀ t, 0 < K t) ∧
    ContDiffOn ℝ ∞ e e.source ∧ ContDiffOn ℝ ∞ e.symm e.target ∧
    let h := pullback e g
    ∀ p : Coordinates, r ≤ spatialRadius p → |p 0| ≤ s * spatialRadius p →
      let C := K (p 0)
      p ∈ e.source ∧
      (∀ i j : Index, ∀ n : ℕ, n ≤ 3 → ∀ axes : Fin n → Index,
        |iteratedFDeriv ℝ n (fun z => h z i j - minkowski i j) p
          (fun k => basisVector (axes k))| ≤ C * (1 + spatialRadius p) ^ (-α - (n : ℝ))) ∧
      (∀ i j : Index, |h p i j| + |(h p)⁻¹ i j| ≤ C) ∧
      h p 0 0 ≤ -C⁻¹ ∧ (h p)⁻¹ 0 0 ≤ -C⁻¹ ∧
      ∀ v : Fin 3 → ℝ, C⁻¹ * (∑ i : Fin 3, v i ^ 2) ≤
        ∑ i : Fin 3, ∑ j : Fin 3, h p i.succ j.succ * v i * v j

def asymptoticallyFlat : Set LorentzMetric := {g | HasAsymptoticallyFlatEnd g}

def asymptoticallyFlatVacuum : Set LorentzMetric :=
  {g ∈ asymptoticallyFlat | ∀ i j : Index, ∀ p : Coordinates, ricci g i j p = 0}

structure PolishAction where
  G : Type
  X : Type
  [groupG : Group G]
  [topologyG : TopologicalSpace G]
  [topologyX : TopologicalSpace X]
  [action : MulAction G X]
  topologicalGroup : IsTopologicalGroup G
  polishG : PolishSpace G
  polishX : PolishSpace X
  continuousAction : ContinuousSMul G X

attribute [instance] PolishAction.groupG PolishAction.topologyG PolishAction.topologyX PolishAction.action

def PolishAction.GenericallyErgodic (A : PolishAction) : Prop :=
  (∃ x : A.X, Dense (MulAction.orbit A.G x)) ∧ ∀ x : A.X, IsMeagre (MulAction.orbit A.G x)

def Rich (S : Set LorentzMetric) : Prop :=
  ∃ A : PolishAction, A.GenericallyErgodic ∧ ∃ r : A.X → S,
    @Measurable _ _ (borel A.X) (borel S) r ∧
    ∀ x y, y ∈ MulAction.orbit A.G x ↔ DiffeomorphEquivalent (r x).1 (r y).1

end PC000042
end
end RegisteredCoordinateDefinitions
noncomputable section

section ModuleFullShift

open Set TopologicalSpace
open scoped Pointwise

namespace PC42

abbrev Configuration (G : Type) := G → Bool

variable {G : Type} [Group G]

instance shiftAction : MulAction G (Configuration G) where
  smul g x h := x (g⁻¹ * h)
  one_smul x := by
    funext h
    change x ((1 : G)⁻¹ * h) = x h
    simp
  mul_smul g k x := by
    funext h
    change x ((g * k)⁻¹ * h) = x (k⁻¹ * (g⁻¹ * h))
    simp [mul_assoc]

@[simp] theorem shift_apply (g : G) (x : Configuration G) (h : G) :
    (g • x) h = x (g⁻¹ * h) := rfl

instance continuousShift [TopologicalSpace G] [DiscreteTopology G] :
    ContinuousSMul G (Configuration G) where
  continuous_smul := by
    apply continuous_prod_of_discrete_left.mpr
    intro g
    exact continuous_pi fun h => continuous_apply (g⁻¹ * h)

omit [Group G] in
private theorem finitePattern {U : Set (Configuration G)} (hU : IsOpen U)
    {x : Configuration G} (hx : x ∈ U) :
    ∃ I : Finset G, ∀ y : Configuration G, (∀ i ∈ I, y i = x i) → y ∈ U := by
  obtain ⟨I, V, hV, hsub⟩ := isOpen_pi_iff.mp hU x hx
  refine ⟨I, fun y hy => hsub ?_⟩
  intro i hi
  rw [hy i hi]
  exact (hV i hi).2

instance shiftTransitive [Infinite G] : MulAction.IsTopologicallyTransitive G (Configuration G) where
  exists_smul_inter := by
    classical
    intro U V hU ⟨x, hx⟩ hV ⟨y, hy⟩
    obtain ⟨I, hI⟩ := finitePattern hU hx
    obtain ⟨J, hJ⟩ := finitePattern hV hy
    let forbidden := (J ×ˢ I).image fun pair => pair.1 * pair.2⁻¹
    obtain ⟨g, hg⟩ := forbidden.exists_notMem
    have hdisjoint (j : G) (hj : j ∈ J) : g⁻¹ * j ∉ I := by
      intro hi
      apply hg
      refine Finset.mem_image.mpr ⟨(j, g⁻¹ * j), Finset.mem_product.mpr ⟨hj, hi⟩, ?_⟩
      simp
    let z : Configuration G := fun h => if h ∈ I then x h else y (g * h)
    refine ⟨g, g • z, ⟨⟨z, hI z (fun i hi => ite_eq_left hi), rfl⟩, hJ _ ?_⟩⟩
    intro j hj
    simp [z, hdisjoint j hj]

theorem shiftDenseOrbit [Infinite G] [Countable G] [TopologicalSpace G] [DiscreteTopology G] :
    ∃ x : Configuration G, Dense (MulAction.orbit G x) := by
  let B := countableBasis (Configuration G)
  let reach (U : B) : Set (Configuration G) := ⋃ g : G, (fun x => g • x) ⁻¹' U.1
  have hopen (U : B) : IsOpen (reach U) :=
    isOpen_iUnion (fun g => (isOpen_of_mem_countableBasis U.2).preimage (continuous_const_smul g))
  have hdense (U : B) : Dense (reach U) :=
    (isOpen_of_mem_countableBasis U.2).dense_iUnion_preimage_smul G
      (nonempty_of_mem_countableBasis U.2)
  obtain ⟨x, hx⟩ := (dense_iInter_of_isOpen hopen hdense).nonempty
  refine ⟨x, dense_iff_inter_open.mpr ?_⟩
  intro V hV ⟨y, hy⟩
  obtain ⟨U, hU, _, hUV⟩ := (isBasis_countableBasis _).exists_subset_of_mem_open hy hV
  obtain ⟨g, hg⟩ := mem_iUnion.mp (mem_iInter.mp hx ⟨U, hU⟩)
  exact ⟨g • x, hUV hg, ⟨g, rfl⟩⟩

omit [Group G] in
private theorem singletonMeagre [Infinite G] (x : Configuration G) : IsMeagre ({x} : Set (Configuration G)) := by
  classical
  apply IsNowhereDense.isMeagre
  rw [isClosed_singleton.isNowhereDense_iff]
  apply eq_empty_iff_forall_notMem.mpr
  intro y hy
  have heq : y = x := mem_singleton_iff.mp (interior_subset hy)
  subst y
  obtain ⟨I, hI⟩ := finitePattern isOpen_interior hy
  obtain ⟨i, hi⟩ := I.exists_notMem
  let z : Configuration G := Function.update x i (!x i)
  have hz : z ∈ interior ({x} : Set (Configuration G)) := hI z (by
    intro j hj
    have hji : j ≠ i := fun e => hi (e ▸ hj)
    simp [z, Function.update_of_ne hji])
  have hzx : z = x := mem_singleton_iff.mp (interior_subset hz)
  have hbit := congrFun hzx i
  cases h : x i <;> simp [z, h] at hbit

theorem shiftMeagreOrbit [Infinite G] [Countable G] (x : Configuration G) :
    IsMeagre (MulAction.orbit G x) := by
  have horbit : MulAction.orbit G x = ⋃ g : G, {g • x} := by
    ext y
    simp [MulAction.mem_orbit_iff, eq_comm]
  rw [horbit]
  exact isMeagre_iUnion (fun g => singletonMeagre (g • x))

theorem freeGroupCountable : Countable (FreeGroup Bool) :=
  (show Function.Surjective (@FreeGroup.mk Bool) from Quot.mk_surjective).countable

theorem freeGroupInfinite : Infinite (FreeGroup Bool) := by
  let embed : Unit → Bool := fun _ => false
  have hinj : Function.Injective embed := fun x y _ => Subsingleton.elim x y
  exact Infinite.of_injective
    ((FreeGroup.map embed) ∘ FreeGroup.freeGroupUnitEquivInt.symm)
    ((FreeGroup.map_injective hinj).comp FreeGroup.freeGroupUnitEquivInt.symm.injective)

end PC42

end ModuleFullShift


section ModuleRegisteredBridge

open PC000042 Set Filter
open scoped ContDiff Matrix.Norms.Elementwise Topology


namespace PC42

private theorem minkowski_inverse : minkowski⁻¹ = minkowski := by
  refine Matrix.inv_eq_right_inv ?_
  simp only [minkowski, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
  congr
  funext i
  split <;> norm_num

private theorem minkowski_entry_bound (i j : Index) :
    |minkowski i j| + |minkowski⁻¹ i j| ≤ 2 := by
  rw [minkowski_inverse]
  by_cases hij : i = j
  · subst j
    simp only [minkowski, Matrix.diagonal_apply_eq]
    split <;> norm_num
  · simp [minkowski, hij]

private theorem minkowski_spatial_bound (w : Fin 3 → ℝ) :
    (2 : ℝ)⁻¹ * (∑ i : Fin 3, w i ^ 2) ≤
      ∑ i : Fin 3, ∑ j : Fin 3, minkowski i.succ j.succ * w i * w j := by
  simp [minkowski, Matrix.diagonal_apply, Fin.sum_univ_succ]
  nlinarith [sq_nonneg (w 0), sq_nonneg (w 1), sq_nonneg (w 2)]

/-- A smooth chart with an exactly Minkowskian spatial wedge satisfies the registered end test. -/
theorem hasRegisteredEnd (g : LorentzMetric) (e : OpenPartialHomeomorph Coordinates Coordinates)
    (he : ContDiffOn ℝ ∞ e e.source) (heInv : ContDiffOn ℝ ∞ e.symm e.target)
    (containsWedge : ∀ p, 1 ≤ spatialRadius p → |p 0| ≤ spatialRadius p / 2 → p ∈ e.source)
    (isMinkowski : Set.EqOn (pullback e g) (fun _ => minkowski) e.source) :
    HasAsymptoticallyFlatEnd g := by
  refine ⟨e, 1, 1/2, 3/4, fun _ => 2,
    by norm_num, by norm_num, by norm_num, by norm_num, fun _ => by norm_num,
    he, heInv, ?_⟩
  dsimp only
  intro p hr hp
  have hmem := containsWedge p hr (by linarith)
  refine ⟨hmem, ?_, ?_, ?_, ?_, ?_⟩
  · intro i j m _ axes
    have localZero : (fun q => pullback e g q i j - minkowski i j) =ᶠ[𝓝 p] (0 : Coordinates → ℝ) :=
      (e.open_source.eventually_mem hmem).mono fun q hq => by
        change pullback e g q i j - minkowski i j = 0
        rw [isMinkowski hq, sub_self]
    rw [(localZero.iteratedFDeriv (𝕜 := ℝ) m).self_of_nhds, iteratedFDeriv_zero]
    have hnonneg : 0 ≤ spatialRadius p := Real.sqrt_nonneg _
    simp only [Pi.zero_apply, zero_apply, abs_zero]
    positivity
  · intro i j
    rw [isMinkowski hmem]
    exact minkowski_entry_bound i j
  · rw [isMinkowski hmem]
    norm_num [minkowski]
  · rw [isMinkowski hmem, minkowski_inverse]
    norm_num [minkowski]
  · intro w
    rw [isMinkowski hmem]
    exact minkowski_spatial_bound w

abbrev TwoGeneratorGroup := FreeGroup Bool

local instance : TopologicalSpace TwoGeneratorGroup := ⊥
local instance : DiscreteTopology TwoGeneratorGroup := ⟨rfl⟩
local instance : Countable TwoGeneratorGroup := freeGroupCountable
local instance : Infinite TwoGeneratorGroup := freeGroupInfinite

private theorem configurationPolish : PolishSpace (Configuration TwoGeneratorGroup) := by
  let e : TwoGeneratorGroup ≃ ℕ := Classical.choice inferInstance
  let h : (Configuration TwoGeneratorGroup) ≃ₜ cantorSet :=
    (Homeomorph.piCongrLeft (Y := fun _ : ℕ => Bool) e).trans cantorSetHomeomorphNatToBool.symm
  have : PolishSpace cantorSet := isClosed_cantorSet.polishSpace
  exact h.isClosedEmbedding.polishSpace

def bernoulliSource : PolishAction where
  G := TwoGeneratorGroup
  X := Configuration TwoGeneratorGroup
  topologicalGroup := inferInstance
  polishG := inferInstance
  polishX := configurationPolish
  continuousAction := inferInstance

theorem bernoulliSource_genericallyErgodic : bernoulliSource.GenericallyErgodic :=
  ⟨shiftDenseOrbit, shiftMeagreOrbit⟩

/-- The exact registered conclusions follow from a continuous classification family. -/
theorem registeredRichFromGeometry
    (g : Configuration TwoGeneratorGroup → LorentzMetric) (continuousG : Continuous g)
    (hasEnd : ∀ a, HasAsymptoticallyFlatEnd (g a))
    (vacuum : ∀ a i j p, ricci (g a) i j p = 0)
    (classification : ∀ a b, b ∈ MulAction.orbit TwoGeneratorGroup a ↔
      DiffeomorphEquivalent (g a) (g b)) :
    Rich asymptoticallyFlat ∧ Rich asymptoticallyFlatVacuum := by
  let flatFamily (a : Configuration TwoGeneratorGroup) : asymptoticallyFlat := ⟨g a, hasEnd a⟩
  let vacuumFamily (a : Configuration TwoGeneratorGroup) : asymptoticallyFlatVacuum :=
    ⟨g a, hasEnd a, vacuum a⟩
  have flatContinuous : Continuous flatFamily := continuousG.subtype_mk _
  have vacuumContinuous : Continuous vacuumFamily := continuousG.subtype_mk _
  exact ⟨⟨bernoulliSource, bernoulliSource_genericallyErgodic, flatFamily,
      flatContinuous.borel_measurable, classification⟩,
    ⟨bernoulliSource, bernoulliSource_genericallyErgodic, vacuumFamily,
      vacuumContinuous.borel_measurable, classification⟩⟩

#print axioms hasRegisteredEnd
#print axioms bernoulliSource_genericallyErgodic
#print axioms registeredRichFromGeometry

end PC42

end ModuleRegisteredBridge


section ModuleFiniteDependence

open PC000042 Set Filter
open scoped Topology ContDiff Matrix.Norms.Elementwise

namespace PC42

/-- On each spatial neighbourhood only finitely many configuration coordinates are read. -/
def FiniteLocalDependence {I : Type} (g : (I → Bool) → LorentzMetric) : Prop :=
  ∀ x : Coordinates, ∃ U : Set Coordinates, IsOpen U ∧ x ∈ U ∧ ∃ S : Finset I,
    ∀ a b : I → Bool, (∀ i ∈ S, a i = b i) → Set.EqOn (g a).components (g b).components U

theorem continuous_of_finiteLocalDependence {I : Type} {g : (I → Bool) → LorentzMetric}
    (localDep : FiniteLocalDependence g) : Continuous g := by
  apply continuous_induced_rng.mpr
  apply continuous_pi
  intro n
  apply ContinuousMap.continuous_of_continuous_uncurry
  rw [continuous_iff_continuousAt]
  rintro ⟨a, x⟩
  obtain ⟨U, hU, hx, S, hagree⟩ := localDep x
  have nearU : ∀ᶠ z : (I → Bool) × Coordinates in 𝓝 (a, x), z.2 ∈ U :=
    continuous_snd.continuousAt.preimage_mem_nhds (hU.mem_nhds hx)
  have nearPattern : ∀ᶠ z : (I → Bool) × Coordinates in 𝓝 (a, x), ∀ i ∈ S, z.1 i = a i := by
    rw [S.eventually_all]
    intro i _
    have hct : ContinuousAt (fun z : (I → Bool) × Coordinates => z.1 i) (a, x) :=
      ((continuous_apply i).comp continuous_fst).continuousAt
    exact hct.preimage_mem_nhds ((isOpen_discrete ({a i} : Set Bool)).mem_nhds rfl)
  have heq : (fun z : (I → Bool) × Coordinates => (g z.1).derivative n z.2) =ᶠ[𝓝 (a, x)]
      fun z => (g a).derivative n z.2 := by
    filter_upwards [nearU, nearPattern] with z hz hS
    have hcomponents : (g z.1).components =ᶠ[𝓝 z.2] (g a).components :=
      (hU.eventually_mem hz).mono (fun _ hw => hagree _ _ hS hw)
    exact (hcomponents.iteratedFDeriv (𝕜 := ℝ) n).self_of_nhds
  exact (((g a).derivative n).continuous.comp continuous_snd).continuousAt.congr heq.symm

#print axioms continuous_of_finiteLocalDependence

end PC42

end ModuleFiniteDependence


section ModuleFlatPullback

open scoped ContDiff Manifold Matrix.Norms.Elementwise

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

end ModuleFlatPullback


section ModuleAffineRigidity

open Set Filter
open scoped ContDiff Topology Manifold Matrix.Norms.Elementwise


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

end ModuleAffineRigidity


section ModuleCutRigidity

/-!
# Translation rigidity from future-null support infima

The geometric part of the PC-42 cut argument only needs the following small fact.  If
every future null functional has infimum zero on each removed set, an affine map carrying
one removed set to another cannot have a nonzero translation, provided its Lorentz part
pulls a future null functional back to a positive multiple of another one.

`InfZero` is deliberately stated without `sInf`: it is the lower-bound-plus-approximation
form of “the infimum is zero”, and is easier to transport through an affine map.
-/

open Set


namespace PC42
namespace CutRigidity

def InfZero (S : Set ℝ) : Prop :=
  (∀ y ∈ S, 0 ≤ y) ∧ ∀ ε : ℝ, 0 < ε → ∃ y ∈ S, y < ε

theorem infZero_affine_translation
    {S T : Set ℝ} {r c : ℝ} (hr : 0 < r)
    (hS : InfZero S) (hT : InfZero T)
    (hEq : T = (fun y : ℝ => r * y + c) '' S) :
    c = 0 := by
  have hc_nonneg : 0 ≤ c := by
    by_contra h
    have hc : c < 0 := lt_of_not_ge h
    let ε : ℝ := (-c) / (2 * r)
    have hε : 0 < ε := by
      dsimp [ε]
      exact div_pos (neg_pos.mpr hc) (mul_pos (by norm_num) hr)
    obtain ⟨y, hyS, hy⟩ := hS.2 ε hε
    have hyT : r * y + c ∈ T := by
      rw [hEq]
      exact ⟨y, hyS, rfl⟩
    have hmul : r * y < -c / 2 := by
      have hy' : y < (-c) / (2 * r) := by simpa [ε] using hy
      have hmul' := mul_lt_mul_of_pos_left hy' hr
      have hcancel : r * ((-c) / (2 * r)) = -c / 2 := by
        field_simp
      simpa [hcancel] using hmul'
    have hnonneg := hT.1 (r * y + c) hyT
    dsimp [ε] at hy
    linarith
  have hc_nonpos : c ≤ 0 := by
    by_contra h
    have hc : 0 < c := lt_of_not_ge h
    obtain ⟨z, hzT, hz⟩ := hT.2 (c / 2) (by positivity)
    rw [hEq] at hzT
    obtain ⟨y, hyS, rfl⟩ := hzT
    have hy_nonneg := hS.1 y hyS
    have hcy : c ≤ r * y + c := by
      nlinarith
    linarith
  exact le_antisymm hc_nonpos hc_nonneg

theorem image_nullForm_affine
    {V Λ : Type} [Add V] (forms : Λ → V → ℝ)
    {C C' : Set V} {L : V → V} {a : V}
    {ell mu : Λ} {r : ℝ}
    (hEq : C' = (fun p : V => L p + a) '' C)
    (hpull : ∀ p : V, forms ell (L p + a) = r * forms mu p + forms ell a) :
    forms ell '' C' = (fun y : ℝ => r * y + forms ell a) '' (forms mu '' C) := by
  rw [hEq]
  ext z
  constructor
  · rintro ⟨q, ⟨p, hp, rfl⟩, rfl⟩
    refine ⟨forms mu p, ⟨p, hp, rfl⟩, ?_⟩
    exact (hpull p).symm
  · rintro ⟨y, ⟨p, hp, rfl⟩, rfl⟩
    refine ⟨L p + a, ⟨p, hp, rfl⟩, ?_⟩
    exact hpull p

theorem translation_zero_of_null_infima
    {V Λ : Type} [AddCommGroup V] (forms : Λ → V → ℝ)
    {C C' : Set V} {L : V → V} {a : V}
    (hC : ∀ ell, InfZero (forms ell '' C))
    (hC' : ∀ ell, InfZero (forms ell '' C'))
    (hEq : C' = (fun p : V => L p + a) '' C)
    (hpull : ∀ ell, ∃ mu r, 0 < r ∧
      ∀ p : V, forms ell (L p + a) = r * forms mu p + forms ell a)
    (separates : (∀ ell, forms ell a = 0) → a = 0) :
    a = 0 := by
  apply separates
  intro ell
  obtain ⟨mu, r, hr, hpull'⟩ := hpull ell
  apply infZero_affine_translation hr (hC mu) (hC' ell)
  exact image_nullForm_affine forms hEq hpull'

end CutRigidity

/-!
## Concrete Minkowski support calculation

The following uses the standard spatial Euclidean norm.  The six axis directions are
enough to separate a translation, while the statements are phrased for every unit
future-null direction because that is exactly what an orthochronous Lorentz map acts on.
-/

namespace CutRigidity

abbrev Spatial := EuclideanSpace ℝ (Fin 3)
abbrev Event := ℝ × Spatial

def nullForm (ω : Spatial) (p : Event) : ℝ :=
  p.1 - inner ℝ ω p.2

def futureCone : Set Event :=
  {p | 0 < p.1 ∧ ‖p.2‖ < p.1}

def hyperboloid (M : ℝ) : Set Event :=
  {p | 0 < p.1 ∧ p.1 ^ 2 - ‖p.2‖ ^ 2 = M ^ 2}

def boostPoint (M : ℝ) (ω : Spatial) (n : ℕ) : Event :=
  let r : ℝ := n
  (M * (r + r⁻¹) / 2, (M * (r - r⁻¹) / 2) • ω)

theorem nullForm_nonneg_of_future
    {p : Event} (hp : p ∈ futureCone) {ω : Spatial} (hω : ‖ω‖ = 1) :
    0 ≤ nullForm ω p := by
  have hinner : inner ℝ ω p.2 ≤ ‖ω‖ * ‖p.2‖ := real_inner_le_norm ω p.2
  have hinner' : inner ℝ ω p.2 ≤ ‖p.2‖ := by simpa [hω] using hinner
  have hlt : inner ℝ ω p.2 < p.1 := lt_of_le_of_lt hinner' hp.2
  dsimp [nullForm]
  linarith

theorem boostPoint_mem_hyperboloid
    {M : ℝ} (hM : 0 < M) {ω : Spatial} (hω : ‖ω‖ = 1)
    {n : ℕ} (hn : 0 < n) :
    boostPoint M ω n ∈ hyperboloid M := by
  let r : ℝ := n
  have hr : 0 < r := by
    dsimp [r]
    exact_mod_cast hn
  have hr0 : r ≠ 0 := ne_of_gt hr
  dsimp [boostPoint, hyperboloid]
  constructor
  · have hinv : 0 < r⁻¹ := inv_pos.mpr hr
    positivity
  · rw [norm_smul, hω, mul_one, Real.norm_eq_abs, sq_abs]
    field_simp [hr0]
    ring

theorem nullForm_boostPoint
    {M : ℝ} {ω : Spatial} (hω : ‖ω‖ = 1) {n : ℕ} (hn : 0 < n) :
    nullForm ω (boostPoint M ω n) = M / (n : ℝ) := by
  let r : ℝ := n
  have hr : (n : ℝ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hn)
  dsimp [nullForm, boostPoint]
  rw [real_inner_smul_right, real_inner_self_eq_norm_sq, hω]
  field_simp [hr]
  ring

theorem infZero_nullForm_of_future_cut
    {M : ℝ} (hM : 0 < M) {C : Set Event}
    (hCfuture : C ⊆ futureCone)
    (hChyper : hyperboloid M ⊆ C)
    {ω : Spatial} (hω : ‖ω‖ = 1) :
    InfZero (nullForm ω '' C) := by
  constructor
  · intro y hy
    obtain ⟨p, hp, rfl⟩ := hy
    exact nullForm_nonneg_of_future (hCfuture hp) hω
  · intro ε hε
    obtain ⟨n, hn⟩ := exists_nat_gt (M / ε)
    have hn0 : 0 < (n : ℝ) := by
      have hratio : 0 < M / ε := div_pos hM hε
      exact lt_trans hratio hn
    have hnNat : 0 < n := by exact_mod_cast hn0
    have hpH : boostPoint M ω n ∈ hyperboloid M :=
      boostPoint_mem_hyperboloid hM hω hnNat
    have hpC : boostPoint M ω n ∈ C := hChyper hpH
    refine ⟨nullForm ω (boostPoint M ω n), ⟨_, hpC, rfl⟩, ?_⟩
    rw [nullForm_boostPoint hω hnNat]
    apply (div_lt_iff₀ hn0).2
    have hmul : M < ε * (n : ℝ) := by
      have := (div_lt_iff₀ hε).mp hn
      simpa [mul_comm] using this
    exact hmul

abbrev UnitDirection := {ω : Spatial // ‖ω‖ = 1}

def unitNullForm (ω : UnitDirection) (p : Event) : ℝ :=
  nullForm ω.1 p

def axisDirection (q : Fin 3 × Bool) : Spatial :=
  if q.2 then EuclideanSpace.single q.1 1 else -EuclideanSpace.single q.1 1

theorem axisDirection_norm (q : Fin 3 × Bool) : ‖axisDirection q‖ = 1 := by
  unfold axisDirection
  split
  · rw [EuclideanSpace.norm_eq]
    simp
  · rw [norm_neg, EuclideanSpace.norm_eq]
    simp

theorem unitForms_separate {a : Event}
    (h : ∀ ω : UnitDirection, unitNullForm ω a = 0) :
    a = 0 := by
  have hplus (i : Fin 3) :
      a.1 - a.2 i = 0 := by
    have hi : unitNullForm
        ⟨EuclideanSpace.single i 1, by
          rw [EuclideanSpace.norm_eq]
          simp⟩ a = 0 := h _
    simpa [unitNullForm, nullForm, EuclideanSpace.inner_single_left] using hi
  have hminus (i : Fin 3) :
      a.1 + a.2 i = 0 := by
    have hi : unitNullForm
        ⟨-EuclideanSpace.single i 1, by
          rw [norm_neg, EuclideanSpace.norm_eq]
          simp⟩ a = 0 := h _
    simpa [unitNullForm, nullForm, inner_neg_left, EuclideanSpace.inner_single_left] using hi
  have ht : a.1 = 0 := by
    nlinarith [hplus 0, hminus 0]
  apply Prod.ext
  · exact ht
  · ext i
    change a.2.ofLp i = 0
    nlinarith [hplus i, hminus i]

theorem unitNullForm_infZero_of_future_cut
    {M : ℝ} (hM : 0 < M) {C : Set Event}
    (hCfuture : C ⊆ futureCone)
    (hChyper : hyperboloid M ⊆ C) :
    ∀ ω : UnitDirection, InfZero (unitNullForm ω '' C) := by
  intro ω
  exact infZero_nullForm_of_future_cut hM hCfuture hChyper ω.property

theorem origin_zero_of_future_null_rigidity
    {M : ℝ} (hM : 0 < M) {C C' : Set Event}
    (hCfuture : C ⊆ futureCone) (hChyper : hyperboloid M ⊆ C)
    (hC'future : C' ⊆ futureCone) (hC'hyper : hyperboloid M ⊆ C')
    {L : Event → Event} {a : Event}
    (hEq : C' = (fun p : Event => L p + a) '' C)
    (hpull : ∀ ω : UnitDirection, ∃ μ r, 0 < r ∧
      ∀ p : Event,
        unitNullForm ω (L p + a) = r * unitNullForm μ p + unitNullForm ω a) :
    a = 0 := by
  apply translation_zero_of_null_infima unitNullForm
    (unitNullForm_infZero_of_future_cut hM hCfuture hChyper)
    (unitNullForm_infZero_of_future_cut hM hC'future hC'hyper)
    hEq hpull
  exact unitForms_separate

def minkowskiB (p q : Event) : ℝ :=
  p.1 * q.1 - inner ℝ p.2 q.2

def causalFuture : Set Event :=
  {p | 0 ≤ p.1 ∧ ‖p.2‖ ≤ p.1}

theorem nullVector_causal (ω : UnitDirection) :
    (1, ω.1) ∈ causalFuture := by
  constructor
  · norm_num
  · simp [ω.property]

theorem nullVector_isNull (ω : UnitDirection) :
    minkowskiB (1, ω.1) (1, ω.1) = 0 := by
  dsimp [minkowskiB]
  rw [real_inner_self_eq_norm_sq, ω.property]
  norm_num

theorem nullForm_eq_minkowskiB (ω : Spatial) (p : Event) :
    nullForm ω p = minkowskiB (1, ω) p := by
  simp [nullForm, minkowskiB]

theorem lorentz_null_pullback
    (L : Event ≃ₗ[ℝ] Event)
    (preserves : ∀ p q, minkowskiB (L p) (L q) = minkowskiB p q)
    (future_iff : ∀ p, L p ∈ causalFuture ↔ p ∈ causalFuture)
    (ω : UnitDirection) :
    ∃ μ : UnitDirection, ∃ r : ℝ, 0 < r ∧
      ∀ p : Event, unitNullForm ω (L p) = r * unitNullForm μ p := by
  let n : Event := (1, ω.1)
  let q : Event := L.symm n
  have hLq : L q = n := by
    dsimp [q]
    simp
  have hnFuture : n ∈ causalFuture := nullVector_causal ω
  have hqFuture : q ∈ causalFuture := by
    apply (future_iff q).mp
    simpa [hLq] using hnFuture
  have hqNull : minkowskiB q q = 0 := by
    rw [← preserves q q, hLq]
    exact nullVector_isNull ω
  have hqNorm : ‖q.2‖ = q.1 := by
    have hqt : 0 ≤ q.1 := hqFuture.1
    have hqx : 0 ≤ ‖q.2‖ := norm_nonneg _
    dsimp [minkowskiB] at hqNull
    rw [real_inner_self_eq_norm_sq] at hqNull
    nlinarith
  have hqTime : 0 < q.1 := by
    have hqne : q ≠ 0 := by
      intro hzero
      have hnzero : n ≠ 0 := by
        intro hnzero
        have : (1 : ℝ) = 0 := by simpa [n] using congrArg Prod.fst hnzero
        norm_num at this
      apply hnzero
      rw [← hLq, hzero]
      simp
    by_contra hnot
    have hzero : q.1 = 0 := le_antisymm (le_of_not_gt hnot) hqFuture.1
    have hqzero : q = 0 := by
      apply Prod.ext
      · change q.1 = 0
        exact hzero
      · exact norm_eq_zero.mp (by simpa [hzero] using hqNorm)
    exact hqne hqzero
  let r : ℝ := q.1
  let μ : UnitDirection :=
    ⟨(r⁻¹) • q.2, by
      have hr : 0 < r := by dsimp [r]; exact hqTime
      rw [norm_smul, hqNorm, norm_inv, Real.norm_eq_abs, abs_of_pos hr]
      dsimp [r]
      field_simp [ne_of_gt hqTime]⟩
  refine ⟨μ, r, hqTime, ?_⟩
  intro p
  have hB : minkowskiB n (L p) = minkowskiB q p := by
    rw [← hLq]
    exact preserves q p
  have hqform : minkowskiB q p = r * unitNullForm μ p := by
    dsimp [minkowskiB, r, μ, unitNullForm, nullForm]
    rw [real_inner_smul_left]
    field_simp [ne_of_gt hqTime]
  change nullForm ω.1 (L p) = r * unitNullForm μ p
  calc
    nullForm ω.1 (L p) = minkowskiB (1, ω.1) (L p) := nullForm_eq_minkowskiB _ _
    _ = minkowskiB n (L p) := by rfl
    _ = minkowskiB q p := hB
    _ = r * unitNullForm μ p := hqform

theorem unitNullForm_add (ω : UnitDirection) (p a : Event) :
    unitNullForm ω (p + a) = unitNullForm ω p + unitNullForm ω a := by
  simp [unitNullForm, nullForm, inner_add_right]
  ring

theorem origin_zero_of_orthochronous_lorentz
    {M : ℝ} (hM : 0 < M) {C C' : Set Event}
    (hCfuture : C ⊆ futureCone) (hChyper : hyperboloid M ⊆ C)
    (hC'future : C' ⊆ futureCone) (hC'hyper : hyperboloid M ⊆ C')
    (L : Event ≃ₗ[ℝ] Event)
    (preserves : ∀ p q, minkowskiB (L p) (L q) = minkowskiB p q)
    (future_iff : ∀ p, L p ∈ causalFuture ↔ p ∈ causalFuture)
    {a : Event}
    (hEq : C' = (fun p : Event => L p + a) '' C) :
    a = 0 := by
  apply origin_zero_of_future_null_rigidity hM hCfuture hChyper hC'future hC'hyper hEq
  intro ω
  obtain ⟨μ, r, hr, hpull⟩ := lorentz_null_pullback L preserves future_iff ω
  refine ⟨μ, r, hr, ?_⟩
  intro p
  rw [unitNullForm_add]
  exact congrArg (fun z : ℝ => z + unitNullForm ω a) (hpull p)

end CutRigidity
end PC42

end ModuleCutRigidity


section ModuleParabolicChart

open PC000042 Set Filter
open scoped ContDiff Topology

namespace PC42.Parabolic

/-- Null coordinates `(u,v,y,z)` are kept in this order. The second coordinate is the fibre. -/
def base (x : Coordinates) : Fin 3 → ℝ := ![x 0, x 2, x 3]
def fibre (x : Coordinates) (v : ℝ) : Coordinates := ![x 0, v, x 2, x 3]

@[simp] theorem fibre_zero (x : Coordinates) (v : ℝ) : fibre x v 0 = x 0 := rfl
@[simp] theorem fibre_one (x : Coordinates) (v : ℝ) : fibre x v 1 = v := rfl
@[simp] theorem fibre_two (x : Coordinates) (v : ℝ) : fibre x v 2 = x 2 := rfl
@[simp] theorem fibre_three (x : Coordinates) (v : ℝ) : fibre x v 3 = x 3 := rfl
@[simp] theorem base_fibre (x : Coordinates) (v : ℝ) : base (fibre x v) = base x := rfl
@[simp] theorem fibre_self (x : Coordinates) : fibre x (x 1) = x := by
  funext i; fin_cases i <;> rfl
@[simp] theorem fibre_fibre (x : Coordinates) (v w : ℝ) : fibre (fibre x v) w = fibre x w := rfl

private theorem smooth_coord (i : Index) : ContDiff ℝ ∞ (fun x : Coordinates => x i) :=
  contDiff_apply ℝ (fun _ : Index => ℝ) i

theorem smooth_base : ContDiff ℝ ∞ base := by
  apply contDiff_pi.mpr; intro i
  fin_cases i <;> exact smooth_coord _

theorem smooth_fibre : ContDiff ℝ ∞ (fun p : Coordinates × ℝ => fibre p.1 p.2) := by
  apply contDiff_pi.mpr; intro i
  fin_cases i
  · change ContDiff ℝ ∞ (fun p : Coordinates × ℝ => p.1 0)
    exact (smooth_coord 0).comp contDiff_fst
  · exact contDiff_snd
  · change ContDiff ℝ ∞ (fun p : Coordinates × ℝ => p.1 2)
    exact (smooth_coord 2).comp contDiff_fst
  · change ContDiff ℝ ∞ (fun p : Coordinates × ℝ => p.1 3)
    exact (smooth_coord 3).comp contDiff_fst

def slack (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : ℝ := cut (base x) - x 0 * x 1
def domain (cut : (Fin 3 → ℝ) → ℝ) : Set Coordinates := {x | x 0 < 0 ∨ 0 < slack cut x}

theorem domain_mem {cut : (Fin 3 → ℝ) → ℝ} (positiveCut : ∀ p, 0 < cut p) (x : Coordinates) :
    x ∈ domain cut ↔ x 0 ≤ 0 ∨ 0 < slack cut x := by
  constructor
  · rintro (h | h)
    · exact Or.inl h.le
    · exact Or.inr h
  · rintro (h | h)
    · rcases h.lt_or_eq with hneg | hzero
      · exact Or.inl hneg
      · exact Or.inr (by simpa [slack, hzero] using positiveCut (base x))
    · exact Or.inr h

theorem smooth_slack {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) :
    ContDiff ℝ ∞ (slack cut) :=
  (hcut.comp smooth_base).sub ((smooth_coord 0).mul (smooth_coord 1))

theorem domain_open {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) : IsOpen (domain cut) :=
  (isOpen_lt (smooth_coord 0).continuous continuous_const).union
    (isOpen_lt continuous_const (smooth_slack hcut).continuous)

private def glue (x : Coordinates) : ℝ := expNegInvGlue (x 0)
private def discriminant (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : ℝ :=
  slack cut x ^ 2 + 4 * x 0 * glue x
private def radius (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : ℝ :=
  (slack cut x + Real.sqrt (discriminant cut x)) / 2

/-- A global chart for the subgraph in the null fibre, with identity fibres for `u ≤ 0`. -/
def encode (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : Coordinates :=
  fibre x (x 1 - glue x / radius cut x)

def decode (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : Coordinates :=
  fibre x (x 1 + glue x / slack cut x)

theorem encode_congr {cut cut' : (Fin 3 → ℝ) → ℝ} {x : Coordinates}
    (h : cut (base x) = cut' (base x)) : encode cut x = encode cut' x := by
  simp [encode, radius, discriminant, slack, h]

theorem encode_fixed {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : x 0 ≤ 0) : encode cut x = x := by
  simp [encode, glue, expNegInvGlue.zero_of_nonpos hx]

theorem decode_fixed {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : x 0 ≤ 0) : decode cut x = x := by
  simp [decode, glue, expNegInvGlue.zero_of_nonpos hx]

private theorem discriminant_pos {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : 0 < x 0) :
    0 < discriminant cut x := by
  unfold discriminant glue
  exact add_pos_of_nonneg_of_pos (sq_nonneg _) (by positivity [expNegInvGlue.pos_of_pos hx])

private theorem radius_quad {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : 0 < x 0) :
    radius cut x ^ 2 - slack cut x * radius cut x = x 0 * glue x := by
  have hs := Real.sq_sqrt (le_of_lt (discriminant_pos (cut := cut) hx))
  unfold radius
  rw [show discriminant cut x = slack cut x ^ 2 + 4 * x 0 * glue x from rfl] at hs ⊢
  nlinarith only [hs]

private theorem radius_pos {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : 0 < x 0) :
    0 < radius cut x := by
  have hs := Real.sq_sqrt (le_of_lt (discriminant_pos (cut := cut) hx))
  have hg := expNegInvGlue.pos_of_pos hx
  have hprod := mul_pos hx hg
  have hs' : Real.sqrt (discriminant cut x)^2 = slack cut x ^ 2 + 4 * x 0 * glue x := hs
  have hsqr : (slack cut x)^2 < Real.sqrt (discriminant cut x)^2 := by
    have hprod' : 0 < x 0 * glue x := hprod
    nlinarith only [hs', hprod']
  have habs : |slack cut x| < Real.sqrt (discriminant cut x) := by
    apply (sq_lt_sq₀ (abs_nonneg _) (Real.sqrt_nonneg _)).mp
    rwa [sq_abs]
  have hn : -slack cut x < Real.sqrt (discriminant cut x) := (neg_le_abs _).trans_lt habs
  unfold radius
  linarith only [hn]

private theorem slack_encode {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : 0 < x 0) :
    slack cut (encode cut x) = radius cut x := by
  change cut (base x) - x 0 * (x 1 - glue x / radius cut x) = radius cut x
  have hquad := radius_quad (cut := cut) hx
  unfold slack at hquad
  field_simp [(radius_pos (cut := cut) hx).ne']
  nlinarith only [hquad]

theorem encode_mem {cut : (Fin 3 → ℝ) → ℝ} (positiveCut : ∀ p, 0 < cut p) (x : Coordinates) :
    encode cut x ∈ domain cut := by
  apply (domain_mem positiveCut _).mpr
  by_cases hx : x 0 ≤ 0
  · exact Or.inl hx
  · exact Or.inr (by rw [slack_encode (lt_of_not_ge hx)]; exact radius_pos (lt_of_not_ge hx))

theorem decode_encode (cut : (Fin 3 → ℝ) → ℝ) (x : Coordinates) : decode cut (encode cut x) = x := by
  by_cases hx : x 0 ≤ 0
  · rw [encode_fixed hx, decode_fixed hx]
  · rw [decode, slack_encode (lt_of_not_ge hx)]
    simp [encode, glue]

private theorem radius_decode {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates}
    (hu : 0 < x 0) (hd : 0 < slack cut x) : radius cut (decode cut x) = slack cut x := by
  let d := slack cut x
  let k := x 0 * glue x / d
  have hk : 0 ≤ k := div_nonneg (mul_nonneg hu.le (expNegInvGlue.nonneg _)) hd.le
  have hd' : 0 < d := hd
  have hdk : d * k = x 0 * glue x := by
    dsimp [k, d]
    field_simp [hd.ne']
  have hsl : slack cut (decode cut x) = d - k := by
    change cut (base x) - x 0 * (x 1 + glue x / d) = cut (base x) - x 0 * x 1 - x 0 * glue x / d
    ring
  have hdisc : discriminant cut (decode cut x) = (d+k)^2 := by
    rw [discriminant, hsl]
    change (d-k)^2 + 4 * x 0 * glue x = (d+k)^2
    nlinarith only [hdk]
  rw [radius, hsl, hdisc, Real.sqrt_sq (add_nonneg hd'.le hk)]
  ring

theorem encode_decode {cut : (Fin 3 → ℝ) → ℝ} {x : Coordinates} (hx : x ∈ domain cut) :
    encode cut (decode cut x) = x := by
  by_cases hu : x 0 ≤ 0
  · rw [decode_fixed hu, encode_fixed hu]
  · have hd : 0 < slack cut x := hx.resolve_left (fun h => hu h.le)
    rw [encode, radius_decode (lt_of_not_ge hu) hd]
    simp [decode, glue]

private theorem smooth_glue : ContDiff ℝ ∞ glue := expNegInvGlue.contDiff.comp (smooth_coord 0)

private theorem smooth_discriminant {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) :
    ContDiff ℝ ∞ (discriminant cut) :=
  ((smooth_slack hcut).pow 2).add ((contDiff_const.mul (smooth_coord 0)).mul smooth_glue)

theorem smooth_encode {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) (positiveCut : ∀ p, 0 < cut p) :
    ContDiff ℝ ∞ (encode cut) := by
  rw [contDiff_iff_contDiffAt]
  intro x
  by_cases hu : x 0 < 0
  · apply contDiffAt_id.congr_of_eventuallyEq
    have hnear : ∀ᶠ y : Coordinates in 𝓝 x, y 0 < 0 :=
      (continuous_apply 0).continuousAt.eventually_lt continuousAt_const hu
    exact hnear.mono (fun _ hy => encode_fixed hy.le)
  · have hrad : 0 < discriminant cut x := by
      rcases (le_of_not_gt hu).lt_or_eq with h | h
      · exact discriminant_pos h
      · simpa [discriminant, slack, ← h] using sq_pos_of_pos (positiveCut (base x))
    have happ : 0 < radius cut x := by
      rcases (le_of_not_gt hu).lt_or_eq with h | h
      · exact radius_pos h
      · have hs : 0 < slack cut x := by simpa [slack, ← h] using positiveCut (base x)
        exact div_pos (add_pos_of_pos_of_nonneg hs (Real.sqrt_nonneg _)) (by norm_num)
    have hRadius : ContDiffAt ℝ ∞ (radius cut) x :=
      ((smooth_slack hcut).contDiffAt.add ((smooth_discriminant hcut).contDiffAt.sqrt hrad.ne')).div
        contDiffAt_const (by norm_num)
    have hFibre := (smooth_coord 1).contDiffAt.sub (smooth_glue.contDiffAt.div hRadius happ.ne')
    exact smooth_fibre.contDiffAt.comp x (contDiffAt_id.prodMk hFibre)

theorem smooth_decode {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) :
    ContDiffOn ℝ ∞ (decode cut) (domain cut) := by
  intro x hx
  apply ContDiffAt.contDiffWithinAt
  rcases hx with hu | hs
  · apply contDiffAt_id.congr_of_eventuallyEq
    have hnear : ∀ᶠ y : Coordinates in 𝓝 x, y 0 < 0 :=
      (continuous_apply 0).continuousAt.eventually_lt continuousAt_const hu
    exact hnear.mono (fun _ hy => decode_fixed hy.le)
  · have hFibre := (smooth_coord 1).contDiffAt.add
      (smooth_glue.contDiffAt.div (smooth_slack hcut).contDiffAt hs.ne')
    exact smooth_fibre.contDiffAt.comp x (contDiffAt_id.prodMk hFibre)

def chart {cut : (Fin 3 → ℝ) → ℝ} (hcut : ContDiff ℝ ∞ cut) (positiveCut : ∀ p, 0 < cut p) :
    OpenPartialHomeomorph Coordinates Coordinates where
  toFun := encode cut
  invFun := decode cut
  source := univ
  target := domain cut
  map_source' := fun {_} _ => encode_mem positiveCut _
  map_target' := fun {_} _ => mem_univ _
  left_inv' := fun {_} _ => decode_encode cut _
  right_inv' := fun {_} h => encode_decode h
  continuousOn_toFun := (smooth_encode hcut positiveCut).continuous.continuousOn
  continuousOn_invFun := (smooth_decode hcut).continuousOn
  open_source := isOpen_univ
  open_target := domain_open hcut

end PC42.Parabolic

end ModuleParabolicChart


section ModuleParabolicProfile

open Set Filter
open scoped Topology ContDiff

namespace PC42.Parabolic

abbrev ProfilePoint := Fin 3 → ℝ
abbrev Labels := ℤ → Bool
abbrev Kind := Fin 5

def centre (i : Kind) : ProfilePoint :=
  ![if i = 3 then 9/8 else 1, (i.val : ℝ)/12, if i = 2 then 1/8 else 0]

def height (a : Labels) (n : ℤ) (i : Kind) : ℝ :=
  if i = 4 then (if a n then 2 else 1) else (i.val : ℝ) + 3

theorem height_pos (a : Labels) (n : ℤ) (i : Kind) : 0 < height a n i := by
  unfold height
  split <;> positivity

theorem height_le (a : Labels) (n : ℤ) (i : Kind) : height a n i ≤ 6 := by
  fin_cases i <;> cases h : a n <;> norm_num [height, h]

def squareDist (p c : ProfilePoint) : ℝ := ∑ j : Fin 3, (p j - c j)^2
def bump (i : Kind) (p : ProfilePoint) : ℝ :=
  expNegInvGlue (1 - 10000 * squareDist p (centre i)) / expNegInvGlue 1

theorem bump_nonneg (i : Kind) (p : ProfilePoint) : 0 ≤ bump i p :=
  div_nonneg (expNegInvGlue.nonneg _) (expNegInvGlue.nonneg _)

theorem bump_le_one (i : Kind) (p : ProfilePoint) : bump i p ≤ 1 := by
  have hs : 0 ≤ squareDist p (centre i) := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  apply (div_le_one (expNegInvGlue.pos_of_pos zero_lt_one)).mpr
  exact expNegInvGlue.monotone (by linarith)

@[simp] theorem bump_centre (i : Kind) : bump i (centre i) = 1 := by
  simp [bump, squareDist, (expNegInvGlue.pos_of_pos zero_lt_one).ne']

theorem bump_zero_of_coordinate (i : Kind) (p : ProfilePoint) (j : Fin 3)
    (hj : 1/100 ≤ |p j - centre i j|) : bump i p = 0 := by
  have hsq : (1/100 : ℝ)^2 ≤ (p j - centre i j)^2 := by
    rw [← sq_abs (p j - centre i j)]
    gcongr
  have hb : (p j - centre i j)^2 ≤ squareDist p (centre i) :=
    Finset.single_le_sum (f := fun k : Fin 3 => (p k - centre i k)^2)
      (fun k _ => sq_nonneg _) (Finset.mem_univ j)
  have hz : 1 - 10000 * squareDist p (centre i) ≤ 0 := by nlinarith only [hsq, hb]
  simp [bump, expNegInvGlue.zero_of_nonpos hz]

private theorem smooth_profile_coord (i : Fin 3) : ContDiff ℝ ∞ (fun p : ProfilePoint => p i) :=
  contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i

theorem smooth_bump (i : Kind) : ContDiff ℝ ∞ (bump i) := by
  unfold bump squareDist
  apply (expNegInvGlue.contDiff.comp ?_).div_const
  exact contDiff_const.sub (contDiff_const.mul (ContDiff.sum fun j _ =>
    ((smooth_profile_coord j).sub contDiff_const).pow 2))

def cell (s : ℝ) : ℤ := ⌊s + 1/2⌋
def cellPoint (n : ℤ) (p : ProfilePoint) : ProfilePoint := ![p 0, p 1 - n, p 2]
def cellProfile (a : Labels) (n : ℤ) (p : ProfilePoint) : ℝ :=
  ∑ i : Kind, height a n i * bump i (cellPoint n p)
def profile (a : Labels) (p : ProfilePoint) : ℝ := cellProfile a (cell (p 1)) p

theorem nonneg_profile (a : Labels) (p : ProfilePoint) : 0 ≤ profile a p := by
  unfold profile cellProfile
  exact Finset.sum_nonneg fun _ _ => mul_nonneg (height_pos _ _ _).le (bump_nonneg _ _)

theorem profile_le (a : Labels) (p : ProfilePoint) : profile a p ≤ 30 := by
  unfold profile cellProfile
  calc
    _ ≤ ∑ _i : Kind, (6 : ℝ) := by
      apply Finset.sum_le_sum
      intro i _
      calc
        _ ≤ height a (cell (p 1)) i * 1 :=
          mul_le_mul_of_nonneg_left (bump_le_one _ _) (height_pos _ _ _).le
        _ ≤ 6 := by simpa only [mul_one] using height_le a (cell (p 1)) i
    _ = 30 := by norm_num

private theorem smooth_cellPoint (n : ℤ) : ContDiff ℝ ∞ (cellPoint n) := by
  apply contDiff_pi.mpr; intro i
  fin_cases i
  · exact smooth_profile_coord 0
  · exact (smooth_profile_coord 1).sub contDiff_const
  · exact smooth_profile_coord 2

theorem smooth_cellProfile (a : Labels) (n : ℤ) : ContDiff ℝ ∞ (cellProfile a n) := by
  apply ContDiff.sum
  intro i _
  exact contDiff_const.mul ((smooth_bump i).comp (smooth_cellPoint n))

private theorem cell_eq {s : ℝ} {n : ℤ} (hleft : (n : ℝ) - 1/2 ≤ s)
    (hright : s < (n : ℝ) + 1/2) : cell s = n := by
  exact Int.floor_eq_iff.mpr ⟨by linarith, by linarith⟩

private theorem small_centre_s (i : Kind) : 0 ≤ centre i 1 ∧ centre i 1 ≤ 1/3 := by
  fin_cases i <;> norm_num [centre]

private theorem cellProfile_zero_at_edge (a : Labels) (n : ℤ) (p : ProfilePoint)
    (h : p 1 - (n : ℝ) ≤ -9/20 ∨ 9/20 ≤ p 1 - (n : ℝ)) : cellProfile a n p = 0 := by
  unfold cellProfile
  apply Finset.sum_eq_zero
  intro i _
  have hc := small_centre_s i
  have hz : (1/100 : ℝ) ≤ |cellPoint n p 1 - centre i 1| := by
    change (1/100 : ℝ) ≤ |p 1 - (n : ℝ) - centre i 1|
    rcases h with hn | hp
    · rw [abs_of_nonpos (by linarith only [hn, hc.1])]
      linarith only [hn, hc.1]
    · rw [abs_of_nonneg (by linarith only [hp, hc.2])]
      linarith only [hp, hc.2]
  simp [bump_zero_of_coordinate i _ 1 hz]

/-- A single cell formula agrees with the profile on a whole neighbourhood, simultaneously for all labels. -/
theorem profile_local_cell (p : ProfilePoint) :
    ∀ᶠ q in 𝓝 p, ∀ a : Labels, profile a q = cellProfile a (cell (p 1)) q := by
  let n := cell (p 1)
  have hp := Int.floor_eq_iff.mp (show ⌊p 1 + (1/2 : ℝ)⌋ = n from rfl)
  have hright : p 1 < (n : ℝ) + 1/2 := by linarith [hp.2]
  by_cases hleft : (n : ℝ) - 1/2 < p 1
  · have hnear : ∀ᶠ q : ProfilePoint in 𝓝 p, (n : ℝ) - 1/2 < q 1 ∧ q 1 < (n : ℝ) + 1/2 :=
      (continuousAt_const.eventually_lt (continuous_apply 1).continuousAt hleft).and
        ((continuous_apply 1).continuousAt.eventually_lt continuousAt_const hright)
    exact hnear.mono (fun q hq a => by rw [profile, cell_eq hq.1.le hq.2])
  · have hboundary : p 1 = (n : ℝ) - 1/2 := by linarith [hp.1, le_of_not_gt hleft]
    have hnear : ∀ᶠ q : ProfilePoint in 𝓝 p, (n : ℝ) - 11/20 < q 1 ∧ q 1 < (n : ℝ) - 9/20 :=
      (continuousAt_const.eventually_lt (continuous_apply 1).continuousAt (by linarith [hboundary])).and
        ((continuous_apply 1).continuousAt.eventually_lt continuousAt_const (by linarith [hboundary]))
    filter_upwards [hnear] with q hq a
    have hn : cellProfile a n q = 0 := cellProfile_zero_at_edge a n q (Or.inl (by linarith [hq.2]))
    by_cases hqn : (n : ℝ) - 1/2 ≤ q 1
    · rw [profile, cell_eq hqn (by linarith [hq.2])]
    · have hqcell : cell (q 1) = n - 1 := by
        apply cell_eq <;> push_cast <;> linarith [hq.1, le_of_not_ge hqn]
      rw [profile, hqcell, hn]
      apply cellProfile_zero_at_edge
      right; push_cast; linarith [hq.1]

theorem profile_local (p : ProfilePoint) : ∃ n : ℤ,
    ∀ᶠ q in 𝓝 p, ∀ a : Labels, profile a q = cellProfile a n q :=
  ⟨cell (p 1), profile_local_cell p⟩

theorem smooth_profile (a : Labels) : ContDiff ℝ ∞ (profile a) := by
  rw [contDiff_iff_contDiffAt]
  intro p
  obtain ⟨n, hnear⟩ := profile_local p
  exact (smooth_cellProfile a n).contDiffAt.congr_of_eventuallyEq (hnear.mono fun _ hq => hq a)

theorem profile_zero_low (a : Labels) {p : ProfilePoint} (hp : p 0 ≤ 1/2) : profile a p = 0 := by
  unfold profile cellProfile
  apply Finset.sum_eq_zero
  intro i _
  have hc : 1 ≤ centre i 0 := by fin_cases i <;> norm_num [centre]
  have hz : 1/100 ≤ |cellPoint (cell (p 1)) p 0 - centre i 0| := by
    change (1/100 : ℝ) ≤ |p 0 - centre i 0|
    rw [abs_of_nonpos (by linarith only [hp, hc])]
    linarith only [hp, hc]
  simp [bump_zero_of_coordinate i _ 0 hz]

def shiftLabels (k : ℤ) (a : Labels) : Labels := fun n => a (n - k)
def shiftPoint (k : ℤ) (p : ProfilePoint) : ProfilePoint := ![p 0, p 1 + k, p 2]

theorem cell_shift (k : ℤ) (s : ℝ) : cell (s + k) = cell s + k := by
  unfold cell
  rw [show s + (k : ℝ) + 1/2 = (s + 1/2) + (k : ℝ) by ring, Int.floor_add_intCast]

theorem profile_shift (k : ℤ) (a : Labels) (p : ProfilePoint) :
    profile (shiftLabels k a) (shiftPoint k p) = profile a p := by
  unfold profile
  change cellProfile (shiftLabels k a) (cell (p 1 + k)) (shiftPoint k p) = _
  rw [cell_shift]
  have hpoint : cellPoint (cell (p 1) + k) (shiftPoint k p) = cellPoint (cell (p 1)) p := by
    funext i; fin_cases i <;> simp [cellPoint, shiftPoint]
  simp [cellProfile, height, shiftLabels, hpoint]

end PC42.Parabolic

end ModuleParabolicProfile


section ModuleParabolicMarkers

open Set Filter
open scoped ContDiff Topology

namespace PC42.Parabolic

def marker (n : ℤ) (i : Kind) : ProfilePoint := shiftPoint n (centre i)

private theorem bump_pos_close {i : Kind} {p : ProfilePoint} (hp : 0 < bump i p) (j : Fin 3) :
    |p j - centre i j| < 1/100 := by
  by_contra! h
  rw [bump_zero_of_coordinate i p j h] at hp
  exact (lt_irrefl 0) hp

private theorem centres_separated {i j : Kind} (hne : i ≠ j) :
    (1/12 : ℝ) ≤ |centre i 1 - centre j 1| := by
  fin_cases i <;> fin_cases j <;> first | exact (hne rfl).elim | norm_num [centre]

theorem bump_other_zero {i j : Kind} {p : ProfilePoint} (hp : 0 < bump i p) (hne : j ≠ i) :
    bump j p = 0 := by
  refine le_antisymm ?_ (bump_nonneg _ _)
  by_contra! hpos
  have hi := bump_pos_close hp 1
  have hj := bump_pos_close hpos 1
  have hsep := centres_separated hne
  have htri := abs_sub_le (centre j 1) (p 1) (centre i 1)
  rw [abs_sub_comm (centre j 1) (p 1)] at htri
  linarith only [hi, hj, hsep, htri]

private theorem cellProfile_single {n : ℤ} {p : ProfilePoint} {i : Kind}
    (hi : 0 < bump i (cellPoint n p)) (a : Labels) :
    cellProfile a n p = height a n i * bump i (cellPoint n p) := by
  unfold cellProfile
  apply Finset.sum_eq_single i
  · intro j _ hji
    simp [bump_other_zero hi hji]
  · simp

@[simp] theorem cell_marker (n : ℤ) (i : Kind) : cell ((marker n i) 1) = n := by
  unfold cell
  apply Int.floor_eq_iff.mpr
  constructor <;> fin_cases i <;> norm_num [marker, shiftPoint, centre] <;> linarith

@[simp] theorem cellPoint_marker (n : ℤ) (i : Kind) : cellPoint n (marker n i) = centre i := by
  funext j; fin_cases j <;> simp [cellPoint, marker, shiftPoint]

theorem profile_at_marker (a : Labels) (n : ℤ) (i : Kind) :
    profile a (marker n i) = height a n i := by
  have hb : 0 < bump i (cellPoint n (marker n i)) := by simp
  rw [profile, cell_marker, cellProfile_single hb]
  simp

private theorem bump_strict_of_dist {i : Kind} {p q : ProfilePoint} (hp : 0 < bump i p)
    (hd : squareDist q (centre i) < squareDist p (centre i)) : bump i p < bump i q := by
  have hp' : 0 < 1 - 10000 * squareDist p (centre i) := by
    by_contra! h; simp [bump, expNegInvGlue.zero_of_nonpos h] at hp
  have harg : 1 - 10000 * squareDist p (centre i) < 1 - 10000 * squareDist q (centre i) := by
    linarith only [hd]
  unfold bump
  apply (div_lt_div_iff_of_pos_right (expNegInvGlue.pos_of_pos zero_lt_one)).mpr
  simp only [expNegInvGlue, ite_eq_right hp'.not_ge, ite_eq_right (hp'.trans harg).not_ge]
  exact Real.exp_lt_exp.mpr (neg_lt_neg ((inv_lt_inv₀ (hp'.trans harg) hp').mpr harg))

private theorem bump_peak {i : Kind} {p : ProfilePoint} (hpos : 0 < bump i p)
    (hmax : IsLocalMax (bump i) p) : p = centre i := by
  by_contra hne
  have hdist : 0 < squareDist p (centre i) := by
    obtain ⟨j, hj⟩ := not_forall.mp (fun h : ∀ j, p j = centre i j => hne (funext h))
    exact (sq_pos_of_ne_zero (sub_ne_zero.mpr hj)).trans_le
      (Finset.single_le_sum (f := fun k : Fin 3 => (p k - centre i k)^2)
        (fun k _ => sq_nonneg _) (Finset.mem_univ j))
  let move (t : ℝ) : ProfilePoint := p + t • (centre i - p)
  have hcont : Continuous move := by unfold move; fun_prop
  have htend : Tendsto move (𝓝[>] (0 : ℝ)) (𝓝 p) := by
    have h := (hcont.continuousAt (x := 0)).tendsto.mono_left
      (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
    simpa [move] using h
  have hsoon := htend.eventually hmax
  have hgt : ∀ᶠ t : ℝ in 𝓝[>] (0 : ℝ), 0 < t := self_mem_nhdsWithin
  have hlt : ∀ᶠ t : ℝ in 𝓝[>] (0 : ℝ), t < 1 :=
    (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0) (Iio_mem_nhds zero_lt_one)
  obtain ⟨t, ht, htpos, htlt⟩ := (hsoon.and (hgt.and hlt)).exists
  have hscale : squareDist (move t) (centre i) = (1 - t)^2 * squareDist p (centre i) := by
    unfold squareDist
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    change (p j + t * (centre i j - p j) - centre i j)^2 = _
    ring
  have hsmall : squareDist (move t) (centre i) < squareDist p (centre i) := by
    rw [hscale]
    have hscalar : (1 - t)^2 < (1 : ℝ)^2 :=
      (sq_lt_sq₀ (sub_nonneg.mpr htlt.le) zero_le_one).mpr (by linarith only [htpos])
    simpa using mul_lt_mul_of_pos_right hscalar hdist
  exact (not_le_of_gt (bump_strict_of_dist hpos hsmall)) ht

private theorem continuous_cellPoint (n : ℤ) : Continuous (cellPoint n) := by
  apply continuous_pi
  intro i
  fin_cases i
  · exact continuous_apply 0
  · exact (continuous_apply 1).sub continuous_const
  · exact continuous_apply 2

private theorem continuous_shiftPoint (n : ℤ) : Continuous (shiftPoint n) := by
  apply continuous_pi
  intro i
  fin_cases i
  · exact continuous_apply 0
  · exact (continuous_apply 1).add continuous_const
  · exact continuous_apply 2

@[simp] theorem cellPoint_shiftPoint (n : ℤ) (p : ProfilePoint) :
    cellPoint n (shiftPoint n p) = p := by
  funext i; fin_cases i <;> simp [cellPoint, shiftPoint]

@[simp] theorem shiftPoint_cellPoint (n : ℤ) (p : ProfilePoint) :
    shiftPoint n (cellPoint n p) = p := by
  funext i; fin_cases i <;> simp [cellPoint, shiftPoint]

private theorem profile_locally_single {a : Labels} {p : ProfilePoint} {i : Kind}
    (hi : 0 < bump i (cellPoint (cell (p 1)) p)) :
    profile a =ᶠ[𝓝 p] fun q => height a (cell (p 1)) i * bump i (cellPoint (cell (p 1)) q) := by
  have hcont := (smooth_bump i).continuous.comp (continuous_cellPoint (cell (p 1)))
  have hpos : ∀ᶠ q in 𝓝 p, 0 < bump i (cellPoint (cell (p 1)) q) :=
    continuousAt_const.eventually_lt hcont.continuousAt hi
  filter_upwards [profile_local_cell p, hpos] with q hq hpositive
  exact (hq a).trans (cellProfile_single hpositive a)

theorem positive_profile_peak {a : Labels} {p : ProfilePoint} (hp : 0 < profile a p)
    (hmax : IsLocalMax (profile a) p) : ∃ n i, p = marker n i := by
  let n := cell (p 1)
  have hExists : ∃ i : Kind, 0 < bump i (cellPoint n p) := by
    by_contra! hnone
    have hz : cellProfile a n p = 0 := by
      apply Finset.sum_eq_zero
      intro i _
      simp [le_antisymm (hnone i) (bump_nonneg i _)]
    change 0 < cellProfile a n p at hp
    rw [hz] at hp
    exact (lt_irrefl 0) hp
  obtain ⟨i, hi⟩ := hExists
  have he := profile_locally_single (a := a) hi
  have he0 : profile a p = height a n i * bump i (cellPoint n p) := he.self_of_nhds
  have hlocal : ∀ᶠ q in 𝓝 p, bump i (cellPoint n q) ≤ bump i (cellPoint n p) := by
    filter_upwards [hmax, he] with q hq heq
    have hpos := height_pos a n i
    change profile a q ≤ profile a p at hq
    rw [heq, he0] at hq
    exact le_of_mul_le_mul_left hq hpos
  have hshift : Tendsto (shiftPoint n) (𝓝 (cellPoint n p)) (𝓝 p) := by
    simpa using ((continuous_shiftPoint n).continuousAt (x := cellPoint n p)).tendsto
  have hMaxBump : IsLocalMax (bump i) (cellPoint n p) := by
    have h := hshift.eventually hlocal
    simp only [cellPoint_shiftPoint] at h
    exact h
  exact ⟨n, i, by rw [marker, ← bump_peak hi hMaxBump, shiftPoint_cellPoint]⟩

theorem isLocalMax_marker (a : Labels) (n : ℤ) (i : Kind) : IsLocalMax (profile a) (marker n i) := by
  have hb : 0 < bump i (cellPoint (cell ((marker n i) 1)) (marker n i)) := by simp
  have he := profile_locally_single (a := a) hb
  rw [cell_marker] at he
  filter_upwards [he] with q hq
  rw [hq, profile_at_marker]
  simpa only [mul_one] using mul_le_mul_of_nonneg_left (bump_le_one i (cellPoint n q))
    (height_pos a n i).le

end PC42.Parabolic

end ModuleParabolicMarkers


section ModuleParabolicDomain

open PC000042 Set Filter
open scoped ContDiff Topology

namespace PC42.Parabolic

def amplitude : ℝ := 1/1048576

def reducedPoint (p : ProfilePoint) : ProfilePoint := ![p 0, p 1 / p 0, p 2]

def labelCut (a : Labels) (p : ProfilePoint) : ℝ :=
  1 + p 1 ^ 2 + p 2 ^ 2 + amplitude * profile a (reducedPoint p)

theorem cut_lower (a : Labels) (p : ProfilePoint) : 1 + p 1 ^ 2 + p 2 ^ 2 ≤ labelCut a p := by
  unfold labelCut amplitude
  exact le_add_of_nonneg_right (mul_nonneg (by norm_num) (nonneg_profile a _))

theorem cut_upper (a : Labels) (p : ProfilePoint) : labelCut a p ≤ 2 + p 1 ^ 2 + p 2 ^ 2 := by
  unfold labelCut amplitude
  linarith only [profile_le a (reducedPoint p)]

theorem cut_positive (a : Labels) (p : ProfilePoint) : 0 < labelCut a p :=
  lt_of_lt_of_le (by positivity) (cut_lower a p)

private theorem smooth_profileCoord (i : Fin 3) : ContDiff ℝ ∞ (fun p : ProfilePoint => p i) :=
  contDiff_apply ℝ (fun _ : Fin 3 => ℝ) i

theorem reducedPoint_smoothAt {p : ProfilePoint} (hp : p 0 ≠ 0) :
    ContDiffAt ℝ ∞ reducedPoint p := by
  apply contDiffAt_pi.mpr
  intro i
  fin_cases i
  · exact (smooth_profileCoord 0).contDiffAt
  · exact (smooth_profileCoord 1).contDiffAt.div (smooth_profileCoord 0).contDiffAt hp
  · exact (smooth_profileCoord 2).contDiffAt

theorem labelCut_smooth (a : Labels) : ContDiff ℝ ∞ (labelCut a) := by
  have hProfile : ContDiff ℝ ∞ (profile a ∘ reducedPoint) := by
    rw [contDiff_iff_contDiffAt]
    intro p
    by_cases hp : p 0 = 0
    · apply contDiffAt_const.congr_of_eventuallyEq
      have hnear : ∀ᶠ q : ProfilePoint in 𝓝 p, q 0 < 1/2 :=
        (continuous_apply 0).continuousAt.eventually_lt continuousAt_const (by simp [hp])
      exact hnear.mono (fun q hq => profile_zero_low a (p := reducedPoint q) hq.le)
    · exact ((smooth_profile a).contDiffAt (x := reducedPoint p)).comp p (reducedPoint_smoothAt hp)
  exact ((contDiff_const.add ((smooth_profileCoord 1).pow 2)).add
    ((smooth_profileCoord 2).pow 2)).add (contDiff_const.mul hProfile)

/-- One label at most is needed on a neighbourhood of each input point. -/
theorem labelCut_finite (p : ProfilePoint) : ∃ n : ℤ,
    ∀ᶠ q in 𝓝 p, ∀ a b : Labels, a n = b n → labelCut a q = labelCut b q := by
  by_cases hp : p 0 = 0
  · refine ⟨0, ?_⟩
    have hnear : ∀ᶠ q : ProfilePoint in 𝓝 p, q 0 < 1/2 :=
      (continuous_apply 0).continuousAt.eventually_lt continuousAt_const (by simp [hp])
    exact hnear.mono fun q hq a b _ => by
      rw [labelCut, labelCut, profile_zero_low a (p := reducedPoint q) hq.le,
        profile_zero_low b (p := reducedPoint q) hq.le]
  · obtain ⟨n, hnear⟩ := profile_local (reducedPoint p)
    refine ⟨n, ?_⟩
    have h := (reducedPoint_smoothAt hp).continuousAt.tendsto.eventually hnear
    filter_upwards [h] with q hq a b hab
    simp [labelCut, hq a, hq b, cellProfile, height, hab]

def standard (x : Coordinates) : Coordinates := ![(x 0 + x 1)/2, (x 1 - x 0)/2, x 2, x 3]
def nullCoords (x : Coordinates) : Coordinates := ![x 0 - x 1, x 0 + x 1, x 2, x 3]

@[simp] theorem null_standard (x : Coordinates) : nullCoords (standard x) = x := by
  funext i; fin_cases i <;> simp [nullCoords, standard] <;> ring

@[simp] theorem standard_null (x : Coordinates) : standard (nullCoords x) = x := by
  funext i; fin_cases i <;> simp [nullCoords, standard]

private theorem smooth_ambientCoord (i : Index) : ContDiff ℝ ∞ (fun p : Coordinates => p i) :=
  contDiff_apply ℝ (fun _ : Index => ℝ) i

theorem standard_smooth : ContDiff ℝ ∞ standard := by
  apply contDiff_pi.mpr; intro i; fin_cases i
  · exact ((smooth_ambientCoord 0).add (smooth_ambientCoord 1)).div_const 2
  · exact ((smooth_ambientCoord 1).sub (smooth_ambientCoord 0)).div_const 2
  · exact smooth_ambientCoord 2
  · exact smooth_ambientCoord 3

theorem null_smooth : ContDiff ℝ ∞ nullCoords := by
  apply contDiff_pi.mpr; intro i; fin_cases i
  · exact (smooth_ambientCoord 0).sub (smooth_ambientCoord 1)
  · exact (smooth_ambientCoord 0).add (smooth_ambientCoord 1)
  · exact smooth_ambientCoord 2
  · exact smooth_ambientCoord 3

def ambientDomain (a : Labels) : Set Coordinates := nullCoords ⁻¹' domain (labelCut a)
def ambientEncode (a : Labels) : Coordinates → Coordinates := standard ∘ encode (labelCut a)
def ambientDecode (a : Labels) : Coordinates → Coordinates := decode (labelCut a) ∘ nullCoords

theorem ambientEncode_smooth (a : Labels) : ContDiff ℝ ∞ (ambientEncode a) :=
  standard_smooth.comp (smooth_encode (labelCut_smooth a) (cut_positive a))

theorem ambientDecode_smooth (a : Labels) : ContDiffOn ℝ ∞ (ambientDecode a) (ambientDomain a) :=
  (smooth_decode (labelCut_smooth a)).comp null_smooth.contDiffOn (fun _ hx => hx)

theorem ambientDomain_open (a : Labels) : IsOpen (ambientDomain a) :=
  (domain_open (labelCut_smooth a)).preimage null_smooth.continuous

def ambientChart (a : Labels) : OpenPartialHomeomorph Coordinates Coordinates where
  toFun := ambientEncode a
  invFun := ambientDecode a
  source := univ
  target := ambientDomain a
  map_source' := fun {x} _ => by
    change nullCoords (standard (encode (labelCut a) x)) ∈ domain (labelCut a)
    rw [null_standard]
    exact encode_mem (cut_positive a) x
  map_target' := fun {_} _ => mem_univ _
  left_inv' := fun {x} _ => by
    change decode (labelCut a) (nullCoords (standard (encode (labelCut a) x))) = x
    rw [null_standard, decode_encode]
  right_inv' := fun {x} hx => by
    change standard (encode (labelCut a) (decode (labelCut a) (nullCoords x))) = x
    rw [encode_decode hx, standard_null]
  continuousOn_toFun := (ambientEncode_smooth a).continuous.continuousOn
  continuousOn_invFun := (ambientDecode_smooth a).continuousOn
  open_source := isOpen_univ
  open_target := ambientDomain_open a

theorem exactWedge (a : Labels) (x : Coordinates) (hx : |x 0| ≤ spatialRadius x / 2) :
    x ∈ ambientDomain a := by
  right
  have hcut := cut_lower a (base (nullCoords x))
  have hsq : spatialRadius x ^ 2 = x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 := by
    unfold spatialRadius
    rw [Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)]
    simp [Fin.sum_univ_succ, add_assoc]
  have hr : 0 ≤ spatialRadius x := Real.sqrt_nonneg _
  have htime : (x 0) ^ 2 ≤ (spatialRadius x / 2) ^ 2 := by
    rw [← sq_abs (x 0)]
    gcongr
  change 0 < labelCut a (base (nullCoords x)) - (x 0 - x 1) * (x 0 + x 1)
  change 1 + x 2 ^ 2 + x 3 ^ 2 ≤ labelCut a (base (nullCoords x)) at hcut
  nlinarith only [hcut, htime, hsq, sq_nonneg (spatialRadius x)]

end PC42.Parabolic

end ModuleParabolicDomain


section ModuleParabolicBoundary

open PC000042 Set Filter
open scoped Topology ContDiff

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

end ModuleParabolicBoundary


section ModuleParabolicPeaks

open PC000042 Set Filter
open scoped Topology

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

end ModuleParabolicPeaks


section ModuleParabolicRotation

open PC000042 Set Filter
open scoped ContDiff Topology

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

end ModuleParabolicRotation


section ModuleParabolicAnchorAlgebra

open PC000042 Set

namespace PC42.Parabolic

def anchor (n : ℤ) (i : Fin 4) : Coordinates := marked (fun _ => false) n i.castSucc

private theorem marker_formula (a : Labels) (n : ℤ) (i : Kind) :
    nullCoords (marked a n i) =
      ![centre i 0,
        (1 + (centre i 0 * ((n : ℝ) + centre i 1))^2 + centre i 2^2 + amplitude * height a n i) /
          centre i 0,
        centre i 0 * ((n : ℝ) + centre i 1), centre i 2] := by
  let p := marker n i
  have hu : p 0 ≠ 0 := (show 0 < p 0 from marker_pos n i).ne'
  have hparam : reducedPoint ![p 0,p 0*p 1,p 2] = p := by
    funext j; fin_cases j <;> simp [reducedPoint,hu]
  rw [marked, null_boundaryPoint]
  change ![p 0,labelCut a ![p 0,p 0*p 1,p 2]/p 0,p 0*p 1,p 2] = _
  simp only [labelCut, hparam]
  rw [show profile a p = height a n i from profile_at_marker a n i]
  simp [p,marker,shiftPoint,add_comm]

theorem anchor_independent (a : Labels) (n : ℤ) (i : Fin 4) : marked a n i.castSucc = anchor n i := by
  apply nullHomeomorph.injective
  change nullCoords (marked a n i.castSucc) = nullCoords (marked (fun _ => false) n i.castSucc)
  rw [marker_formula,marker_formula]
  have hi : i.castSucc ≠ (4 : Kind) := by
    intro h
    have heq := congrArg Fin.val h
    change i.val = 4 at heq
    have hlt := i.isLt
    omega
  simp [height,hi]

theorem rotate_markerPoint (k n : ℤ) (i : Kind) : shiftPoint k (marker n i) = marker (n+k) i := by
  funext j; fin_cases j <;> simp [marker,shiftPoint,Int.cast_add]; ring

theorem rotate_marked (k : ℤ) (a : Labels) (n : ℤ) (i : Kind) :
    rotate k (marked a n i) = marked (shiftLabels k a) (n+k) i := by
  rw [marked,rotateBoundaryPoint (marker_pos n i),rotate_markerPoint,← marked]

theorem rotate_anchor (k n : ℤ) (i : Fin 4) : rotate k (anchor n i) = anchor (n+k) i := by
  change rotate k (marked (fun _ => false) n i.castSucc) = anchor (n+k) i
  rw [rotate_marked, anchor_independent]

def separation (p q : Coordinates) : ℝ := (quadratic (p+q) - quadratic p - quadratic q)/2

theorem separation_preserved {L : Coordinates →L[ℝ] Coordinates}
    (hL : ∀ q, quadratic (L q) = quadratic q) (p q : Coordinates) :
    separation (L p) (L q) = separation p q := by
  rw [separation, ← map_add, hL, hL, hL]
  rfl

theorem separation_rotate (k : ℤ) (p q : Coordinates) :
    separation (rotate k p) (rotate k q) = separation p q :=
  separation_preserved (L := rotationCLM k) (rotation_quad k) p q

private theorem separation_formula (p q : Coordinates) : separation p q =
    (nullCoords p 0 * nullCoords q 1 + nullCoords p 1 * nullCoords q 0)/2 -
      nullCoords p 2 * nullCoords q 2 - nullCoords p 3 * nullCoords q 3 := by
  simp [separation, quadratic, nullCoords]
  ring

private theorem anchor_separation (k : ℤ) (i : Fin 4) :
    separation (anchor 0 0) (anchor k i) - separation (anchor 0 0) (anchor 0 i) =
      centre i.castSucc 0 / 2 * ((k : ℝ)^2 + 2 * (k : ℝ) * centre i.castSucc 1) := by
  unfold anchor
  rw [separation_formula, separation_formula, marker_formula, marker_formula, marker_formula]
  fin_cases i <;> norm_num [centre, height, amplitude] <;> ring

private theorem nearest_initial (i : Fin 4) {k : ℤ} (hk : k ≠ 0) :
    separation (anchor 0 0) (anchor 0 i) < separation (anchor 0 0) (anchor k i) := by
  have hu : 0 < centre i.castSucc 0 := by fin_cases i <;> norm_num [centre]
  have hs : 0 ≤ centre i.castSucc 1 ∧ centre i.castSucc 1 ≤ 1/4 := by
    fin_cases i <;> norm_num [centre]
  have hquad : 0 < (k : ℝ)^2 + 2 * (k : ℝ) * centre i.castSucc 1 := by
    rcases lt_or_gt_of_ne hk with hneg | hpos
    · have hki : k ≤ -1 := by omega
      have hkR : (k : ℝ) ≤ -1 := by exact_mod_cast hki
      have hprod : 0 < (k : ℝ) * ((k : ℝ) + 2 * centre i.castSucc 1) := by
        exact mul_pos_of_neg_of_neg (by linarith only [hkR]) (by linarith only [hkR,hs.2])
      nlinarith only [hprod]
    · have hki : 1 ≤ k := by omega
      have hkR : (1 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hki
      have hprod : 0 < (k : ℝ) * ((k : ℝ) + 2 * centre i.castSucc 1) := by
        exact mul_pos (by linarith only [hkR]) (by linarith only [hkR,hs.1])
      nlinarith only [hprod]
  have hdiff := anchor_separation k i
  have hp := mul_pos (div_pos hu (by norm_num : (0 : ℝ) < 2)) hquad
  linarith only [hdiff,hp]

theorem nearest_anchor (i : Fin 4) {n m : ℤ} (hmn : m ≠ n) :
    separation (anchor n 0) (anchor n i) < separation (anchor n 0) (anchor m i) := by
  have h := nearest_initial i (k := m-n) (sub_ne_zero.mpr hmn)
  have h₁ := separation_rotate n (anchor 0 0) (anchor 0 i)
  have h₂ := separation_rotate n (anchor 0 0) (anchor (m-n) i)
  simp only [rotate_anchor, zero_add, sub_add_cancel] at h₁ h₂
  linarith only [h,h₁,h₂]

private def anchorMatrix : MetricMatrix := fun j i => anchor 0 i j

private theorem anchorMatrix_det : anchorMatrix.det ≠ 0 := by
  have hrow (i : Fin 4) : anchor 0 i = standard
      ![centre i.castSucc 0,
        (1 + (centre i.castSucc 0 * centre i.castSucc 1)^2 + centre i.castSucc 2^2 +
          amplitude * height (fun _ => false) 0 i.castSucc) / centre i.castSucc 0,
        centre i.castSucc 0 * centre i.castSucc 1, centre i.castSucc 2] := by
    conv_lhs => rw [← standard_null (anchor 0 i), anchor, marker_formula]
    simp
  rw [Matrix.det_succ_row_zero]
  simp only [Matrix.det_fin_three, Matrix.submatrix_apply, Fin.sum_univ_succ, anchorMatrix, hrow]
  norm_num [standard, centre, height, amplitude, Fin.succAbove, Fin.castPred, Fin.pred]

theorem anchors_determine_linear {L M : Coordinates →L[ℝ] Coordinates}
    (h : ∀ i : Fin 4, L (anchor 0 i) = M (anchor 0 i)) : L = M := by
  have hA : IsUnit anchorMatrix := (Matrix.isUnit_iff_isUnit_det _).mpr anchorMatrix_det.isUnit
  ext x i
  obtain ⟨v,hv⟩ := Matrix.mulVec_surjective_iff_isUnit.mpr hA x
  have hsum : Matrix.mulVec anchorMatrix v = ∑ j : Fin 4, v j • anchor 0 j := by
    funext k
    simp [Matrix.mulVec, dotProduct, anchorMatrix, Finset.sum_apply, Pi.smul_apply, mul_comm]
  rw [← hv, hsum, map_sum, map_sum]
  simp only [map_smul, h]

end PC42.Parabolic

end ModuleParabolicAnchorAlgebra


section ModuleParabolicClassification

open PC000042 Set

namespace PC42.Parabolic

private theorem maps_anchor {a b : Labels} (e : Coordinates ≃ₜ Coordinates)
    (hdom : e '' ambientDomain a = ambientDomain b) (hquad : ∀ x, quadratic (e x) = quadratic x)
    (n : ℤ) (i : Fin 4) : ∃ m, e (anchor n i) = anchor m i := by
  have hp : Peak a (anchor n i) := by rw [← anchor_independent a]; exact marked_peak _ _ _
  obtain ⟨m,j,heq⟩ := peak_marker (map_peak e hdom hquad hp)
  have hneq : i.castSucc ≠ (4 : Kind) := by
    intro h
    have he := congrArg Fin.val h
    change i.val = 4 at he
    have hi := i.isLt
    omega
  have hval : quadratic (marked a n i.castSucc) = quadratic (marked b m j) := by
    rw [anchor_independent, ← heq, hquad]
  have hij := anchor_type hneq hval
  subst j
  exact ⟨m, heq.trans (anchor_independent b m i)⟩

theorem linear_classifies {a b : Labels} (L : Coordinates ≃L[ℝ] Coordinates)
    (hdom : L '' ambientDomain a = ambientDomain b) (hquad : ∀ x, quadratic (L x) = quadratic x) :
    ∃ k : ℤ, b = shiftLabels k a := by
  let e : Coordinates ≃ₜ Coordinates := L.toHomeomorph
  have heDom : e '' ambientDomain a = ambientDomain b := hdom
  have heQuad : ∀ x, quadratic (e x) = quadratic x := hquad
  obtain ⟨k,hk⟩ := maps_anchor e heDom heQuad 0 0
  have hInvDom : e.symm '' ambientDomain b = ambientDomain a := by
    rw [← heDom, Set.image_image]
    simp [Function.comp_def]
  have hInvQuad (x : Coordinates) : quadratic (e.symm x) = quadratic x := by
    simpa using (heQuad (e.symm x)).symm
  have hAnchor (i : Fin 4) : L (anchor 0 i) = anchor k i := by
    obtain ⟨m,hm⟩ := maps_anchor e heDom heQuad 0 i
    obtain ⟨l,hl⟩ := maps_anchor e.symm hInvDom hInvQuad k i
    have hli : L (anchor l i) = anchor k i := by
      change e (anchor l i) = anchor k i
      rw [← hl,e.apply_symm_apply]
    have hk' : L (anchor 0 0) = anchor k 0 := hk
    have hm' : L (anchor 0 i) = anchor m i := hm
    have hsep1 := separation_preserved (L := L.toContinuousLinearMap) hquad (anchor 0 0) (anchor 0 i)
    have hsep2 := separation_preserved (L := L.toContinuousLinearMap) hquad (anchor 0 0) (anchor l i)
    change separation (L (anchor 0 0)) (L (anchor 0 i)) = _ at hsep1
    change separation (L (anchor 0 0)) (L (anchor l i)) = _ at hsep2
    rw [hk', hm'] at hsep1
    rw [hk', hli] at hsep2
    by_contra hne
    have hmk : m ≠ k := fun h => hne (h ▸ hm')
    have hstrict := nearest_anchor i hmk
    have hweak : separation (anchor 0 0) (anchor 0 i) ≤ separation (anchor 0 0) (anchor l i) := by
      by_cases h0 : l = 0
      · simp [h0]
      · exact (nearest_anchor i h0).le
    linarith only [hsep1,hsep2,hstrict,hweak]
  have hLRot : L.toContinuousLinearMap = rotationCLM k := by
    apply anchors_determine_linear
    intro i
    change L (anchor 0 i) = rotate k (anchor 0 i)
    rw [hAnchor,rotate_anchor,zero_add]
  have hL (x : Coordinates) : L x = rotate k x := congrArg (fun f : Coordinates →L[ℝ] Coordinates => f x) hLRot
  have hbits (n : ℤ) : a n = b (n+k) := by
    have hp := marked_peak a n 4
    obtain ⟨m,j,heq⟩ := peak_marker (map_peak e heDom heQuad hp)
    have hvalue : quadratic (marked a n 4) = quadratic (marked b m j) := by rw [← heq,heQuad]
    have hj := data_type hvalue
    subst j
    have hmarks : marked (shiftLabels k a) (n+k) 4 = marked b m 4 := by
      change L (marked a n 4) = marked b m 4 at heq
      rwa [hL,rotate_marked] at heq
    have hparam := congrArg boundaryParam hmarks
    change boundaryParam (boundaryPoint (shiftLabels k a) (marker (n+k) 4)) =
      boundaryParam (boundaryPoint b (marker m 4)) at hparam
    rw [boundaryParam_point (marker_pos _ _),boundaryParam_point (marker_pos _ _)] at hparam
    have hcell := congrArg (fun x : ProfilePoint => cell (x 1)) hparam
    simp only [cell_marker] at hcell
    rw [← hcell] at hvalue
    exact bit_of_quad_eq hvalue
  refine ⟨k, ?_⟩
  funext n
  unfold shiftLabels
  simpa using (hbits (n-k)).symm

end PC42.Parabolic

end ModuleParabolicClassification


section ModuleParabolicMetric

open PC000042 Set Filter
open scoped ContDiff Topology Matrix.Norms.Elementwise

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

end ModuleParabolicMetric


section ModuleParabolicShiftIsometry

open PC000042 Set
open scoped ContDiff Manifold Matrix.Norms.Elementwise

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

end ModuleParabolicShiftIsometry


section ModuleParabolicInverseJac

open PC000042 Set
open scoped ContDiff Matrix.Norms.Elementwise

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

end ModuleParabolicInverseJac


section ModuleParabolicCurvature

open PC000042 Set
open scoped ContDiff Matrix.Norms.Elementwise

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

end ModuleParabolicCurvature


section ModuleParabolicConjugation

open PC000042 Set
open scoped ContDiff Manifold Matrix.Norms.Elementwise Matrix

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

end ModuleParabolicConjugation


section ModuleParabolicOrigin

open PC000042 Set Filter
open scoped Topology ContDiff

namespace PC42.Parabolic

open PC42.CutRigidity

/-! A coordinate-level bridge to the `(time, space)` product used by `CutRigidity`. -/

def cartToEvent : Coordinates ≃ₗ[ℝ] Event where
  toFun x := (x 0, WithLp.toLp 2 (fun i : Fin 3 => x i.succ))
  invFun p := ![p.1, p.2.ofLp 0, p.2.ofLp 1, p.2.ofLp 2]
  left_inv x := by
    funext i
    fin_cases i <;> rfl
  right_inv p := by
    apply Prod.ext
    · rfl
    · ext i
      fin_cases i <;> rfl
  map_add' x y := by
    apply Prod.ext
    · rfl
    · ext i
      rfl
  map_smul' c x := by
    apply Prod.ext
    · rfl
    · ext i
      rfl

def eventLorentz (L : Coordinates ≃ₗ[ℝ] Coordinates) : Event ≃ₗ[ℝ] Event :=
  (cartToEvent.symm.trans L).trans cartToEvent

@[simp] theorem eventLorentz_apply (L : Coordinates ≃ₗ[ℝ] Coordinates) (x : Coordinates) :
    eventLorentz L (cartToEvent x) = cartToEvent (L x) := by
  simp [eventLorentz]

@[simp] theorem cartToEvent_zero : cartToEvent (0 : Coordinates) = (0 : Event) := by
  ext <;> simp [cartToEvent]

@[simp] theorem cartToEvent_add (x y : Coordinates) :
    cartToEvent (x + y) = cartToEvent x + cartToEvent y := by
  ext <;> simp [cartToEvent]

@[simp] theorem cartToEvent_smul (c : ℝ) (x : Coordinates) :
    cartToEvent (c • x) = c • cartToEvent x := by
  ext <;> simp [cartToEvent]

theorem event_minkowski_quadratic (x : Coordinates) :
    minkowskiB (cartToEvent x) (cartToEvent x) = quadratic x := by
  simp [minkowskiB, cartToEvent, quadratic, EuclideanSpace.real_norm_sq_eq,
    Fin.sum_univ_succ]
  ring

theorem event_minkowski_symm (p q : Event) :
    minkowskiB p q = minkowskiB q p := by
  simp only [minkowskiB, real_inner_comm]
  ring

def cartB (x y : Coordinates) : ℝ := minkowskiB (cartToEvent x) (cartToEvent y)

theorem cartB_symm (x y : Coordinates) : cartB x y = cartB y x := by
  exact event_minkowski_symm _ _

theorem cartB_polarization (x y : Coordinates) :
    cartB x y = (quadratic (x + y) - quadratic x - quadratic y) / 2 := by
  have hsum := event_minkowski_quadratic (x + y)
  rw [cartToEvent_add] at hsum
  have hexpand :
      minkowskiB (cartToEvent x + cartToEvent y) (cartToEvent x + cartToEvent y) =
        minkowskiB (cartToEvent x) (cartToEvent x) +
          minkowskiB (cartToEvent x) (cartToEvent y) +
          minkowskiB (cartToEvent y) (cartToEvent x) +
          minkowskiB (cartToEvent y) (cartToEvent y) := by
    simp only [minkowskiB, Prod.fst_add, Prod.snd_add, inner_add_left, inner_add_right]
    ring
  rw [hexpand, event_minkowski_quadratic x, event_minkowski_quadratic y] at hsum
  dsimp [cartB]
  rw [event_minkowski_symm (cartToEvent y) (cartToEvent x)] at hsum
  linarith

theorem cartSpatial_norm_sq (x : Coordinates) :
    ‖(cartToEvent x).2‖ ^ 2 = x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 := by
  simp [cartToEvent, EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_succ]
  ring

theorem removed_event_future (a : Labels) :
    cartToEvent '' removed a ⊆ futureCone := by
  rintro p ⟨q, hq, rfl⟩
  have ht : 0 < q 0 := removed_time_positive hq
  have hquad : 1 ≤ quadratic q := removed_tau_lower hq
  have hquad' : 1 ≤ (cartToEvent q).1 ^ 2 - ‖(cartToEvent q).2‖ ^ 2 := by
    rw [← event_minkowski_quadratic q] at hquad
    have hquad'' : 1 ≤ (cartToEvent q).1 * (cartToEvent q).1 -
        ‖(cartToEvent q).2‖ ^ 2 := by
      simpa only [minkowskiB, real_inner_self_eq_norm_sq] using hquad
    nlinarith only [hquad'']
  have hnorm : 0 ≤ ‖(cartToEvent q).2‖ := norm_nonneg _
  change 0 < q 0 ∧ ‖(cartToEvent q).2‖ < q 0
  constructor
  · exact ht
  · have hsq : ‖(cartToEvent q).2‖ ^ 2 < (q 0) ^ 2 := by
      change ‖(cartToEvent q).2‖ ^ 2 < (cartToEvent q).1 ^ 2
      nlinarith only [hquad']
    nlinarith only [hsq, hnorm, ht]

theorem hyperboloid_two_event_removed (a : Labels) :
    hyperboloid 2 ⊆ cartToEvent '' removed a := by
  intro p hp
  change 0 < p.1 ∧ p.1 ^ 2 - ‖p.2‖ ^ 2 = (2 : ℝ) ^ 2 at hp
  let q : Coordinates := cartToEvent.symm p
  have hcart : cartToEvent q = p := by
    simp [q]
  have ht : 0 < q 0 := by
    simpa [cartToEvent, q] using hp.1
  have hquad : quadratic q = 4 := by
    rw [← event_minkowski_quadratic q]
    have hform : minkowskiB p p = (2 : ℝ) ^ 2 := by
      simp only [minkowskiB, real_inner_self_eq_norm_sq]
      nlinarith only [hp.2]
    rw [hcart]
    have hform' : p.1 * p.1 - ‖p.2‖ ^ 2 = 4 := by
      norm_num at hform
      simpa only [minkowskiB, real_inner_self_eq_norm_sq] using hform
    simpa only [minkowskiB, real_inner_self_eq_norm_sq] using hform'
  refine ⟨q, deep_future_removed a ht (by nlinarith only [hquad]), hcart⟩

theorem eventLorentz_preserves
    (L : Coordinates ≃ₗ[ℝ] Coordinates)
    (hquad : ∀ x, quadratic (L x) = quadratic x) :
    ∀ p q : Event,
      minkowskiB (eventLorentz L p) (eventLorentz L q) = minkowskiB p q := by
  intro p q
  obtain ⟨x, rfl⟩ := cartToEvent.surjective p
  obtain ⟨y, rfl⟩ := cartToEvent.surjective q
  rw [eventLorentz_apply, eventLorentz_apply]
  change cartB (L x) (L y) = cartB x y
  rw [cartB_polarization, cartB_polarization]
  rw [← L.map_add]
  rw [hquad, hquad, hquad]

theorem event_affine_image
    (L : Coordinates ≃ₗ[ℝ] Coordinates) (c : Coordinates) (S : Set Coordinates) :
    cartToEvent '' ((fun x => L x + c) '' S) =
      (fun p : Event => eventLorentz L p + cartToEvent c) '' (cartToEvent '' S) := by
  ext y
  constructor
  · rintro ⟨z, ⟨x, hx, rfl⟩, rfl⟩
    refine ⟨cartToEvent x, ⟨x, hx, rfl⟩, ?_⟩
    change eventLorentz L (cartToEvent x) + cartToEvent c = cartToEvent (L x + c)
    rw [eventLorentz_apply, cartToEvent_add]
  · rintro ⟨p, ⟨x, hx, rfl⟩, rfl⟩
    refine ⟨L x + c, ⟨x, hx, rfl⟩, ?_⟩
    change cartToEvent (L x + c) = eventLorentz L (cartToEvent x) + cartToEvent c
    rw [eventLorentz_apply, cartToEvent_add]

def baseEvent : Event := (2, 0)

theorem causal_quad_nonneg {p : Event} (hp : p ∈ causalFuture) :
    0 ≤ minkowskiB p p := by
  change 0 ≤ p.1 * p.1 - inner ℝ p.2 p.2
  rw [real_inner_self_eq_norm_sq]
  nlinarith only [hp.1, hp.2, norm_nonneg p.2]

theorem base_ray_time {p : Event} (hp : p ∈ causalFuture) (n : ℕ) :
    0 < (baseEvent + (n : ℝ) • p).1 := by
  simp [baseEvent]
  nlinarith only [hp.1]

theorem base_ray_quad {p : Event} (hp : p ∈ causalFuture) (n : ℕ) :
    2 ≤ minkowskiB (baseEvent + (n : ℝ) • p) (baseEvent + (n : ℝ) • p) := by
  have hq := causal_quad_nonneg hp
  have hq' : 0 ≤ p.1 ^ 2 - ‖p.2‖ ^ 2 := by
    have hq'' := hq
    simp only [minkowskiB, real_inner_self_eq_norm_sq] at hq''
    nlinarith only [hq'']
  have hn : 0 ≤ (n : ℝ) := Nat.cast_nonneg n
  simp only [baseEvent, minkowskiB, Prod.fst_add, Prod.snd_add, zero_add,
    real_inner_self_eq_norm_sq]
  change 2 ≤ (2 + (n : ℝ) * p.1) * (2 + (n : ℝ) * p.1) -
    ‖(n : ℝ) • p.2‖ ^ 2
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hn]
  nlinarith only [hq', hn, hp.1, sq_nonneg (n : ℝ)]

theorem time_slope_nonneg {e d : ℝ}
    (h : ∀ n : ℕ, 0 < e + (n : ℝ) * d) : 0 ≤ d := by
  by_contra! hd
  obtain ⟨n, hn⟩ := exists_nat_gt (e / (-d))
  have hmul := (div_lt_iff₀ (neg_pos.mpr hd)).mp hn
  linarith only [h n, hmul]

end PC42.Parabolic

end ModuleParabolicOrigin


section ModuleOriginFinish

open PC000042 Set
open scoped RealInnerProductSpace

namespace PC42.Parabolic

open CutRigidity

private theorem rayQuadChecked {p : Event} (hp : p ∈ causalFuture) (n : ℕ) :
    2 ≤ minkowskiB (baseEvent + (n : ℝ) • p) (baseEvent + (n : ℝ) • p) := by
  have hq := causal_quad_nonneg hp
  rw [minkowskiB, real_inner_self_eq_norm_sq] at hq
  have hn : 0 ≤ (n : ℝ) := Nat.cast_nonneg n
  have h₁ := mul_nonneg (sq_nonneg (n : ℝ)) hq
  have h₂ := mul_nonneg hn hp.1
  simp only [baseEvent, minkowskiB, Prod.fst_add, Prod.snd_add, zero_add,
    real_inner_self_eq_norm_sq]
  change 2 ≤ (2 + (n : ℝ) * p.1) * (2 + (n : ℝ) * p.1) - ‖(n : ℝ) • p.2‖ ^ 2
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hn]
  nlinarith only [h₁,h₂]

private theorem deep_event (a : Labels) (p : Event) (ht : 0 < p.1) (hq : 2 ≤ minkowskiB p p) :
    p ∈ cartToEvent '' removed a := by
  let x := cartToEvent.symm p
  have he : cartToEvent x = p := cartToEvent.apply_symm_apply p
  have ht' : 0 < x 0 := by
    change 0 < (cartToEvent x).1
    rwa [he]
  have hq' : 2 ≤ quadratic x := by rwa [← event_minkowski_quadratic x, he]
  exact ⟨x, deep_future_removed a ht' hq', he⟩

private theorem orient_of_image (a b : Labels) (L : Event ≃ₗ[ℝ] Event) (c : Event)
    (hquad : ∀ p q, minkowskiB (L p) (L q) = minkowskiB p q)
    (himage : (fun p : Event => L p + c) '' (cartToEvent '' removed a) = cartToEvent '' removed b) :
    ∀ p, L p ∈ causalFuture ↔ p ∈ causalFuture := by
  have forward (p : Event) (hp : p ∈ causalFuture) : L p ∈ causalFuture := by
    have htime : 0 ≤ (L p).1 := by
      apply time_slope_nonneg (e := (L baseEvent + c).1)
      intro n
      have hmem := deep_event a _ (base_ray_time hp n) (rayQuadChecked hp n)
      have him : L (baseEvent + (n : ℝ) • p) + c ∈ cartToEvent '' removed b := by
        rw [← himage]
        exact ⟨_,hmem,rfl⟩
      have ht := (removed_event_future b him).1
      simp only [map_add, map_smul, Prod.fst_add] at ht
      change 0 < (L baseEvent).1 + ((n : ℝ) * (L p).1) + c.1 at ht
      change 0 < (L baseEvent).1 + c.1 + (n : ℝ) * (L p).1
      linarith only [ht]
    have hB : 0 ≤ minkowskiB (L p) (L p) := by rw [hquad]; exact causal_quad_nonneg hp
    simp only [minkowskiB, real_inner_self_eq_norm_sq] at hB
    have hs : ‖(L p).2‖ ^ 2 ≤ (L p).1 ^ 2 := by nlinarith only [hB]
    exact ⟨htime, (sq_le_sq₀ (norm_nonneg _) htime).mp hs⟩
  intro p
  refine ⟨?_, forward p⟩
  intro hp
  have hB : 0 ≤ minkowskiB p p := by rw [← hquad p p]; exact causal_quad_nonneg hp
  simp only [minkowskiB, real_inner_self_eq_norm_sq] at hB
  have hs : ‖p.2‖ ^ 2 ≤ p.1 ^ 2 := by nlinarith only [hB]
  by_cases ht : 0 ≤ p.1
  · exact ⟨ht, (sq_le_sq₀ (norm_nonneg _) ht).mp hs⟩
  · have hnt : 0 ≤ (-p).1 := by change 0 ≤ -p.1; linarith only [le_of_not_ge ht]
    have hsq : ‖(-p).2‖^2 ≤ ((-p).1)^2 := by
      simpa only [Prod.snd_neg, Prod.fst_neg, norm_neg, neg_sq] using hs
    have hn : (-p) ∈ causalFuture := ⟨hnt,(sq_le_sq₀ (norm_nonneg _) hnt).mp hsq⟩
    have hout := forward (-p) hn
    rw [map_neg] at hout
    have htneg : 0 ≤ -(L p).1 := hout.1
    have ht0 : (L p).1 = 0 := le_antisymm (nonpos_of_neg_nonneg htneg) hp.1
    have hz : ‖(L p).2‖ = 0 := le_antisymm (hp.2.trans ht0.le) (norm_nonneg _)
    have hzero : L p = 0 := Prod.ext ht0 (norm_eq_zero.mp hz)
    have hp0 : p = 0 := L.injective (hzero.trans L.map_zero.symm)
    exact (ht (by simp [hp0])).elim

theorem shift_zero_from_rays (a b : Labels) (L : Coordinates ≃L[ℝ] Coordinates) (c : Coordinates)
    (hquad : ∀ p, quadratic (L p) = quadratic p)
    (himage : (fun x => L x + c) '' removed a = removed b) : c = 0 := by
  let E := eventLorentz L.toLinearEquiv
  have he : (fun p : Event => E p + cartToEvent c) '' (cartToEvent '' removed a) =
      cartToEvent '' removed b := by
    have hcart : (fun x => L.toLinearEquiv x + c) '' removed a = removed b := himage
    exact (event_affine_image L.toLinearEquiv c (removed a)).symm.trans
      (congrArg (fun S : Set Coordinates => cartToEvent '' S) hcart)
  have hform := eventLorentz_preserves L.toLinearEquiv hquad
  have hor := orient_of_image a b E (cartToEvent c) hform he
  apply cartToEvent.injective
  rw [cartToEvent_zero]
  exact origin_zero_of_orthochronous_lorentz (by norm_num : (0 : ℝ) < 2)
    (removed_event_future a) (hyperboloid_two_event_removed a)
    (removed_event_future b) (hyperboloid_two_event_removed b) E hform hor he.symm

end PC42.Parabolic

end ModuleOriginFinish


section ModuleCyclicBridge

open PC000042 Set

namespace PC42.Parabolic

abbrev Cyclic := Multiplicative ℤ
local instance : Countable Cyclic := Multiplicative.toAdd.injective.countable
local instance : Infinite Cyclic := Infinite.of_injective _ Multiplicative.ofAdd.injective

private theorem cyclicConfigurationPolish : PolishSpace (Configuration Cyclic) := by
  let e : Cyclic ≃ ℕ := Classical.choice inferInstance
  let h : (Configuration Cyclic) ≃ₜ cantorSet :=
    (Homeomorph.piCongrLeft (Y := fun _ : ℕ => Bool) e).trans cantorSetHomeomorphNatToBool.symm
  have : PolishSpace cantorSet := isClosed_cantorSet.polishSpace
  exact h.isClosedEmbedding.polishSpace

def cyclicSource : PolishAction where
  G := Cyclic
  X := Configuration Cyclic
  topologicalGroup := inferInstance
  polishG := inferInstance
  polishX := cyclicConfigurationPolish
  continuousAction := inferInstance

theorem cyclicSource_genericallyErgodic : cyclicSource.GenericallyErgodic :=
  ⟨shiftDenseOrbit, shiftMeagreOrbit⟩

def asLabels (a : Configuration Cyclic) : Labels := fun n => a (Multiplicative.ofAdd n)

theorem asLabels_continuous : Continuous asLabels :=
  continuous_pi fun n => continuous_apply (Multiplicative.ofAdd n)

theorem asLabels_injective : Function.Injective asLabels := by
  intro a b h
  funext i
  simpa [asLabels] using congrFun h i.toAdd

theorem cyclic_orbit (a b : Configuration Cyclic) : b ∈ MulAction.orbit Cyclic a ↔
    ∃ k : ℤ, asLabels b = shiftLabels k (asLabels a) := by
  rw [MulAction.mem_orbit_iff]
  have h (g : Cyclic) : asLabels (g • a) = shiftLabels g.toAdd (asLabels a) := by
    funext n
    rw [asLabels, shift_apply, shiftLabels, asLabels]
    congr 1
    apply Multiplicative.toAdd.injective
    change -g.toAdd + n = n - g.toAdd
    omega
  constructor
  · rintro ⟨g, hg⟩
    exact ⟨g.toAdd, (congrArg asLabels hg.symm).trans (h g)⟩
  · rintro ⟨k, hk⟩
    refine ⟨Multiplicative.ofAdd k, asLabels_injective ?_⟩
    exact (h _).trans hk.symm

theorem cyclicRichFromGeometry
    (g : Labels → LorentzMetric) (continuousG : Continuous g)
    (hasEnd : ∀ a, HasAsymptoticallyFlatEnd (g a))
    (vacuum : ∀ a i j p, ricci (g a) i j p = 0)
    (classification : ∀ a b, (∃ k : ℤ, b = shiftLabels k a) ↔ DiffeomorphEquivalent (g a) (g b)) :
    Rich asymptoticallyFlat ∧ Rich asymptoticallyFlatVacuum := by
  let flatFamily (a : Configuration Cyclic) : asymptoticallyFlat := ⟨g (asLabels a), hasEnd (asLabels a)⟩
  let vacuumFamily (a : Configuration Cyclic) : asymptoticallyFlatVacuum :=
    ⟨g (asLabels a), hasEnd (asLabels a), vacuum (asLabels a)⟩
  have hflat : Continuous flatFamily := (continuousG.comp asLabels_continuous).subtype_mk _
  have hvac : Continuous vacuumFamily := (continuousG.comp asLabels_continuous).subtype_mk _
  have orbitGeometry (a b : Configuration Cyclic) : b ∈ MulAction.orbit Cyclic a ↔
      DiffeomorphEquivalent (g (asLabels a)) (g (asLabels b)) :=
    (cyclic_orbit a b).trans (classification (asLabels a) (asLabels b))
  exact ⟨⟨cyclicSource, cyclicSource_genericallyErgodic, flatFamily, hflat.borel_measurable, orbitGeometry⟩,
    ⟨cyclicSource, cyclicSource_genericallyErgodic, vacuumFamily, hvac.borel_measurable, orbitGeometry⟩⟩

end PC42.Parabolic

end ModuleCyclicBridge


section ModuleParabolicAssembly

open PC000042 Set

namespace PC42.Parabolic

def AllOriginsFixed : Prop :=
  ∀ (a b : Labels) (L : Coordinates ≃L[ℝ] Coordinates) (c : Coordinates),
    (∀ p, quadratic (L p) = quadratic p) → (fun x => L x + c) '' removed a = removed b → c = 0

theorem affine_image_complement (L : Coordinates ≃L[ℝ] Coordinates) (c : Coordinates)
    (U : Set Coordinates) : (fun x => L x + c) '' Uᶜ = ((fun x => L x + c) '' U)ᶜ := by
  have hinj : Function.Injective (fun x => L x + c) :=
    fun _ _ h => L.injective (add_right_cancel h)
  have hsur : Function.Surjective (fun x => L x + c) := by
    intro y
    refine ⟨L.symm (y-c), ?_⟩
    simp
  exact (image_compl_subset hinj).antisymm (subset_image_compl hsur)

theorem exactClassification (originFixed : AllOriginsFixed) (a b : Labels) :
    (∃ k : ℤ, b = shiftLabels k a) ↔ DiffeomorphEquivalent (metric a) (metric b) := by
  constructor
  · rintro ⟨k,rfl⟩
    exact equivalent_of_shift a k
  · intro h
    obtain ⟨L,c,hL,hdom⟩ := affine_from_equivalent h
    have hcomp : (fun x => L x + c) '' removed a = removed b := by
      rw [removed, affine_image_complement, hdom, removed]
    have hc := originFixed a b L c hL hcomp
    exact linear_classifies L (by simpa [hc] using hdom) hL

theorem richSolutionFromCurvature (originFixed : AllOriginsFixed)
    (hVac : ∀ (a : Labels) (i j : Index) (x : Coordinates), ricci (metric a) i j x = 0) :
    Rich asymptoticallyFlat ∧ Rich asymptoticallyFlatVacuum :=
  cyclicRichFromGeometry metric metric_continuous metric_exact_end hVac (exactClassification originFixed)

end PC42.Parabolic

end ModuleParabolicAssembly


section ModuleFinal

open PC000042

namespace PC42.Parabolic

theorem registeredSolution : Rich asymptoticallyFlat ∧ Rich asymptoticallyFlatVacuum :=
  richSolutionFromCurvature shift_zero_from_rays metric_ricci_zero

end PC42.Parabolic

theorem PC000042.asymptoticallyFlat_is_rich : Rich asymptoticallyFlat :=
  PC42.Parabolic.registeredSolution.1

theorem PC000042.asymptoticallyFlatVacuum_is_rich : Rich asymptoticallyFlatVacuum :=
  PC42.Parabolic.registeredSolution.2

#print axioms PC000042.asymptoticallyFlat_is_rich
#print axioms PC000042.asymptoticallyFlatVacuum_is_rich

end ModuleFinal

end
