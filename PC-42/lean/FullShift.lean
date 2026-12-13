import Mathlib.Dynamics.Transitive
import Mathlib.GroupTheory.FreeGroup.Basic
import Mathlib.Topology.Baire.LocallyCompactRegular
import Mathlib.Topology.MetricSpace.Polish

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
