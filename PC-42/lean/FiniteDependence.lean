import PC42Interface

open PC000042 Set Filter
open scoped Topology ContDiff Matrix.Norms.Elementwise

noncomputable section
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
