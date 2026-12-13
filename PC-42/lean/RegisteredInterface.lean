import Mathlib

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
