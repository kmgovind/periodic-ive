import Verification.PMP

/-! The finite-node OCP used in the active manuscript. Power feasibility
is expressed by average consumption, with physical state constraints
absorbed into the power-independent validity predicate. -/
open Set MeasureTheory intervalIntegral
open scoped BigOperators
noncomputable section
namespace PeriodicIVE

structure Lap (ι : Type*) where
  T : ℝ
  u : ℝ → ℝ
  s : ℝ → ℝ
  q : ι → ℝ → ℝ

def lapValid {ι : Type*} (S : ι → ℝ → ℝ) (L α : ℝ) (l : Lap ι) : Prop :=
  0 < l.T ∧
  Continuous l.u ∧
  (∀ t ∈ Icc 0 l.T, 0 < l.u t) ∧
  l.s 0 = 0 ∧ l.s l.T = L ∧
  (∀ t ∈ Icc 0 l.T, HasDerivAt l.s (l.u t) t) ∧
  (∀ j, Continuous (l.q j)) ∧
  (∀ j t, t ∈ Icc 0 l.T → l.q j t ∈ Icc 0 1) ∧
  (∀ j, l.q j 0 = l.q j l.T) ∧
  (∀ j t, t ∈ Icc 0 l.T →
    HasDerivAt (l.q j) (clarityField (S j (l.s t)) α (l.q j t)) t)

def lapPower {ι : Type*} (Pout : ℝ → ℝ) (l : Lap ι) : ℝ :=
  (∫ t in 0..l.T, Pout (l.u t))/l.T

def lapReward {ι : Type*} [Fintype ι] (γ : ι → ℝ) (l : Lap ι) : ℝ :=
  (∫ t in 0..l.T, ∑ j, γ j*l.q j t)/l.T

def lapValue {ι : Type*} [Fintype ι] (S : ι → ℝ → ℝ) (γ : ι → ℝ)
    (Pout : ℝ → ℝ) (L α P : ℝ) : ℝ :=
  value (lapValid S L α) (lapPower Pout) (lapReward γ) P

theorem lap_reward_bound {ι : Type*} [Fintype ι] (S : ι → ℝ → ℝ)
    (γ : ι → ℝ) (L α : ℝ) (l : Lap ι)
    (hγ : ∀ j, 0 ≤ γ j) (h : lapValid S L α l) :
    lapReward γ l ≤ ∑ j, γ j := by
  obtain ⟨hT, _, _, _, _, _, hq, hqb, _, _⟩ := h
  have hc : Continuous (fun t => ∑ j, γ j*l.q j t) :=
    continuous_finsetSum _ (fun j _ => continuous_const.mul (hq j))
  have hm := integral_mono_on (μ := volume) hT.le (hc.intervalIntegrable 0 l.T)
    (continuous_const.intervalIntegrable 0 l.T)
    (fun t ht => show (∑ j, γ j*l.q j t) ≤ ∑ j, γ j from
      Finset.sum_le_sum (fun j _ => by
        simpa using mul_le_mul_of_nonneg_left (hqb j t ht).2 (hγ j)))
  rw [intervalIntegral.integral_const] at hm
  unfold lapReward
  apply (div_le_iff₀ hT).2
  simpa [smul_eq_mul, mul_comm] using hm

/-- Manuscript Proposition thm:value-monotonicity, instantiated with the
actual finite-node lap objective and constraints. Boundedness is proved,
not assumed. Only feasibility at the lower power must be supplied. -/
theorem lap_value_monotone {ι : Type*} [Fintype ι] (S : ι → ℝ → ℝ)
    (γ : ι → ℝ) (Pout : ℝ → ℝ) (L α P₁ P₂ : ℝ)
    (hγ : ∀ j, 0 ≤ γ j) (hP : P₁ ≤ P₂)
    (hne : (admissible (lapValid S L α) (lapPower Pout) P₁).Nonempty) :
    lapValue S γ Pout L α P₁ ≤ lapValue S γ Pout L α P₂ := by
  apply value_monotonicity _ _ _ hP hne
  refine ⟨∑ j, γ j, ?_⟩
  rintro R ⟨l, hl, rfl⟩
  exact lap_reward_bound S γ L α l hγ hl.1

/-- Differentiability at an interior feasible power implies nonnegative
marginal value. No global feasibility at arbitrary negative powers is needed. -/
theorem derivative_on_feasible_interval {V : ℝ → ℝ} {P d a b : ℝ}
    (hP : P ∈ Ioo a b) (hm : MonotoneOn V (Ioo a b))
    (hd : HasDerivAt V d P) : 0 ≤ d := by
  rw [← hd.deriv, ← derivWithin_of_mem_nhds (Ioo_mem_nhds hP.1 hP.2)]
  exact hm.derivWithin_nonneg

/-- The path endpoint condition recovers the distance traveled, by FTC. -/
theorem lap_distance {ι : Type*} (S : ι → ℝ → ℝ) (L α : ℝ)
    (l : Lap ι) (h : lapValid S L α l) : (∫ t in 0..l.T, l.u t) = L := by
  obtain ⟨hT, hu, _, h0, hL, hs, _, _, _, _⟩ := h
  have hi := integral_eq_sub_of_hasDerivAt
    (fun t ht => hs t (by simpa [uIcc_of_le hT.le] using ht))
    (hu.intervalIntegrable 0 l.T)
  rw [h0, hL, sub_zero] at hi
  exact hi

/-- Equation eq:pmp:hamiltonian uses a running coefficient L/T:
the integral with this coefficient is L times R. -/
theorem average_reward_rescaling {ι : Type*} [Fintype ι] (γ : ι → ℝ)
    (l : Lap ι) (L : ℝ) :
    (∫ t in 0..l.T, (L/l.T)*(∑ j, γ j*l.q j t)) = L*lapReward γ l := by
  rw [intervalIntegral.integral_const_mul]
  unfold lapReward
  ring

/-- The negative derivative at the averaged equilibrium for positive
mean sensing, as used in the paper's stability calculation. -/
theorem averaged_jacobian_negative (S α : ℝ) (hS : 0 < S) (hα : 0 < α) :
    deriv (clarityField S α) (equilibrium S α) < 0 := by
  have hr := equilibrium_mem S α hS.le hα
  rw [(clarityField_derivative S α _).deriv]
  have h1 := mul_nonneg hS.le (sub_nonneg.mpr hr.2)
  have h2 : 0 < equilibrium S α := by unfold equilibrium; positivity
  have h3 := mul_pos hα h2
  linarith

end PeriodicIVE
