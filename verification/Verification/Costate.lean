import Mathlib

/-! Lemma lem:costate-positivity, with the actual integrating factor,
periodicity and the fundamental theorem of calculus. -/
open Set MeasureTheory intervalIntegral
noncomputable section
namespace PeriodicIVE

def integratingFactor (A : ℝ → ℝ) (t : ℝ) : ℝ :=
  Real.exp (-∫ x in 0..t, A x)

theorem integratingFactor_derivative (A : ℝ → ℝ) (hc : Continuous A) (t : ℝ) :
    HasDerivAt (integratingFactor A) (-A t * integratingFactor A t) t := by
  have hd := intervalIntegral.integral_hasDerivAt_right (hc.intervalIntegrable 0 t)
    (hc.stronglyMeasurableAtFilter volume (nhds t)) hc.continuousAt
  unfold integratingFactor
  convert hd.neg.exp using 1 <;> first | rfl | simp [Pi.neg_def, mul_comm]

/-- The coefficient of the linear clarity costate equation is positive
for interior clarity and positive decay, even at zero instantaneous sensing. -/
theorem clarity_coefficient_pos {S α q : ℝ} (hS : 0 ≤ S) (hα : 0 < α)
    (hq : 0 < q) (hq' : q ≤ 1) : 0 < 2*(S*(1-q)+α*q) := by
  have h₁ := mul_nonneg hS (sub_nonneg.mpr hq')
  have h₂ := mul_pos hα hq
  linarith

/-- Positivity follows from the actual differential equation, not an
assumption that the manuscript's closed-form expression is positive. -/
theorem periodic_costate_positive (A lam : ℝ → ℝ) (T c : ℝ)
    (hT : 0 < T) (hc : 0 < c) (hA : Continuous A)
    (hAp : ∀ t ∈ Icc 0 T, 0 < A t)
    (hper : lam T = lam 0)
    (hode : ∀ t, HasDerivAt lam (A t * lam t - c) t) :
    ∀ t ∈ Icc 0 T, 0 < lam t := by
  let μ := integratingFactor A
  have hμp : ∀ t, 0 < μ t := fun t => Real.exp_pos _
  have hμ0 : μ 0 = 1 := by simp [μ, integratingFactor]
  have hμc : Continuous μ := continuous_iff_continuousAt.mpr
    (fun t => (integratingFactor_derivative A hA t).continuousAt)
  have hIA : 0 < ∫ x in 0..T, A x :=
    intervalIntegral.integral_pos hT hA.continuousOn
      (fun t ht => (hAp t ⟨ht.1.le, ht.2⟩).le) ⟨T, ⟨hT.le, le_rfl⟩, hAp T ⟨hT.le, le_rfl⟩⟩
  have hμT : μ T < 1 := by
    change Real.exp (-∫ x in 0..T, A x) < 1
    exact Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr hIA)
  have hd : ∀ t, HasDerivAt (fun x => μ x * lam x) (-c * μ t) t := by
    intro t
    convert (integratingFactor_derivative A hA t).mul (hode t) using 1 <;>
      first | rfl | ring
  have hFTC : ∀ a b : ℝ, μ b * lam b - μ a * lam a = -c * (∫ x in a..b, μ x) := by
    intro a b
    rw [← intervalIntegral.integral_const_mul]
    exact (integral_eq_sub_of_hasDerivAt (fun x _ => hd x)
      ((continuous_const.mul hμc).intervalIntegrable a b)).symm
  have htotal := hFTC 0 T
  rw [hper, hμ0, one_mul] at htotal
  have hI : 0 < ∫ x in 0..T, μ x :=
    intervalIntegral.integral_pos hT hμc.continuousOn
      (fun x _ => (hμp x).le) ⟨0, ⟨le_rfl, hT.le⟩, hμp 0⟩
  have hlam0 : 0 < lam 0 := by
    by_contra! hn
    have hh := mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr hμT.le) hn
    have hneg := mul_neg_of_neg_of_pos (neg_lt_zero.mpr hc) hI
    nlinarith
  intro t ht
  have hpart := hFTC t T
  rw [hper] at hpart
  have htail : 0 ≤ ∫ x in t..T, μ x :=
    intervalIntegral.integral_nonneg ht.2 (fun x _ => (hμp x).le)
  have hprod : 0 < μ t * lam t := by
    have hh := mul_pos (hμp T) hlam0
    have hneg := mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hc.le) htail
    linarith
  exact pos_of_mul_pos_right hprod (hμp t).le

/-- Equation eq:costate-closed-form itself. Solving the integrating-factor
balance at the two endpoints gives the formula printed in the manuscript. -/
theorem periodic_costate_closed_form (A lam : ℝ → ℝ) (T c t : ℝ)
    (hT : 0 < T) (hA : Continuous A)
    (hAp : ∀ x ∈ Icc 0 T, 0 < A x)
    (hper : lam T = lam 0)
    (hode : ∀ x, HasDerivAt lam (A x * lam x - c) x) :
    let μ := integratingFactor A
    lam t = c / μ t *
      (μ T / (1 - μ T) * (∫ x in 0..t, μ x) +
        1 / (1 - μ T) * (∫ x in t..T, μ x)) := by
  let μ := integratingFactor A
  have hμp : ∀ x, 0 < μ x := fun x => Real.exp_pos _
  have hμ0 : μ 0 = 1 := by simp [μ, integratingFactor]
  have hμc : Continuous μ := continuous_iff_continuousAt.mpr
    (fun x => (integratingFactor_derivative A hA x).continuousAt)
  have hIA : 0 < ∫ x in 0..T, A x :=
    intervalIntegral.integral_pos hT hA.continuousOn
      (fun x hx => (hAp x ⟨hx.1.le, hx.2⟩).le)
      ⟨T, ⟨hT.le, le_rfl⟩, hAp T ⟨hT.le, le_rfl⟩⟩
  have hμT : μ T < 1 := Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr hIA)
  have hd : ∀ x, HasDerivAt (fun y => μ y * lam y) (-c * μ x) x := by
    intro x
    convert (integratingFactor_derivative A hA x).mul (hode x) using 1 <;>
      first | rfl | ring
  have hFTC : ∀ a b : ℝ, μ b * lam b - μ a * lam a = -c * (∫ x in a..b, μ x) := by
    intro a b
    rw [← intervalIntegral.integral_const_mul]
    exact (integral_eq_sub_of_hasDerivAt (fun x _ => hd x)
      ((continuous_const.mul hμc).intervalIntegrable a b)).symm
  have htotal := hFTC 0 T
  rw [hper, hμ0, one_mul] at htotal
  have hsplit := integral_add_adjacent_intervals (μ := volume) (hμc.intervalIntegrable 0 t)
    (hμc.intervalIntegrable t T)
  have hzero : lam 0 = c * (∫ x in 0..T, μ x) / (1-μ T) := by
    apply (eq_div_iff (sub_pos.mpr hμT).ne').2
    linarith
  have ht := hFTC t T
  rw [hper, hzero, ← hsplit] at ht
  change lam t = c / μ t *
    (μ T / (1 - μ T) * (∫ x in 0..t, μ x) +
      1 / (1 - μ T) * (∫ x in t..T, μ x))
  -- use the two endpoint balances after clearing the nonzero denominators
  field_simp [(hμp t).ne', (sub_pos.mpr hμT).ne'] at ht ⊢
  linarith

/-- If sensing is identically zero, q = 0 is consistent with the clarity
dynamics. Thus interior clarity cannot be inferred solely from its definition. -/
theorem zero_sensing_boundary (α : ℝ) :
    (0:ℝ)*(1-0)^2 - α*0^2 = 0 := by ring
end PeriodicIVE
