import Mathlib

/-! Elementary properties of the information and energy models in Section II. -/
noncomputable section
namespace PeriodicIVE

theorem covariance_clarity_range (sigma : ℝ) (hsigma : 0 ≤ sigma) :
    0 < 1/(1+sigma) ∧ 1/(1+sigma) ≤ 1 := by
  have hd : 0 < 1+sigma := by linarith
  exact ⟨div_pos zero_lt_one hd, (div_le_one hd).2 (by linarith)⟩

theorem gaussian_sensing_nonneg (S₀ d σ : ℝ) (hS : 0 ≤ S₀) :
    0 ≤ S₀ * Real.exp (-d^2/(2*σ^2)) :=
  mul_nonneg hS (Real.exp_nonneg _)

theorem cubic_energy_derivative (kh km u : ℝ) :
    HasDerivAt (fun x => kh + km*x^3) (3*km*u^2) u := by
  convert (((hasDerivAt_id u).pow 3).const_mul km).const_add kh using 1 <;>
    first | rfl | simp [id] <;> ring

theorem cubic_energy_curvature (km u : ℝ) :
    HasDerivAt (fun x => 3*km*x^2) (6*km*u) u := by
  convert ((hasDerivAt_id u).pow 2).const_mul (3*km) using 1 <;>
    first | rfl | simp [id] <;> ring

theorem cubic_energy_positive_marginal (km u : ℝ) (hkm : 0 < km) (hu : 0 < u) :
    0 < 3*km*u^2 ∧ 0 < 6*km*u := by
  constructor <;> positivity

end PeriodicIVE
