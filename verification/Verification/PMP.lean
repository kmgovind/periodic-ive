import Verification.OptimalControl
import Verification.HighSpeed

/-! Algebra and calculus behind the normal-PMP equations in Section III-B.
This is not a formal proof of the maximum principle for this free-final-time
problem. In particular the terminal transversality and multiplier sensitivity
conditions require separate justification.

For a fractional objective, fixing the extremal ratio R* gives the equivalent
objective integral(reward - R*). The subtracted constant affects free-time
transversality but not the state/control partial derivatives. -/
open Set MeasureTheory intervalIntegral
open scoped BigOperators
noncomputable section
namespace PeriodicIVE

theorem fractional_objective_equivalence {U : Type*} (J T : U → ℝ)
    (feasible : Set U) (uStar : U) (hT : ∀ u ∈ feasible, 0 < T u) :
    (∀ u ∈ feasible, J u / T u ≤ J uStar / T uStar) ↔
      ∀ u ∈ feasible, J u - (J uStar / T uStar) * T u ≤ 0 := by
  constructor
  · intro h u hu
    exact sub_nonpos.mpr ((div_le_iff₀ (hT u hu)).1 (h u hu))
  · intro h u hu
    exact (div_le_iff₀ (hT u hu)).2 (sub_nonpos.mp (h u hu))

/-- Time/spatial average identity for a constant positive traversal speed. -/
theorem constant_speed_average (q : ℝ → ℝ) (L u : ℝ) (hL : 0 < L) (hu : 0 < u) :
    (∫ t in 0..(L/u), q (u*t))/(L/u) = (∫ s in 0..L, q s)/L := by
  rw [intervalIntegral.integral_comp_mul_left q hu.ne']
  have he : u*(L/u) = L := by field_simp
  rw [mul_zero, he]
  simp only [smul_eq_mul]
  field_simp

/-- Temporal dynamics become spatial dynamics by the chain rule. -/
theorem spatial_clarity_ode (q : ℝ → ℝ) (u s dq : ℝ)
    (hu : u ≠ 0) (h : HasDerivAt q dq (s/u)) :
    HasDerivAt (fun x => q (x/u)) (dq/u) s := by
  convert h.comp s ((hasDerivAt_id s).div_const u) using 1 <;>
    first | rfl | ring

/-- Information vector field partial derivative. -/
theorem clarityField_derivative (S α q : ℝ) :
    HasDerivAt (clarityField S α) (-2*S*(1-q)-2*α*q) q := by
  have h1 := ((hasDerivAt_const q (1:ℝ)).sub (hasDerivAt_id q)).pow 2
  have h2 := (hasDerivAt_id q).pow 2
  convert (h1.const_mul S).sub (h2.const_mul α) using 1 <;>
    first | rfl | simp [id, clarityField, Pi.sub_def] <;> ring

/-- Negative partial derivative of the Hamiltonian w.r.t. a nodal clarity. -/
theorem clarity_costate_equation (c γ lam S α q : ℝ) :
    HasDerivAt (fun x => c*γ*x + lam*clarityField S α x)
      (c*γ + lam*(-2*S*(1-q)-2*α*q)) q := by
  convert ((hasDerivAt_id q).const_mul (c*γ)).add
    ((clarityField_derivative S α q).const_mul lam) using 1 <;>
    first | rfl | ring

/-- Spatial partial derivative of the full finite-dimensional Hamiltonian;
the other terms do not depend explicitly on position. -/
theorem spatial_hamiltonian_derivative {ι : Type*} [Fintype ι]
    (S dS : ι → ℝ → ℝ) (lam q : ι → ℝ) (s C α : ℝ)
    (hS : ∀ j, HasDerivAt (S j) (dS j s) s) :
    HasDerivAt (fun x => C + ∑ j, lam j*clarityField (S j x) α (q j))
      (∑ j, lam j*dS j s*(1-q j)^2) s := by
  have hd : ∀ j : ι, HasDerivAt (fun x => lam j*clarityField (S j x) α (q j))
      (lam j*dS j s*(1-q j)^2) s := by
    intro j
    convert (((hS j).mul_const ((1-q j)^2)).sub_const (α*(q j)^2)).const_mul (lam j)
      using 1 <;> first | rfl | ring
  exact (HasDerivAt.fun_sum (fun j _ => hd j)).const_add C

/-- The battery coordinate is absent explicitly from the Hamiltonian. -/
theorem battery_hamiltonian_derivative (H b : ℝ) :
    HasDerivAt (fun _ : ℝ => H) 0 b := hasDerivAt_const b H

/-- Hessian of the pointwise control Hamiltonian. -/
theorem control_hessian (p' : ℝ → ℝ) (u ls lb curvature : ℝ)
    (hp : HasDerivAt p' curvature u) :
    HasDerivAt (fun x => ls - lb*p' x) (-lb*curvature) u := by
  convert (hasDerivAt_const u ls).sub (hp.const_mul lb) using 1 <;>
    first | rfl | ring

/-- A simple obstruction to deriving strict marginal value merely from
nondecreasing value: an energy-independent objective is monotone but flat. -/
theorem monotonicity_not_strict (P : ℝ) :
    Monotone (fun _ : ℝ => (1:ℝ)) ∧ deriv (fun _ : ℝ => (1:ℝ)) P = 0 := by
  exact ⟨monotone_const, (hasDerivAt_const P (1:ℝ)).deriv⟩

/-- Under the manuscript's average-power-only constraint, initial battery
does not enter the admissible set. This model therefore has identically zero
initial-battery sensitivity, independently of the power sensitivity.
Do not identify that derivative with a positive multiplier without specifying
an endpoint-energy parameter and justifying the envelope relation. -/
theorem initial_battery_independence {U : Type*} (valid : U → Prop)
    (power reward : U → ℝ) (P b : ℝ) :
    deriv (fun _ : ℝ => value valid power reward P) b = 0 :=
  (hasDerivAt_const b (value valid power reward P)).deriv

end PeriodicIVE
