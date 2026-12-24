import Verification.Basic
import Verification.BatteryTrajectory
import Verification.Costate
import Verification.HighSpeed
import Verification.Model
import Verification.OptimalControl
import Verification.PMP
import Verification.SpeedScaling
import Verification.TLapSensitivity
import Lean.Util.CollectAxioms
import Lean.Elab.Command

/-!
Manuscript coverage audit (paper/root.tex, active Section III):
* thm:value-monotonicity: lap_value_monotone, derivative_on_feasible_interval, battery_power_shift.
* prop:uniqueness: unique_pointwise_maximizer (interior stationarity, positive multiplier, positive curvature).
* prop:continuity: marginal_power_strictMono, speed_continuity.
* lem:costate-positivity: clarity_coefficient_pos, periodic_costate_positive.
* prop:non-uniform-speed: acceleration_derivative, acceleration.
* cor:uniform-speed: constant_speed_of_zero_gradient; cancellation must be established separately.
* lem:limiting_clarity: high_speed_saturation, high_speed_uniform_bound, equilibrium_unique, constant_speed_average.
PMP: calculus and fractional-objective equivalence are checked, but the general PMP,
free-time transversality, multiplier envelope identity, and existence of optimal/periodic
trajectories are not assumed as axioms or claimed as theorems here.
The appendix sources not included by root.tex and empirical simulation results
are not certified as manuscript theorems. Existing exploratory scripts are imported
and their statements are checked within their original explicit analytic assumptions.
Each declaration below reports its transitive kernel dependencies. Expected classical
axioms are propext, Classical.choice, Quot.sound; no sorryAx or custom axiom is permitted.
-/

open Lean Elab Command in
/-- Fail the default build if a verified statement acquires a nonstandard axiom. -/
elab "assert_standard_axioms " n:ident : command => do
  let name ← liftCoreM <| Lean.Elab.realizeGlobalConstNoOverloadWithInfo n
  let axioms ← Lean.collectAxioms name
  for ax in axioms do
    unless ax == ``propext || ax == ``Classical.choice || ax == ``Quot.sound do
      throwError "{n} depends on unexpected axiom {ax}"

-- Basic.lean
#print axioms PeriodicIVE.covariance_clarity_range
assert_standard_axioms PeriodicIVE.covariance_clarity_range
#print axioms PeriodicIVE.gaussian_sensing_nonneg
assert_standard_axioms PeriodicIVE.gaussian_sensing_nonneg
#print axioms PeriodicIVE.cubic_energy_derivative
assert_standard_axioms PeriodicIVE.cubic_energy_derivative
#print axioms PeriodicIVE.cubic_energy_curvature
assert_standard_axioms PeriodicIVE.cubic_energy_curvature
#print axioms PeriodicIVE.cubic_energy_positive_marginal
assert_standard_axioms PeriodicIVE.cubic_energy_positive_marginal

-- BatteryTrajectory.lean
#print axioms battery_trajectory_preservation
assert_standard_axioms battery_trajectory_preservation
#print axioms battery_trajectory_preservation_strict
assert_standard_axioms battery_trajectory_preservation_strict

-- Costate.lean
#print axioms PeriodicIVE.integratingFactor_derivative
assert_standard_axioms PeriodicIVE.integratingFactor_derivative
#print axioms PeriodicIVE.clarity_coefficient_pos
assert_standard_axioms PeriodicIVE.clarity_coefficient_pos
#print axioms PeriodicIVE.periodic_costate_positive
assert_standard_axioms PeriodicIVE.periodic_costate_positive
#print axioms PeriodicIVE.periodic_costate_closed_form
assert_standard_axioms PeriodicIVE.periodic_costate_closed_form
#print axioms PeriodicIVE.zero_sensing_boundary
assert_standard_axioms PeriodicIVE.zero_sensing_boundary

-- HighSpeed.lean
#print axioms PeriodicIVE.equilibrium_mem
assert_standard_axioms PeriodicIVE.equilibrium_mem
#print axioms PeriodicIVE.equilibrium_zero
assert_standard_axioms PeriodicIVE.equilibrium_zero
#print axioms PeriodicIVE.clarityField_strictAnti
assert_standard_axioms PeriodicIVE.clarityField_strictAnti
#print axioms PeriodicIVE.equilibrium_unique
assert_standard_axioms PeriodicIVE.equilibrium_unique
#print axioms PeriodicIVE.high_speed_uniform_bound
assert_standard_axioms PeriodicIVE.high_speed_uniform_bound
#print axioms PeriodicIVE.high_speed_average_bound
assert_standard_axioms PeriodicIVE.high_speed_average_bound
#print axioms PeriodicIVE.high_speed_saturation
assert_standard_axioms PeriodicIVE.high_speed_saturation

-- Model.lean
#print axioms PeriodicIVE.lap_reward_bound
assert_standard_axioms PeriodicIVE.lap_reward_bound
#print axioms PeriodicIVE.lap_value_monotone
assert_standard_axioms PeriodicIVE.lap_value_monotone
#print axioms PeriodicIVE.derivative_on_feasible_interval
assert_standard_axioms PeriodicIVE.derivative_on_feasible_interval
#print axioms PeriodicIVE.lap_distance
assert_standard_axioms PeriodicIVE.lap_distance
#print axioms PeriodicIVE.average_reward_rescaling
assert_standard_axioms PeriodicIVE.average_reward_rescaling
#print axioms PeriodicIVE.averaged_jacobian_negative
assert_standard_axioms PeriodicIVE.averaged_jacobian_negative

-- OptimalControl.lean
#print axioms PeriodicIVE.value_monotonicity
assert_standard_axioms PeriodicIVE.value_monotonicity
#print axioms PeriodicIVE.value_derivative_nonneg
assert_standard_axioms PeriodicIVE.value_derivative_nonneg
#print axioms PeriodicIVE.battery_power_shift
assert_standard_axioms PeriodicIVE.battery_power_shift
#print axioms PeriodicIVE.hamiltonian_control_derivative
assert_standard_axioms PeriodicIVE.hamiltonian_control_derivative
#print axioms PeriodicIVE.stationarity
assert_standard_axioms PeriodicIVE.stationarity
#print axioms PeriodicIVE.unique_pointwise_maximizer
assert_standard_axioms PeriodicIVE.unique_pointwise_maximizer
#print axioms PeriodicIVE.marginal_power_strictMono
assert_standard_axioms PeriodicIVE.marginal_power_strictMono
#print axioms PeriodicIVE.speed_continuity
assert_standard_axioms PeriodicIVE.speed_continuity
#print axioms PeriodicIVE.acceleration
assert_standard_axioms PeriodicIVE.acceleration
#print axioms PeriodicIVE.acceleration_derivative
assert_standard_axioms PeriodicIVE.acceleration_derivative
#print axioms PeriodicIVE.constant_speed_of_zero_gradient
assert_standard_axioms PeriodicIVE.constant_speed_of_zero_gradient
#print axioms PeriodicIVE.equal_weights_not_enough
assert_standard_axioms PeriodicIVE.equal_weights_not_enough
#print axioms PeriodicIVE.no_positive_stationary_speed
assert_standard_axioms PeriodicIVE.no_positive_stationary_speed

-- PMP.lean
#print axioms PeriodicIVE.fractional_objective_equivalence
assert_standard_axioms PeriodicIVE.fractional_objective_equivalence
#print axioms PeriodicIVE.constant_speed_average
assert_standard_axioms PeriodicIVE.constant_speed_average
#print axioms PeriodicIVE.spatial_clarity_ode
assert_standard_axioms PeriodicIVE.spatial_clarity_ode
#print axioms PeriodicIVE.clarityField_derivative
assert_standard_axioms PeriodicIVE.clarityField_derivative
#print axioms PeriodicIVE.clarity_costate_equation
assert_standard_axioms PeriodicIVE.clarity_costate_equation
#print axioms PeriodicIVE.spatial_hamiltonian_derivative
assert_standard_axioms PeriodicIVE.spatial_hamiltonian_derivative
#print axioms PeriodicIVE.battery_hamiltonian_derivative
assert_standard_axioms PeriodicIVE.battery_hamiltonian_derivative
#print axioms PeriodicIVE.control_hessian
assert_standard_axioms PeriodicIVE.control_hessian
#print axioms PeriodicIVE.monotonicity_not_strict
assert_standard_axioms PeriodicIVE.monotonicity_not_strict
#print axioms PeriodicIVE.initial_battery_independence
assert_standard_axioms PeriodicIVE.initial_battery_independence

-- SpeedScaling.lean
#print axioms SpeedScaling.gap_identity
assert_standard_axioms SpeedScaling.gap_identity
#print axioms SpeedScaling.gap_nonneg
assert_standard_axioms SpeedScaling.gap_nonneg
#print axioms SpeedScaling.gap_pos
assert_standard_axioms SpeedScaling.gap_pos
#print axioms SpeedScaling.primitive_derivative
assert_standard_axioms SpeedScaling.primitive_derivative
#print axioms SpeedScaling.sensitivity_filter
assert_standard_axioms SpeedScaling.sensitivity_filter
#print axioms SpeedScaling.periodic_primitive_integral
assert_standard_axioms SpeedScaling.periodic_primitive_integral
#print axioms SpeedScaling.reward_identity
assert_standard_axioms SpeedScaling.reward_identity
#print axioms SpeedScaling.reward_sensitivity_positive
assert_standard_axioms SpeedScaling.reward_sensitivity_positive
#print axioms SpeedScaling.finite_scaling
assert_standard_axioms SpeedScaling.finite_scaling
#print axioms SpeedScaling.energy_scale_exists_unique
assert_standard_axioms SpeedScaling.energy_scale_exists_unique
#print axioms SpeedScaling.battery_endpoint
assert_standard_axioms SpeedScaling.battery_endpoint
#print axioms SpeedScaling.strict_value_transfer
assert_standard_axioms SpeedScaling.strict_value_transfer
#print axioms SpeedScaling.constant_sensing_counterexample
assert_standard_axioms SpeedScaling.constant_sensing_counterexample

-- TLapSensitivity.lean
#print axioms lap_time_sensitivity
assert_standard_axioms lap_time_sensitivity
