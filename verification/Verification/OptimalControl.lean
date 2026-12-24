import Mathlib

/-! Certificates for the active manuscript, Section III.
The necessary conditions are conditional on a normal PMP extremal; this file
does not assert an infinite-dimensional PMP or a sensitivity/envelope theorem.
The Hamiltonian uses the running reward coefficient fixed at the extremal. -/

open Set Filter Topology MeasureTheory intervalIntegral
open scoped BigOperators
noncomputable section
namespace PeriodicIVE

def admissible {U : Type*} (valid : U → Prop) (power : U → ℝ) (P : ℝ) : Set U :=
  {u | valid u ∧ power u ≤ P}

def value {U : Type*} (valid : U → Prop) (power reward : U → ℝ) (P : ℝ) : ℝ :=
  sSup (reward '' admissible valid power P)

/-- thm:value-monotonicity: no attainment assumption is needed. The real
supremum does require a nonempty feasible set and bounded rewards. -/
theorem value_monotonicity {U : Type*} (valid : U → Prop) (power reward : U → ℝ)
    {P₁ P₂ : ℝ} (hP : P₁ ≤ P₂)
    (hne : (admissible valid power P₁).Nonempty)
    (hb : BddAbove (reward '' admissible valid power P₂)) :
    value valid power reward P₁ ≤ value valid power reward P₂ := by
  apply csSup_le_csSup hb (hne.image reward)
  exact image_mono (fun u hu => ⟨hu.1, hu.2.trans hP⟩)

/-- Differentiable monotone values have nonnegative marginal value. -/
theorem value_derivative_nonneg {V : ℝ → ℝ} {P d : ℝ}
    (hm : Monotone V) (hd : HasDerivAt V d P) : 0 ≤ d := by
  rw [← hd.deriv]
  exact hm.deriv_nonneg

/-- Battery accounting for the *same* control under different input powers. -/
theorem battery_power_shift (b₁ b₂ p : ℝ → ℝ) (P₁ P₂ : ℝ)
    (h₁ : ∀ t, HasDerivAt b₁ (P₁ - p t) t)
    (h₂ : ∀ t, HasDerivAt b₂ (P₂ - p t) t)
    (h0 : b₂ 0 = b₁ 0) :
    ∀ t, b₂ t = b₁ t + (P₂-P₁)*t := by
  have h : ∀ t, HasDerivAt (fun x => b₂ x - b₁ x - (P₂-P₁)*x) 0 t := by
    intro t
    convert ((h₂ t).sub (h₁ t)).sub ((hasDerivAt_id t).const_mul (P₂-P₁)) using 1 <;> first | rfl | ring
  intro t
  have he := is_const_of_deriv_eq_zero (fun x => (h x).differentiableAt)
    (fun x => (h x).deriv) t 0
  linarith

/-- The control-dependent part of the manuscript's Hamiltonian. -/
def controlHamiltonian (P : ℝ → ℝ) (ls lb : ℝ) (u : ℝ) : ℝ :=
  ls*u - lb*P u

theorem hamiltonian_control_derivative {P : ℝ → ℝ} {ls lb u dp : ℝ}
    (hp : HasDerivAt P dp u) :
    HasDerivAt (controlHamiltonian P ls lb) (ls-lb*dp) u := by
  convert ((hasDerivAt_id u).const_mul ls).sub (hp.const_mul lb) using 1 <;> first | rfl | ring

theorem stationarity {P : ℝ → ℝ} {ls lb u dp : ℝ}
    (hp : HasDerivAt P dp u) (hb : lb ≠ 0)
    (hs : deriv (controlHamiltonian P ls lb) u = 0) : dp = ls/lb := by
  rw [(hamiltonian_control_derivative (ls := ls) (lb := lb) hp).deriv] at hs
  apply (eq_div_iff hb).2
  linarith

/-- prop:uniqueness, with an existing positive stationary control, and
the stronger curvature assumption stated in Section II. -/
theorem unique_pointwise_maximizer (P p' p'' : ℝ → ℝ) (ls lb u : ℝ)
    (hb : 0 < lb) (hu : 0 < u)
    (hP : ∀ x > 0, HasDerivAt P (p' x) x)
    (hP' : ∀ x > 0, HasDerivAt p' (p'' x) x)
    (hcurv : ∀ x > 0, 0 < p'' x)
    (hs : p' u = ls/lb) :
    ∀ v > 0, v ≠ u → controlHamiltonian P ls lb v < controlHamiltonian P ls lb u := by
  have hm : StrictMonoOn p' (Ioi 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
    · exact fun x hx => (hP' x hx).continuousAt.continuousWithinAt
    · intro x hx
      rw [interior_Ioi] at hx
      rw [(hP' x hx).deriv]
      exact hcurv x hx
  have hsd : ls = lb*p' u := by
    have h := (eq_div_iff hb.ne').mp hs
    linarith
  intro v hv hne
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · have hh : StrictMonoOn (controlHamiltonian P ls lb) (Icc v u) := by
      apply strictMonoOn_of_deriv_pos (convex_Icc v u)
      · intro x hx
        exact (hamiltonian_control_derivative (ls := ls) (lb := lb)
          (hP x (hv.trans_le hx.1))).continuousAt.continuousWithinAt
      · intro x hx
        rw [interior_Icc] at hx
        have hxpos := hv.trans hx.1
        rw [(hamiltonian_control_derivative (ls := ls) (lb := lb) (hP x hxpos)).deriv, hsd]
        exact sub_pos.mpr (mul_lt_mul_of_pos_left (hm hxpos hu hx.2) hb)
    exact hh ⟨le_rfl, hlt.le⟩ ⟨hlt.le, le_rfl⟩ hlt
  · have hh : StrictAntiOn (controlHamiltonian P ls lb) (Icc u v) := by
      apply strictAntiOn_of_deriv_neg (convex_Icc u v)
      · intro x hx
        exact (hamiltonian_control_derivative (ls := ls) (lb := lb)
          (hP x (hu.trans_le hx.1))).continuousAt.continuousWithinAt
      · intro x hx
        rw [interior_Icc] at hx
        have hxpos := hu.trans hx.1
        rw [(hamiltonian_control_derivative (ls := ls) (lb := lb) (hP x hxpos)).deriv, hsd]
        exact sub_neg.mpr (mul_lt_mul_of_pos_left (hm hu hxpos hx.1) hb)
    exact hh ⟨le_rfl, hgt.le⟩ ⟨hgt.le, le_rfl⟩ hgt

/-- The Section II positive-curvature assumption implies strict monotonicity
of marginal power on the entire positive speed domain. -/
theorem marginal_power_strictMono (p' p'' : ℝ → ℝ)
    (hP' : ∀ x > 0, HasDerivAt p' (p'' x) x)
    (hcurv : ∀ x > 0, 0 < p'' x) : StrictMonoOn p' (Ioi 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
  · exact fun x hx => (hP' x hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    rw [(hP' x hx).deriv]
    exact hcurv x hx

/-- prop:continuity: inverse of the strictly increasing marginal-power map,
proved directly via the upper and lower speed brackets. -/
theorem speed_continuity (p' u ls : ℝ → ℝ) (lb : ℝ)
    (hb : lb ≠ 0) (hu : ∀ t, 0 < u t)
    (hm : StrictMonoOn p' (Ioi 0)) (hc : Continuous ls)
    (hs : ∀ t, p' (u t) = ls t / lb) : Continuous u := by
  rw [continuous_iff_continuousAt]
  intro t
  rw [Metric.continuousAt_iff]
  intro ε hε
  let δ := min (ε/2) (u t/2)
  have hδ : 0 < δ := lt_min (by positivity) (half_pos (hu t))
  have hδε : δ < ε := lt_of_le_of_lt (min_le_left ..) (by linarith)
  have hlo : 0 < u t - δ := by
    have := min_le_right (ε/2) (u t/2)
    dsimp [δ]
    linarith [hu t]
  have hhi : 0 < u t + δ := by linarith [hu t]
  have hleft := hm hlo (hu t) (show u t - δ < u t by linarith)
  have hright := hm (hu t) hhi (show u t < u t + δ by linarith)
  have hcont : Continuous (fun x => ls x / lb) := hc.div_const lb
  have hnear : ∀ᶠ x in 𝓝 t, ls x / lb ∈ Ioo (p' (u t-δ)) (p' (u t+δ)) :=
    hcont.continuousAt (Ioo_mem_nhds (by rw [← hs t]; exact hleft) (by rw [← hs t]; exact hright))
  have hnear' : ∀ᶠ x in 𝓝 t, dist (u x) (u t) < ε := by
    filter_upwards [hnear] with x hx
    rw [← hs x] at hx
    have hxl : u t-δ < u x := by
      by_contra! hn
      exact (not_lt_of_ge (hm.monotoneOn (hu x) hlo hn)) hx.1
    have hxr : u x < u t+δ := by
      by_contra! hn
      exact (not_lt_of_ge (hm.monotoneOn hhi (hu x) hn)) hx.2
    rw [Real.dist_eq, abs_lt]
    constructor <;> linarith
  exact Metric.eventually_nhds_iff.mp hnear'

/-- prop:non-uniform-speed: differentiate the marginal-power stationarity
condition by the chain rule, then use the spatial costate equation. -/
theorem acceleration (p' u ls : ℝ → ℝ) (lb t du curvature ξ : ℝ)
    (hb : 0 < lb) (hk : 0 < curvature)
    (hp : HasDerivAt p' curvature (u t))
    (hud : HasDerivAt u du t)
    (hls : HasDerivAt ls (-ξ) t)
    (hs : ∀ x, p' (u x) = ls x/lb) :
    du = -ξ/(lb*curvature) ∧ (0 < ξ → du < 0) ∧ (ξ < 0 → 0 < du) ∧ (ξ = 0 → du = 0) := by
  have hd := hp.comp t hud
  have he : p' ∘ u = fun x => ls x / lb := funext hs
  rw [he] at hd
  have h := hd.unique (hls.div_const lb)
  have heq : du = -ξ/(lb*curvature) := by
    apply (eq_div_iff (mul_ne_zero hb.ne' hk.ne')).2
    field_simp [hb.ne'] at h
    linarith
  refine ⟨heq, ?_, ?_, ?_⟩ <;> rw [heq]
  · intro hξ
    exact div_neg_of_neg_of_pos (neg_neg_of_pos hξ) (mul_pos hb hk)
  · intro hξ
    exact div_pos (neg_pos.mpr hξ) (mul_pos hb hk)
  · intro hξ
    simp [hξ]

/-- Differentiability itself follows from continuity and the locally
invertible marginal-power map (no differentiability of u is assumed). -/
theorem acceleration_derivative (p' u ls : ℝ → ℝ) (lb t curvature ξ : ℝ)
    (hb : 0 < lb) (hk : 0 < curvature)
    (hp : HasDerivAt p' curvature (u t))
    (hc : ContinuousAt u t)
    (hls : HasDerivAt ls (-ξ) t)
    (hs : ∀ x, p' (u x) = ls x/lb) :
    HasDerivAt u (-ξ/(lb*curvature)) t := by
  have hd := HasDerivAt.of_comp_left hc hp (hls.div_const lb) hk.ne'
    (Filter.Eventually.of_forall hs)
  convert hd using 1 <;> first | rfl | simp [div_div]

/-- cor:uniform-speed, conditional on the aggregate gradient actually
vanishing. Equal weights alone do not prove that hypothesis. -/
theorem constant_speed_of_zero_gradient (p' u ls : ℝ → ℝ) (lb : ℝ)
    (hu : ∀ t, 0 < u t) (hm : StrictMonoOn p' (Ioi 0))
    (hg : ∀ t, HasDerivAt ls 0 t)
    (hs : ∀ t, p' (u t) = ls t/lb) : ∀ t, u t = u 0 := by
  intro t
  apply hm.injOn (hu t) (hu 0)
  rw [hs t, hs 0, is_const_of_deriv_eq_zero (fun x => (hg x).differentiableAt)
    (fun x => (hg x).deriv) t 0]

/-- Opposite sensing slopes and equal weights do not force cancellation
when nodal clarity/costates differ. This is a pointwise obstruction,
not a counterexample constructed from a full optimal extremal. -/
theorem equal_weights_not_enough :
    (1:ℝ)*1*(1-1/4)^2 + 1*(-1)*(1-3/4)^2 ≠ 0 := by norm_num

/-- Under strict curvature the stationarity equation may have no *positive*
solution if the spatial costate is zero (cubic propulsion example). -/
theorem no_positive_stationary_speed (u : ℝ) (hu : 0 < u) :
    (3:ℝ)*u^2 ≠ 0 := by positivity

end PeriodicIVE
