import Mathlib

/-! lem:limiting_clarity: a direct periodic-balance proof of the high-speed
limit, rather than invoking an averaging theorem. The certificate applies
to any family of periodic solutions in [0,1] with the stated spatial ODE.
Existence of that family is not asserted here. -/
open Set Filter Topology MeasureTheory intervalIntegral
noncomputable section
namespace PeriodicIVE

def clarityField (S α q : ℝ) : ℝ := S*(1-q)^2 - α*q^2

def equilibrium (S α : ℝ) : ℝ :=
  Real.sqrt S / (Real.sqrt S + Real.sqrt α)

theorem equilibrium_mem (S α : ℝ) (hS : 0 ≤ S) (hα : 0 < α) :
    equilibrium S α ∈ Icc 0 1 := by
  have hp := Real.sqrt_pos.mpr hα
  have hs := Real.sqrt_nonneg S
  have hd : 0 < Real.sqrt S + Real.sqrt α := by linarith
  exact ⟨div_nonneg hs hd.le, (div_le_one hd).2 (by linarith)⟩

theorem equilibrium_zero (S α : ℝ) (hS : 0 ≤ S) (hα : 0 < α) :
    clarityField S α (equilibrium S α) = 0 := by
  have ha := Real.sq_sqrt hα.le
  have hs := Real.sq_sqrt hS
  have hd : Real.sqrt S + Real.sqrt α ≠ 0 :=
    ne_of_gt (add_pos_of_nonneg_of_pos (Real.sqrt_nonneg S) (Real.sqrt_pos.mpr hα))
  unfold clarityField equilibrium
  field_simp
  linear_combination S * ha - α * hs

theorem clarityField_strictAnti (S α : ℝ) (hS : 0 ≤ S) (hα : 0 < α) :
    StrictAntiOn (clarityField S α) (Icc 0 1) := by
  intro x hx y hy hxy
  unfold clarityField
  have h₁ : (1-y)^2 ≤ (1-x)^2 := by
    nlinarith [mul_nonneg (show 0 ≤ y-x by linarith) (show 0 ≤ 2-x-y by linarith [hx.2, hy.2])]
  have h₂ : x^2 < y^2 := by
    nlinarith [mul_pos (sub_pos.mpr hxy) (show 0 < y+x by linarith [hx.1])]
  linarith [mul_le_mul_of_nonneg_left h₁ hS, mul_lt_mul_of_pos_left h₂ hα]

theorem equilibrium_unique (S α q : ℝ) (hS : 0 ≤ S) (hα : 0 < α)
    (hq : q ∈ Icc 0 1) (hf : clarityField S α q = 0) : q = equilibrium S α := by
  apply (clarityField_strictAnti S α hS hα).injOn hq (equilibrium_mem S α hS hα)
  rw [hf, equilibrium_zero S α hS hα]

/-- The periodic balance and derivative bound imply a quantitative O(1/u)
uniform error for every positive speed. -/
theorem high_speed_uniform_bound (S q : ℝ → ℝ) (L α M u : ℝ)
    (hL : 0 < L) (hα : 0 < α) (hM : 0 ≤ M) (hu : 0 < u)
    (hS : Continuous S) (hq : Continuous q)
    (hSb : ∀ x ∈ Icc 0 L, S x ∈ Icc 0 M)
    (hqb : ∀ x ∈ Icc 0 L, q x ∈ Icc 0 1)
    (hper : q L = q 0)
    (hode : ∀ x ∈ Icc 0 L, HasDerivAt q (clarityField (S x) α (q x) / u) x) :
    ∀ x ∈ Icc 0 L, |q x - equilibrium ((∫ s in 0..L, S s)/L) α| ≤ (M+α)*L/u := by
  let avg := (∫ s in 0..L, S s)/L
  let r := equilibrium avg α
  let f := fun x => clarityField (S x) α (q x)
  let g := fun x => clarityField (S x) α r
  have havg : 0 ≤ avg := div_nonneg (integral_nonneg hL.le (fun x hx => (hSb x hx).1)) hL.le
  have hr := equilibrium_mem avg α havg hα
  have hf : Continuous f := by unfold f clarityField; fun_prop
  have hg : Continuous g := by unfold g clarityField; fun_prop
  have hfi : ∫ x in 0..L, f x = 0 := by
    have hh := integral_eq_sub_of_hasDerivAt
      (fun x hx => hode x (by simpa [uIcc_of_le hL.le] using hx))
      ((hf.div_const u).intervalIntegrable 0 L)
    change (∫ x in 0..L, f x / u) = q L - q 0 at hh
    rw [hper, sub_self, intervalIntegral.integral_div] at hh
    exact (div_eq_zero_iff.mp hh).resolve_right hu.ne'
  have hgi : ∫ x in 0..L, g x = 0 := by
    have he := equilibrium_zero avg α havg hα
    change avg*(1-r)^2 - α*r^2 = 0 at he
    unfold g clarityField
    rw [intervalIntegral.integral_sub (hS.mul_const _ |>.intervalIntegrable 0 L)
      (continuous_const.intervalIntegrable 0 L), intervalIntegral.integral_mul_const,
      intervalIntegral.integral_const]
    simp only [sub_zero, smul_eq_mul]
    dsimp [avg] at he
    field_simp [hL.ne'] at he
    linarith
  have hex : ∃ x ∈ Icc 0 L, q x = r := by
    by_contra! hn
    have hlt_or : q 0 < r ∨ r < q 0 := lt_or_gt_of_ne (hn 0 ⟨le_rfl, hL.le⟩)
    rcases hlt_or with hlt | hgt
    · have hall : ∀ x ∈ Icc 0 L, q x < r := by
        intro x hx
        by_contra! hx'
        obtain ⟨y, hy, he⟩ := intermediate_value_Icc hx.1 hq.continuousOn
          (show r ∈ Icc (q 0) (q x) from ⟨hlt.le, hx'⟩)
        exact hn y ⟨hy.1, hy.2.trans hx.2⟩ he
      have hh := integral_lt_integral_of_continuousOn_of_le_of_exists_lt hL
        hg.continuousOn hf.continuousOn
        (fun x hx => ((clarityField_strictAnti (S x) α (hSb x ⟨hx.1.le, hx.2⟩).1 hα)
          (hqb x ⟨hx.1.le, hx.2⟩) hr (hall x ⟨hx.1.le,hx.2⟩)).le)
        ⟨0, ⟨le_rfl, hL.le⟩, (clarityField_strictAnti (S 0) α (hSb 0 ⟨le_rfl,hL.le⟩).1 hα)
          (hqb 0 ⟨le_rfl,hL.le⟩) hr hlt⟩
      linarith
    · have hall : ∀ x ∈ Icc 0 L, r < q x := by
        intro x hx
        by_contra! hx'
        obtain ⟨y, hy, he⟩ := intermediate_value_Icc' hx.1 hq.continuousOn
          (show r ∈ Icc (q x) (q 0) from ⟨hx', hgt.le⟩)
        exact hn y ⟨hy.1, hy.2.trans hx.2⟩ he
      have hh := integral_lt_integral_of_continuousOn_of_le_of_exists_lt hL
        hf.continuousOn hg.continuousOn
        (fun x hx => ((clarityField_strictAnti (S x) α (hSb x ⟨hx.1.le, hx.2⟩).1 hα)
          hr (hqb x ⟨hx.1.le,hx.2⟩) (hall x ⟨hx.1.le,hx.2⟩)).le)
        ⟨0, ⟨le_rfl,hL.le⟩, (clarityField_strictAnti (S 0) α (hSb 0 ⟨le_rfl,hL.le⟩).1 hα)
          hr (hqb 0 ⟨le_rfl,hL.le⟩) hgt⟩
      linarith
  obtain ⟨y, hy, he⟩ := hex
  have hbound : ∀ x ∈ Icc 0 L, ‖deriv q x‖ ≤ (M+α)/u := by
    intro x hx
    rw [(hode x hx).deriv, Real.norm_eq_abs, abs_div, abs_of_pos hu]
    apply div_le_div_of_nonneg_right _ hu.le
    unfold clarityField
    have hs := hSb x hx
    have hq' := hqb x hx
    have hsq₁ : (1-q x)^2 ≤ 1 := by nlinarith [mul_nonneg hq'.1 (sub_nonneg.mpr hq'.2)]
    have hsq₂ : (q x)^2 ≤ 1 := by nlinarith [mul_nonneg hq'.1 (sub_nonneg.mpr hq'.2)]
    have h₁ := mul_le_mul_of_nonneg_left hsq₁ hs.1
    have h₂ := mul_le_mul_of_nonneg_left hsq₂ hα.le
    rw [abs_le]
    constructor <;> nlinarith [hs.2, mul_nonneg hs.1 (sq_nonneg (1-q x)), mul_nonneg hα.le (sq_nonneg (q x))]
  intro x hx
  have hh := Convex.norm_image_sub_le_of_norm_deriv_le
    (fun x hx => (hode x hx).differentiableAt) hbound (convex_Icc 0 L) hy hx
  rw [Real.norm_eq_abs, Real.norm_eq_abs, he] at hh
  have hdist : |x-y| ≤ L := by rw [abs_le]; constructor <;> linarith [hx.1,hx.2,hy.1,hy.2]
  have hc : 0 ≤ (M+α)/u := by positivity
  calc
    |q x-r| ≤ (M+α)/u * |x-y| := hh
    _ ≤ (M+α)/u * L := mul_le_mul_of_nonneg_left hdist hc
    _ = (M+α)*L/u := by ring

/-- The time average for constant speed equals the spatial average.
Here spatial averaging is used directly; the change of variables is
separate from the ODE argument. -/
theorem high_speed_average_bound (q : ℝ → ℝ) (L r B : ℝ)
    (hL : 0 < L) (hq : Continuous q)
    (hb : ∀ x ∈ Icc 0 L, |q x-r| ≤ B) :
    |(∫ x in 0..L, q x)/L-r| ≤ B := by
  have h₁ := integral_mono_on (μ := volume) hL.le (continuous_const.intervalIntegrable 0 L)
    (hq.intervalIntegrable 0 L) (fun x hx => show r-B ≤ q x by
      have := (abs_le.mp (hb x hx)).1; linarith)
  have h₂ := integral_mono_on (μ := volume) hL.le (hq.intervalIntegrable 0 L)
    (continuous_const.intervalIntegrable 0 L) (fun x hx => show q x ≤ r+B by
      have := (abs_le.mp (hb x hx)).2; linarith)
  rw [intervalIntegral.integral_const] at h₁ h₂
  simp only [sub_zero, smul_eq_mul] at h₁ h₂
  rw [abs_le]
  constructor
  · have hh : r-B ≤ (∫ x in 0..L, q x)/L := (le_div_iff₀ hL).2 (by simpa [mul_comm] using h₁)
    linarith
  · have hh : (∫ x in 0..L, q x)/L ≤ r+B := (div_le_iff₀ hL).2 (by simpa [mul_comm] using h₂)
    linarith

theorem high_speed_saturation (S : ℝ → ℝ) (q : ℝ → ℝ → ℝ) (L α M : ℝ)
    (hL : 0 < L) (hα : 0 < α) (hM : 0 ≤ M) (hS : Continuous S)
    (hSb : ∀ x ∈ Icc 0 L, S x ∈ Icc 0 M)
    (hq : ∀ u > 0, Continuous (q u))
    (hqb : ∀ u > 0, ∀ x ∈ Icc 0 L, q u x ∈ Icc 0 1)
    (hper : ∀ u > 0, q u L = q u 0)
    (hode : ∀ u > 0, ∀ x ∈ Icc 0 L,
      HasDerivAt (q u) (clarityField (S x) α (q u x) / u) x) :
    Tendsto (fun u => (∫ x in 0..L, q u x)/L) atTop
      (𝓝 (equilibrium ((∫ x in 0..L, S x)/L) α)) := by
  rw [Metric.tendsto_atTop]
  intro ε hε
  refine ⟨max 1 ((M+α)*L/ε + 1), ?_⟩
  intro u hu
  have hup : 0 < u := lt_of_lt_of_le zero_lt_one ((le_max_left _ _).trans hu)
  have h := high_speed_average_bound (q u) L _ _ hL (hq u hup)
    (high_speed_uniform_bound S (q u) L α M u hL hα hM hup hS (hq u hup)
      hSb (hqb u hup) (hper u hup) (hode u hup))
  rw [Real.dist_eq]
  apply lt_of_le_of_lt h
  apply (div_lt_iff₀ hup).2
  have hh : (M+α)*L/ε < u := by linarith [(le_max_right 1 ((M+α)*L/ε+1)).trans hu]
  exact (div_lt_iff₀ hε).1 hh |>.trans_eq (mul_comm u ε)

end PeriodicIVE
