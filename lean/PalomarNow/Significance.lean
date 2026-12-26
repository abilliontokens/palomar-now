import Mathlib

/-!
# The significance rule (eqs. 3 and 4)
-/

namespace PalomarNow

open Finset

/-- `σ_sys² = max (0, V - v)`: never negative, and never above the raw placebo variance. -/
theorem sys_bounds {V v : ℝ} (hV : 0 ≤ V) (hv : 0 ≤ v) : 0 ≤ max 0 (V - v) ∧ max 0 (V - v) ≤ V :=
  ⟨le_max_left _ _, max_le hV (by linarith)⟩

/-- The floor: whatever the bootstrap variance `b`, a result at `k` sigma needs `|R - 1| ≥ k σ_sys`. -/
theorem floor_of_detection {R b s k : ℝ} (hb : 0 ≤ b) (hs : 0 < s) (hk : 0 ≤ k)
    (h : k ≤ |(R - 1) / Real.sqrt (b + s ^ 2)|) : k * s ≤ |R - 1| := by
  have hpos : 0 < Real.sqrt (b + s ^ 2) := Real.sqrt_pos.2 (by positivity)
  have hle : s ≤ Real.sqrt (b + s ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
  rw [abs_div, abs_of_pos hpos, le_div_iff₀ hpos] at h
  exact (mul_le_mul_of_nonneg_left hle hk).trans h

/-- More nights lower the bootstrap part only: the bar never falls below `k σ_sys`. -/
theorem bar_ge_floor {b s k : ℝ} (hb : 0 ≤ b) (hk : 0 ≤ k) :
    k * s ≤ k * Real.sqrt (b + s ^ 2) :=
  mul_le_mul_of_nonneg_left (Real.le_sqrt_of_sq_le (by linarith)) hk

variable {n : ℕ}

/-- Sample variance written with the pair sum. -/
theorem sampleVar_eq (hn : 2 ≤ n) (x : Fin n → ℝ) :
    (∑ i, (x i - (∑ j, x j) / n) ^ 2) / (n - 1) =
      (∑ i, x i ^ 2) / n - (∑ i, ∑ j ∈ univ.erase i, x i * x j) / (n * (n - 1)) := by
  have h0 : (n : ℝ) ≠ 0 := by positivity
  have h1 : (n : ℝ) - 1 ≠ 0 := by
    have : (2 : ℝ) ≤ n := by exact_mod_cast hn
    linarith
  have hpair : ∑ i, ∑ j ∈ univ.erase i, x i * x j = (∑ i, x i) ^ 2 - ∑ i, x i ^ 2 := by
    have : ∀ i, ∑ j ∈ univ.erase i, x i * x j = x i * ∑ j, x j - x i ^ 2 := by
      intro i
      rw [← mul_sum, ← add_sum_erase univ x (mem_univ i)]; ring
    simp_rw [this]
    rw [sum_sub_distrib, ← sum_mul]; ring
  have hsq : ∑ i, (x i - (∑ j, x j) / n) ^ 2 = ∑ i, x i ^ 2 - (∑ i, x i) ^ 2 / n := by
    have : ∀ i, (x i - (∑ j, x j) / n) ^ 2 =
        x i ^ 2 - 2 * ((∑ j, x j) / n) * x i + ((∑ j, x j) / n) ^ 2 := fun i => by ring
    simp_rw [this]
    rw [sum_add_distrib, sum_sub_distrib, ← mul_sum]
    simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp
    ring
  rw [hsq, hpair]
  field_simp
  ring

/-- Why eq. (3) subtracts the mean bootstrap variance. Let the placebo ratios be `μ + e i` with
uncorrelated errors of mean 0 and variance `σ² + v i`, where `v i` is the bootstrap part.
Then the expected sample variance is `σ² + mean v`. `𝔼` is any linear expectation. -/
theorem placebo_variance_unbiased {Ω : Type*} (𝔼 : (Ω → ℝ) →ₗ[ℝ] ℝ)
    (hn : 2 ≤ n) (μ σ2 : ℝ) (e : Fin n → Ω → ℝ) (v : Fin n → ℝ)
    (hvar : ∀ i, 𝔼 (e i * e i) = σ2 + v i)
    (huncorr : ∀ i j, i ≠ j → 𝔼 (e i * e j) = 0) :
    𝔼 (fun ω => (∑ i, ((μ + e i ω) - (∑ j, (μ + e j ω)) / n) ^ 2) / (n - 1)) =
      σ2 + (∑ i, v i) / n := by
  have h0 : (n : ℝ) ≠ 0 := by positivity
  have hcentre : (fun ω => (∑ i, ((μ + e i ω) - (∑ j, (μ + e j ω)) / n) ^ 2) / ((n : ℝ) - 1)) =
      ((1 : ℝ) / n) • ∑ i, e i * e i -
        ((1 : ℝ) / (n * (n - 1))) • ∑ i, ∑ j ∈ univ.erase i, e i * e j := by
    funext ω
    have : ∀ i, (μ + e i ω) - (∑ j, (μ + e j ω)) / n = e i ω - (∑ j, e j ω) / n := by
      intro i
      rw [sum_add_distrib]
      simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp
      ring
    simp_rw [this]
    rw [sampleVar_eq hn (fun i => e i ω)]
    simp only [Pi.sub_apply, Pi.smul_apply, Finset.sum_apply, Pi.mul_apply, smul_eq_mul, pow_two]
    ring
  rw [hcentre, map_sub, map_smul, map_smul, map_sum, map_sum]
  simp_rw [map_sum, hvar]
  have hz : ∑ i, ∑ j ∈ univ.erase i, 𝔼 (e i * e j) = 0 :=
    sum_eq_zero fun i _ => sum_eq_zero fun j hj => huncorr i j (ne_of_mem_erase hj).symm
  rw [hz, sum_add_distrib]
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, smul_eq_mul, mul_zero, sub_zero]
  field_simp

/-- Requiring both tests can only lower the false-alarm rate. -/
theorem both_tests {Ω : Type*} [MeasurableSpace Ω] (P : MeasureTheory.Measure Ω) (A B : Set Ω) :
    P (A ∩ B) ≤ min (P A) (P B) :=
  le_min (MeasureTheory.measure_mono Set.inter_subset_left)
    (MeasureTheory.measure_mono Set.inter_subset_right)

/-- A bound orbit: speed `ω r` below escape speed gives `r³ ≤ 2 μ / ω²`. -/
theorem bound_orbit {r ω μ : ℝ} (hr : 0 < r) (hω : 0 < ω) (h : (ω * r) ^ 2 ≤ 2 * μ / r) :
    r ^ 3 ≤ 2 * μ / ω ^ 2 := by
  rw [le_div_iff₀ hr] at h
  rw [le_div_iff₀ (by positivity)]
  nlinarith

end PalomarNow