import Mathlib

/-!
# The estimator `R = O / E`

A stratum `s` has image area `A s`, of which `a s` lies in the region, and flash density `ρ s`.
Inside the region the density is multiplied by `q` (`q = 1`: no shadow effect, `q = 0`: every flash
vanishes). All statements are about expected counts.
-/

namespace PalomarNow

open Finset

variable {ι : Type*} {S : Finset ι} {ρ A a : ι → ℝ} {q : ℝ}

/-- Flashes inside the region. -/
def obs (q : ℝ) (ρ a : ι → ℝ) (i : ι) : ℝ := q * ρ i * a i

/-- All flashes of the stratum. -/
def tot (q : ℝ) (ρ A a : ι → ℝ) (i : ι) : ℝ := ρ i * (A i - a i) + q * ρ i * a i

/-- The expected number of eq. (2): the stratum's density over all of its area, times the area inside. -/
noncomputable def expd (q : ℝ) (ρ A a : ι → ℝ) (i : ι) : ℝ := tot q ρ A a i / A i * a i

theorem expd_eq (i : ι) (hA : A i ≠ 0) :
    expd q ρ A a i = ρ i * a i * (1 - (1 - q) * (a i / A i)) := by
  unfold expd tot
  field_simp
  ring

/-- With no shadow effect the ratio is 1, whatever the densities do from stratum to stratum
(night to night, field to field). -/
theorem ratio_eq_one_of_null (hA : ∀ i ∈ S, A i ≠ 0) (h0 : ∑ i ∈ S, ρ i * a i ≠ 0) :
    (∑ i ∈ S, obs 1 ρ a i) / ∑ i ∈ S, expd 1 ρ A a i = 1 := by
  have h : ∑ i ∈ S, expd 1 ρ A a i = ∑ i ∈ S, obs 1 ρ a i := by
    refine sum_congr rfl fun i hi => ?_
    rw [expd_eq i (hA i hi)]; unfold obs; ring
  have h' : ∑ i ∈ S, obs 1 ρ a i = ∑ i ∈ S, ρ i * a i :=
    sum_congr rfl fun i _ => by unfold obs; ring
  rw [h, h']; exact div_self h0

/-- A deficit is shrunk: `R = q / (1 - (1 - q) f)`, with `f` the mean area fraction of the region in
its strata, weighted by the flashes expected there. -/
theorem ratio_eq (hA : ∀ i ∈ S, A i ≠ 0) (h0 : ∑ i ∈ S, ρ i * a i ≠ 0) :
    (∑ i ∈ S, obs q ρ a i) / ∑ i ∈ S, expd q ρ A a i =
      q / (1 - (1 - q) * ((∑ i ∈ S, ρ i * a i * (a i / A i)) / ∑ i ∈ S, ρ i * a i)) := by
  have hO : ∑ i ∈ S, obs q ρ a i = q * ∑ i ∈ S, ρ i * a i := by
    rw [mul_sum]; exact sum_congr rfl fun i _ => by unfold obs; ring
  have hE : ∑ i ∈ S, expd q ρ A a i =
      (∑ i ∈ S, ρ i * a i) * (1 - (1 - q) * ((∑ i ∈ S, ρ i * a i * (a i / A i)) / ∑ i ∈ S, ρ i * a i)) := by
    have : ∑ i ∈ S, expd q ρ A a i =
        ∑ i ∈ S, ρ i * a i - (1 - q) * ∑ i ∈ S, ρ i * a i * (a i / A i) := by
      rw [mul_sum, ← sum_sub_distrib]
      exact sum_congr rfl fun i hi => by rw [expd_eq i (hA i hi)]; ring
    rw [this]; field_simp
  rw [hO, hE, mul_comm q, mul_div_mul_left _ _ h0]

/-- `R` lies between the true factor `q` and 1, so `1 - R` never overstates a deficit. -/
theorem shrink_bounds {f : ℝ} (hq : 0 ≤ q) (hq1 : q ≤ 1) (hf : 0 ≤ f) (hf1 : f < 1) :
    q ≤ q / (1 - (1 - q) * f) ∧ q / (1 - (1 - q) * f) ≤ 1 := by
  have h1 : 0 ≤ (1 - q) * f := mul_nonneg (by linarith) hf
  have h2 : (1 - q) * f ≤ 1 - q := mul_le_of_le_one_right (by linarith) hf1.le
  have h3 : (1 - q) * f < 1 := by nlinarith
  have hd : 0 < 1 - (1 - q) * f := by linarith
  constructor
  · rw [le_div_iff₀ hd]; nlinarith
  · rw [div_le_one hd]; linarith

/-- Strict: a real deficit with part of the stratum inside the region is always understated. -/
theorem shrink_strict {f : ℝ} (hq : 0 < q) (hq1 : q < 1) (hf : 0 < f) (hf1 : f < 1) :
    q < q / (1 - (1 - q) * f) := by
  have h1 : 0 < (1 - q) * f := mul_pos (by linarith) hf
  have h3 : (1 - q) * f < 1 := by nlinarith
  rw [lt_div_iff₀ (by linarith)]; nlinarith

/-- If a whole stratum lies inside the region, it says nothing: `R = 1` for every `q`. -/
theorem blind_if_covered (hq : q ≠ 0) : q / (1 - (1 - q) * 1) = 1 := by
  have : 1 - (1 - q) * 1 = q := by ring
  rw [this, div_self hq]

/-- The same for the counts of one stratum among others: wholly inside, observed equals expected. -/
theorem covered_stratum (i : ι) (hA : A i ≠ 0) (h : a i = A i) : obs q ρ a i = expd q ρ A a i := by
  unfold obs expd tot
  rw [h]
  field_simp
  ring

/-- The share of a stratum's flashes that lies inside rises strictly with `q`. -/
theorem inside_strictMono {f q₁ q₂ : ℝ} (hf : 0 < f) (hf1 : f < 1) (h1 : 0 ≤ q₁) (h : q₁ < q₂) :
    q₁ * f / (1 - f + q₁ * f) < q₂ * f / (1 - f + q₂ * f) := by
  have d1 : 0 < 1 - f + q₁ * f := by nlinarith [mul_nonneg h1 hf.le]
  have d2 : 0 < 1 - f + q₂ * f := by nlinarith [mul_pos (lt_of_le_of_lt h1 h) hf]
  rw [div_lt_div_iff₀ d1 d2]
  nlinarith [mul_pos (mul_pos (sub_pos.2 h) hf) (sub_pos.2 hf1)]

/-- The equation for `q`, summed over partly covered strata with counts `N`, has at most one solution. -/
theorem score_unique {N O f : ι → ℝ} {q₁ q₂ : ℝ} (hS : S.Nonempty) (hN : ∀ i ∈ S, 0 < N i)
    (hf : ∀ i ∈ S, 0 < f i) (hf1 : ∀ i ∈ S, f i < 1) (h1 : 0 ≤ q₁) (h2 : 0 ≤ q₂)
    (e1 : ∑ i ∈ S, (O i - N i * (q₁ * f i / (1 - f i + q₁ * f i))) = 0)
    (e2 : ∑ i ∈ S, (O i - N i * (q₂ * f i / (1 - f i + q₂ * f i))) = 0) : q₁ = q₂ := by
  have key : ∀ x y : ℝ, 0 ≤ x → x < y →
      ∑ i ∈ S, (O i - N i * (y * f i / (1 - f i + y * f i))) <
        ∑ i ∈ S, (O i - N i * (x * f i / (1 - f i + x * f i))) := fun x y hx hxy =>
    sum_lt_sum_of_nonempty hS fun i hi =>
      sub_lt_sub_left (mul_lt_mul_of_pos_left (inside_strictMono (hf i hi) (hf1 i hi) hx hxy) (hN i hi)) _
  rcases lt_trichotomy q₁ q₂ with h | h | h
  · have := key _ _ h1 h; linarith
  · exact h
  · have := key _ _ h2 h; linarith

/-- Undoing the shrinkage. -/
theorem unshrink {f R : ℝ} (hd : 1 - (1 - q) * f ≠ 0) (hf : f ≠ 1)
    (hR : R = q / (1 - (1 - q) * f)) : q = R * (1 - f) / (1 - R * f) := by
  have h : R * (1 - (1 - q) * f) = q := by rw [hR]; field_simp
  have h2 : R * (1 - f) = q * (1 - R * f) := by linear_combination h
  have h3 : 1 - R * f ≠ 0 := by
    intro h0
    have hz : R * (1 - f) = 0 := by rw [h2, h0, mul_zero]
    rcases mul_eq_zero.1 hz with h4 | h4
    · rw [h4] at h0; norm_num at h0
    · exact hf (by linarith)
  rw [h2]; field_simp

/-- Probability that a flash of the stratum lies inside, used in `src/attenuation.py`. -/
theorem inside_probability {r A a : ℝ} (hr : r ≠ 0) (hA : A ≠ 0)
    (hT : r * (A - a) + q * r * a ≠ 0) :
    q * r * a / (r * (A - a) + q * r * a) = q * (a / A) / (1 - a / A + q * (a / A)) := by
  have h : 1 - a / A + q * (a / A) ≠ 0 := by
    intro h0
    apply hT
    have : r * (A - a) + q * r * a = r * A * (1 - a / A + q * (a / A)) := by field_simp
    rw [this, h0, mul_zero]
  rw [div_eq_div_iff hT h]
  field_simp

/-- Two groups together: `R` is the mean of their ratios weighted by `E`. Detector hits with `R = 1`
dilute the deficit of the rest in proportion to their share of `E`. -/
theorem mixture {O₁ O₂ E₁ E₂ : ℝ} (h₁ : 0 < E₁) (h₂ : 0 < E₂) :
    (O₁ + O₂) / (E₁ + E₂) = (E₁ * (O₁ / E₁) + E₂ * (O₂ / E₂)) / (E₁ + E₂) := by
  field_simp

theorem dilution {E₁ E₂ R : ℝ} (h₁ : 0 < E₁) (h₂ : 0 < E₂) :
    1 - (E₁ * R + E₂ * 1) / (E₁ + E₂) = E₁ / (E₁ + E₂) * (1 - R) := by
  field_simp
  ring

/-- Plates: `N p` transients on plate `p`, fraction `f p` of the plate in the shadow. Expecting the
average count on every plate multiplies the within-plate ratio by the shadow-weighted mean count
over the plain mean count `m`. -/
theorem equal_plate_ratio {N f : ι → ℝ} {O m : ℝ} (hm : m ≠ 0)
    (hN : ∑ p ∈ S, N p * f p ≠ 0) (hf : ∑ p ∈ S, f p ≠ 0) :
    O / ∑ p ∈ S, m * f p =
      O / (∑ p ∈ S, N p * f p) * ((∑ p ∈ S, N p * f p) / (∑ p ∈ S, f p) / m) := by
  rw [← mul_sum]
  field_simp

end PalomarNow
