import Mathlib

/-!
# Shadow geometry

The umbra of a sphere of radius `R` lit by a larger sphere is a cone of half-angle `α` that touches
the sphere, with its apex at distance `R / sin α` behind the centre. At axial distance `z` its radius
is `(R / sin α - z) * tan α`. A point on an orbit sphere of radius `r` at angle `θ` from the axis has
axial distance `r cos θ` and off-axis distance `r sin θ`.
-/

namespace PalomarNow

open Real

/-- The edge of the exact cone on the orbit sphere: `r sin (θ + α) = R`. -/
theorem umbra_edge_iff {R r α θ : ℝ} (hα : 0 < α) (hα' : α < π / 2) :
    r * sin θ = (R / sin α - r * cos θ) * tan α ↔ r * sin (θ + α) = R := by
  have hs : sin α ≠ 0 := (sin_pos_of_pos_of_lt_pi hα (by linarith [pi_pos])).ne'
  have hc : cos α ≠ 0 := (cos_pos_of_mem_Ioo ⟨by linarith, hα'⟩).ne'
  rw [tan_eq_sin_div_cos, sin_add]
  field_simp
  constructor <;> intro h <;> linarith

/-- Closed form of the umbra edge, eq. (1) of the paper: `θ = arcsin (R / r) - α`. -/
theorem umbra_edge_closed_form {R r α θ : ℝ} (hr : 0 < r) (hR : 0 ≤ R) (hle : R ≤ r)
    (h₁ : -(π / 2) ≤ θ + α) (h₂ : θ + α ≤ π / 2) :
    r * sin (θ + α) = R ↔ θ = arcsin (R / r) - α := by
  constructor
  · intro h
    have : R / r = sin (θ + α) := by rw [← h]; field_simp
    rw [this, arcsin_sin h₁ h₂]; ring
  · intro h
    have h0 : 0 ≤ R / r := div_nonneg hR hr.le
    rw [h, sub_add_cancel, sin_arcsin (by linarith) ((div_le_one hr).2 hle)]
    field_simp

/-- The form with `R` in place of `R / cos α`, used in the first draft and for the regions in
`coverage.py`, describes the edge `r sin (θ + α) = R cos α`. It is not the exact cone. -/
theorem approximate_edge_iff {R r α θ : ℝ} (hc : cos α ≠ 0) :
    r * sin θ = R - r * cos θ * tan α ↔ r * sin (θ + α) = R * cos α := by
  rw [tan_eq_sin_div_cos, sin_add]
  field_simp
  constructor <;> intro h <;> linarith

private theorem sin_near {x : ℝ} (h : |x| ≤ 1) :
    x - x ^ 3 / 6 - |x| ^ 5 / 100 ≤ sin x ∧ sin x ≤ x - x ^ 3 / 6 + |x| ^ 5 / 100 := by
  have := abs_le.1 (sin_bound h)
  constructor <;> linarith [this.1, this.2]

/-- The printed 8.43 deg: with the constants of the code (Earth 6371 km, Sun 696,000 km, 1 AU) the edge
at 42,164 km rounds to 8.43 degrees. -/
theorem umbra_edge_degrees :
    let α := arcsin ((696000 - 6371) / 149597870.7)
    let θ := arcsin (6371 / 42164) - α
    8.425 < θ * 180 / π ∧ θ * 180 / π < 8.435 := by
  intro α θ
  have hπ := pi_pos
  have p1 := pi_gt_d6
  have p2 := pi_lt_d6
  have a1 : (0.0046 : ℝ) < α := by
    refine (lt_arcsin_iff_sin_lt ⟨by linarith, by linarith⟩ ⟨by norm_num, by norm_num⟩).2 ?_
    exact (sin_lt (by norm_num)).trans (by norm_num)
  have a2 : α < 0.00461 := by
    refine (arcsin_lt_iff_lt_sin ⟨by norm_num, by norm_num⟩ ⟨by linarith, by linarith⟩).2 ?_
    have h := (sin_near (x := 0.00461) (by rw [abs_of_pos (by norm_num)]; norm_num)).1
    refine lt_of_lt_of_le ?_ h
    rw [abs_of_pos (by norm_num)]; norm_num
  have b1 : (0.15167 : ℝ) < arcsin (6371 / 42164) := by
    refine (lt_arcsin_iff_sin_lt ⟨by linarith, by linarith⟩ ⟨by norm_num, by norm_num⟩).2 ?_
    have h := (sin_near (x := 0.15167) (by rw [abs_of_pos (by norm_num)]; norm_num)).2
    refine lt_of_le_of_lt h ?_
    rw [abs_of_pos (by norm_num)]; norm_num
  have b2 : arcsin (6371 / 42164) < 0.1517 := by
    refine (arcsin_lt_iff_lt_sin ⟨by norm_num, by norm_num⟩ ⟨by linarith, by linarith⟩).2 ?_
    have h := (sin_near (x := 0.1517) (by rw [abs_of_pos (by norm_num)]; norm_num)).1
    refine lt_of_lt_of_le ?_ h
    rw [abs_of_pos (by norm_num)]; norm_num
  have t1 : (0.14706 : ℝ) < θ := by simp only [θ]; linarith
  have t2 : θ < 0.1471 := by simp only [θ]; linarith
  constructor
  · rw [lt_div_iff₀ hπ]; linarith
  · rw [div_lt_iff₀ hπ]; linarith

end PalomarNow
