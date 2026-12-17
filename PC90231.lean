import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
Algebra of the two-dimensional solution space, the two-crossing cost
comparison, and strict separation on the opposite half-circle.
-/

namespace CircularChain

def bracket (u v : ℂ × ℂ) : ℂ := u.1 * v.2 - u.2 * v.1

def step (c : ℂ) (u : ℂ × ℂ) : ℂ × ℂ := (c * u.1 - u.2, u.1)

theorem conserved (c : ℂ) (u v : ℂ × ℂ) :
    bracket (step c u) (step c v) = bracket u v := by
  unfold bracket step
  dsimp
  ring

theorem plucker (u v w z : ℂ × ℂ) :
    bracket u z * bracket v w =
      bracket u w * bracket v z - bracket u v * bracket w z := by
  unfold bracket
  ring

noncomputable def switch (u v w : ℂ × ℂ) : ℂ :=
  bracket u w / (bracket u v * bracket v w)

/-- Exact additive error formula for changing both neighbors of a crossing. -/
theorem replacement (a b x f g : ℂ × ℂ)
    (ha : bracket a x ≠ 0) (hb : bracket x b ≠ 0)
    (hf : bracket f x ≠ 0) (hg : bracket x g ≠ 0) :
    switch a x b = switch f x g +
      bracket f a / (bracket a x * bracket f x) +
      bracket b g / (bracket x b * bracket x g) := by
  have left : switch a x b = switch f x b +
      bracket f a / (bracket a x * bracket f x) := by
    unfold switch
    field_simp
    unfold bracket
    ring
  have right : switch f x b = switch f x g +
      bracket b g / (bracket x b * bracket x g) := by
    unfold switch
    field_simp
    unfold bracket
    ring
  rw [left, right]
  ring

/-- The normalized determinant in the two-crossing case. -/
theorem two_crossings (a x y b : ℂ × ℂ)
    (ha : bracket a x ≠ 0) (hm : bracket x y ≠ 0)
    (hb : bracket y b ≠ 0) :
    bracket a b / (bracket a x * bracket x y * bracket y b) =
      switch a x y * switch x y b - 1 / bracket x y ^ 2 := by
  unfold switch
  field_simp
  linear_combination plucker a x y b

/-- All five allowed words arise from a product and a single subtraction. -/
theorem five_costs (a b c u v : ℝ) :
    min (min a u + min c v) b =
    min (min (a+c) (a+v)) (min (min (u+c) (u+v)) b) := by
  rw [min_add_add_left, min_add_add_left, ← min_assoc, min_add_add_right]

/-- If a neighbor precedes the auxiliary boundary in the direction of
propagation, its correction loses twice the auxiliary action. -/
theorem far_loss (a b u : ℝ) (h : u < b) :
    (a - b) - (a + b) < -2 * u := by linarith

/-- A unique leading history retains its scale under addition of the
remaining histories, with arbitrary complex phases. -/
theorem dominant_history {ι : Type*} (s : Finset ι) (u : ι → ℂ) (z : ℂ)
    (h : (∑ i ∈ s, ‖u i‖) ≤ ‖z‖ / 2) :
    ‖z‖ / 2 ≤ ‖z + ∑ i ∈ s, u i‖ ∧
      ‖z + ∑ i ∈ s, u i‖ ≤ 3 * ‖z‖ / 2 := by
  have hsum : ‖∑ i ∈ s, u i‖ ≤ ‖z‖ / 2 := (norm_sum_le s u).trans h
  have hlo := norm_sub_le (z + ∑ i ∈ s, u i) (∑ i ∈ s, u i)
  rw [add_sub_cancel_right] at hlo
  have hhi := norm_add_le z (∑ i ∈ s, u i)
  constructor <;> linarith

theorem opposite_arc :
    Real.pi * Real.log 2 < 2 * Real.log (2 + Real.sqrt 5) := by
  have p : (0 : ℝ) < Real.log 2 := Real.log_pos (by norm_num)
  have lt : (4 : ℝ) < 2 + Real.sqrt 5 := by
    nlinarith [Real.sq_sqrt (show (0 : ℝ) ≤ 5 by norm_num),
      Real.sqrt_nonneg (5 : ℝ)]
  have h := Real.log_lt_log (show (0 : ℝ) < 4 by norm_num) lt
  have eq : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2 * 2 by norm_num, Real.log_mul (by norm_num) (by norm_num)]
    ring
  nlinarith [mul_lt_mul_of_pos_right Real.pi_lt_four p]

#print axioms conserved
#print axioms plucker
#print axioms replacement
#print axioms two_crossings
#print axioms five_costs
#print axioms far_loss
#print axioms dominant_history
#print axioms opposite_arc

end CircularChain
