import Mathlib

/-! Elementary certificates for the abstract factor-size law.
The permutation enumeration, BV comparison and integral limits are not formalized here. -/
namespace WilliamsonLowProductCountermodel

theorem small_part_gap (m s x : ℝ)
    (hm : (2/3 : ℝ) ≤ m) (hm' : m ≤ 1)
    (hs : s = m ∨ (1/2 < x ∧ s+x=m)) :
    s ≤ 1/2 ∨ 2/3 ≤ s := by
  rcases hs with h | ⟨hx, h⟩
  · right
    linarith
  · left
    linarith

theorem window_excluded (s δ : ℝ)
    (hd : 0 < δ) (hd' : δ < 1/6)
    (hgap : s ≤ 1/2 ∨ 2/3 ≤ s) :
    ¬ (2/3-δ ≤ s ∧ s ≤ 2/3-δ/4) := by
  rintro ⟨hl, hu⟩
  rcases hgap with h | h <;> linarith

theorem outer_bounds (m : ℝ)
    (hm : (2/3 : ℝ) ≤ m) (hm' : m ≤ 1) :
    2/3 ≤ 5/3-m ∧ 5/3-m ≤ 1 := by
  constructor <;> linarith

theorem pair_coefficient_bound (t u : ℝ)
    (hs : t+u ≤ 5/3) :
    3*t+3*u ≤ 5 := by
  linarith

theorem density_constants :
    (1 : ℚ)/(2-5/3) = 3 ∧
    (5/3 : ℚ)/(2-5/3) = 5 ∧
    (2 : ℚ)/(2-5/3) = 6 ∧
    (32 : ℚ)/(2-5/3)^2 = 288 ∧
    (2/3-1/2 : ℚ)+(1-2/3)/(2-5/3) = 7/6 := by
  norm_num

#print axioms small_part_gap
#print axioms window_excluded
#print axioms outer_bounds
#print axioms pair_coefficient_bound
#print axioms density_constants
end WilliamsonLowProductCountermodel
