import Mathlib
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23RoughReach

/-- Finite bipartite reach: every row has mass at least s, every column at most B. -/
theorem reach_double_count {α β : Type*} (D : Finset α) (J : Finset β)
    (w : α → β → ℝ) (s B : ℝ)
    (hrow : ∀ d ∈ D, s ≤ ∑ j ∈ J, w d j)
    (hcol : ∀ j ∈ J, (∑ d ∈ D, w d j) ≤ B) :
    (D.card : ℝ)*s ≤ (J.card : ℝ)*B := by
  calc
    _ = ∑ _d ∈ D, s := by simp
    _ ≤ ∑ d ∈ D, ∑ j ∈ J, w d j := Finset.sum_le_sum hrow
    _ = ∑ j ∈ J, ∑ d ∈ D, w d j := Finset.sum_comm
    _ ≤ ∑ _j ∈ J, B := Finset.sum_le_sum hcol
    _ = _ := by simp

theorem crossing_square (T a b : ℝ) (hT : 0 ≤ T)
    (ha : a ≤ T) (hb : b ≤ T) (hb0 : 0 ≤ b) : a*b ≤ T^2 := by
  calc
    a*b ≤ T*b := mul_le_mul_of_nonneg_right ha hb0
    _ ≤ T*T := mul_le_mul_of_nonneg_left hb hT
    _ = _ := by ring

def J (u : ℚ) : ℚ :=
  (∑ k ∈ Finset.range 16, u^(k+1)/((k+1 : ℕ) : ℚ)) + u^17/(17*(1-u))

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem rough_band_margin :
    (197/300:ℚ)+(51/50)*(63/100-1/2)-2*J (13/50) -
    (500/29)*J (1/500) - (84/25)*J (1/125) -
    (42/25)*((45/1000000)/(2/1000)+(2/1000000)/(2*(45/1000000))+1/100)
    > 33/1000 := by norm_num [J, Finset.sum_range_succ]

theorem reach_constants :
    (33/1000:ℚ)/(2*(63/100)/(37/100)) > 9/1000 ∧
    (2/3:ℚ)*(1/100)*(51/50)>6/1000 ∧
    (3/1000:ℚ)*(2/1000000)/(4*420)>3/1000000000000 := by norm_num

#print axioms reach_double_count
#print axioms crossing_square
#print axioms rough_band_margin
#print axioms reach_constants
end Goldbach.M23RoughReach
