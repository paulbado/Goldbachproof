import Goldbach.M23MarkedFibres
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23HighCycles
open Goldbach.M23MarkedFibres

theorem two_color_cover {α : Type*} [DecidableEq α]
    (S A B : Finset α) (r : α)
    (hrA : r ∈ A) (hrB : r ∈ B) (hcov : S ⊆ A ∪ B)
    (ha : A.card ≤ 2) (hb : B.card ≤ 2) : S.card ≤ 3 := by
  have h₁ := Finset.card_le_card hcov
  have h₂ : 0 < (A ∩ B).card := Finset.card_pos.mpr ⟨r, Finset.mem_inter.mpr ⟨hrA, hrB⟩⟩
  have h₃ := Finset.card_union_add_card_inter A B
  omega

theorem dense_no_rainbow_bound (E V : ℝ) (hE : 0 ≤ E)
    (h : 4*E^2 ≤ 2*E*V+3*V^3) : E ≤ V ∨ 2*E^2 ≤ 3*V^3 := by
  by_cases he : E ≤ V
  · exact Or.inl he
  · right
    have hve : V ≤ E := le_of_lt (lt_of_not_ge he)
    have hmul := mul_le_mul_of_nonneg_left hve (show 0 ≤ 2*E by positivity)
    nlinarith

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem tail_split_margin :
    (287/1000:ℚ) - 2*logUpper (3/50) > 162/1000 := by
  norm_num [logUpper, Finset.sum_range_succ]

theorem cycle_exponents :
    (5:ℚ)*(1-33/40)>33/40 ∧
    (3/2:ℚ)*(13/20)<1 ∧
    (42/25:ℚ)-1-(1+2*(3/100)) = -38/100 := by norm_num

#print axioms two_color_cover
#print axioms dense_no_rainbow_bound
#print axioms tail_split_margin
#print axioms cycle_exponents
end Goldbach.M23HighCycles
