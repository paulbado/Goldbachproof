import Goldbach.M23MarkedFibres
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23TriArm
open Goldbach.M23MarkedFibres

theorem disjoint_exclusive_arms {α : Type*} [DecidableEq α]
    (A B D : Finset α) (x y z : α)
    (hx : x ∈ A \ (B ∪ D)) (hy : y ∈ B \ (A ∪ D))
    (hz : z ∈ D \ (A ∪ B)) : x ≠ y ∧ x ≠ z ∧ y ≠ z := by
  simp only [Finset.mem_sdiff, Finset.mem_union, not_or] at hx hy hz
  refine ⟨?_, ?_, ?_⟩
  · intro h
    subst y
    exact hx.2.1 hy.1
  · intro h
    subst z
    exact hx.2.2 hz.1
  · intro h
    subst z
    exact hy.2.2 hz.1

theorem third_owner_product {ι : Type*} (S : Finset ι)
    (x y z : ι → ℝ) (k : ℝ)
    (hx : ∀ i ∈ S, 0 ≤ x i) (hy : ∀ i ∈ S, 0 ≤ y i)
    (hz : ∀ i ∈ S, k ≤ z i) :
    k * (∑ i ∈ S, x i*y i) ≤ ∑ i ∈ S, x i*y i*z i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  calc
    k * (x i*y i) = (x i*y i)*k := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (hz i hi) (mul_nonneg (hx i hi) (hy i hi))

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem centre_margin :
    (287/1000:ℚ) - 2*logUpper (3/25) - 1/100 -
      (1/200)*(6932/10000) > 17/1000 := by
  norm_num [logUpper, Finset.sum_range_succ]

theorem star_floors :
    (2/1000000:ℚ) * 4*(17/1000)^3/(6932/10000)^2 > 7/100000000000 ∧
    (2/1000000:ℚ) * 4*(85/10000)^3/(6932/10000)^2 > 8/1000000000000 := by norm_num

#print axioms disjoint_exclusive_arms
#print axioms third_owner_product
#print axioms centre_margin
#print axioms star_floors
end Goldbach.M23TriArm
