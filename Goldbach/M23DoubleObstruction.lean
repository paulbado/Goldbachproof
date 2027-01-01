import Goldbach.M23LocalCut

set_option autoImplicit false
namespace WilliamsonMurII

/-- Exact doubles (rather than multi-rows) eliminate the triple contribution
and give a sharper matching bound. -/
theorem exact_double_factorial (k : ℕ) (hk : k ≤ 3) :
    k.choose 2 = (if k = 2 then 1 else 0) + 3 * k.choose 3 := by
  interval_cases k <;> decide

theorem exact_double_factorial_sum (D : Finset ℕ) (k : ℕ → ℕ)
    (hk : ∀ i ∈ D, k i ≤ 3) :
    (∑ i ∈ D, (k i).choose 2) =
    (∑ i ∈ D, if k i = 2 then 1 else 0) + 3 * (∑ i ∈ D, (k i).choose 3) := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl (fun i hi => exact_double_factorial (k i) (hk i hi))

/-- A coarse lower Riemann grid with integer downward rounding. The analytic
integral comparison is separate; this only evaluates the finite certificate. -/
def wedgeGrid30 : ℕ :=
  ((List.range 15).map (fun a =>
    ((List.range 15).map (fun b =>
      if (a+16)+(b+16) ≤ 50 then 100000000 / ((a+16)*(b+16)) else 0)).sum)).sum

set_option maxRecDepth 10000 in
set_option maxHeartbeats 1000000 in
theorem wedgeGrid30_exact : wedgeGrid30 = 38157088 := by decide

theorem exact_double_grid_margin :
    (7/40 : ℚ) < (wedgeGrid30 : ℚ) / 200000000 - 3/972 := by
  rw [wedgeGrid30_exact]
  norm_num

#print axioms exact_double_factorial
#print axioms exact_double_factorial_sum
#print axioms wedgeGrid30_exact
#print axioms exact_double_grid_margin
end WilliamsonMurII
