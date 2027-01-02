import Mathlib

open scoped BigOperators

namespace Goldbach.M23SharedColumnHinge

theorem row_hinge (a b h : ℝ) :
    a + b ≤ (a + h) + max (b - h) 0 := by
  linarith [le_max_left (b - h) (0 : ℝ)]

theorem finite_column_hinge {ι : Type*} (S : Finset ι)
    (a b : ι → ℝ) (h : ℝ) :
    (∑ i ∈ S, (a i + b i)) ≤
      (∑ i ∈ S, (a i + h)) + (∑ i ∈ S, max (b i - h) 0) := by
  calc
    (∑ i ∈ S, (a i + b i)) ≤
        ∑ i ∈ S, ((a i + h) + max (b i - h) 0) :=
      Finset.sum_le_sum fun i _ => row_hinge (a i) (b i) h
    _ = (∑ i ∈ S, (a i + h)) + (∑ i ∈ S, max (b i - h) 0) :=
      Finset.sum_add_distrib

theorem uniform_derivative_margin :
    (25 / 2 : ℚ) * (1 / 5 + (119 / 1000) / (615 / 1000)) < 5 ∧
    (25 / 2 : ℚ) * (32 / 1000) * (1 / 5) / (615 / 1000) < 1 ∧
    8 * (1295 / 1000 : ℚ) - 5 - 1 > 0 := by
  norm_num

#print axioms row_hinge
#print axioms finite_column_hinge
#print axioms uniform_derivative_margin

end Goldbach.M23SharedColumnHinge
