import Mathlib

/-! Algebra for the prime grid argument, without analytic estimates. -/
namespace WilliamsonPrimeGrid

theorem reflected_minor (N q r m n : ℤ) :
    (N-q*m)*(N-r*n) - (N-q*n)*(N-r*m) = N*(q-r)*(n-m) := by
  ring

theorem different_labels (q r m n : ℕ) (hp : q.Prime)
    (hqr : ¬ q ∣ r) (hqn : ¬ q ∣ n) : q*m ≠ r*n := by
  intro h
  have ht : q ∣ r*n := by
    rw [← h]
    exact dvd_mul_right q m
  exact (hp.dvd_mul.mp ht).elim hqr hqn

theorem graph_budget (total small top outside deleted remaining err : ℝ)
    (h : 5/3 - err ≤ total)
    (hs : small ≤ 13136/10000 + err)
    (ht : top ≤ 145/100000 + err)
    (ho : outside ≤ 1667/1000000 + err)
    (hd : deleted ≤ (104/100)*(99998/100000-6671/10000) + err)
    (he : total ≤ small + top + outside + deleted + remaining + err) :
    37/10000 ≤ remaining + 6*err := by
  linarith

theorem larger_side (x y K w : ℝ)
    (h : 2-K-w ≤ x+y) (hk : K ≤ 1667/1000) (hw : w ≤ 1/1000) :
    166/1000 ≤ x ∨ 166/1000 ≤ y := by
  by_contra! hn
  linarith

#print axioms reflected_minor
#print axioms different_labels
#print axioms graph_budget
#print axioms larger_side
end WilliamsonPrimeGrid
