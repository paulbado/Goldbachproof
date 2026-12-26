import Goldbach.WilliamsonMurII

namespace WilliamsonRankControls
open WilliamsonMurII

/-- A marked product cannot have two prime factors in the selected range,
provided the three contributions have disjoint log mass. -/
theorem no_second_factor {a b s : ℝ}
    (ha : 751/1000 < a) (hb : 751/1000 < b)
    (hs : 2503/10000 < s) (h : a+b+s ≤ 7/4) : False := by
  linarith

/-- The congruence used to select controls is exactly the previous rank test. -/
theorem previous_rank {p P N j : ℕ} (hp : PreviousPrime p P)
    (hn : 3*p+3 ≤ N) (hj : Index p j) (he : N % p = j % p) :
    PreviousRankConditions p P N :=
  ⟨hp, hn, j, hj, he⟩

/-- The rising part of the two-prime integrand, expressed without derivatives.
The final bound is a sufficient condition for monotonicity on the whole range. -/
theorem derivative_sign {s g u : ℝ} (hg : 0 < g) (h : 2*g ≤ s)
    (hs : s ≤ 4*g + g/50) (hu : u ≤ 6/5) :
    0 < s - (s-g)*u := by
  have hsg : 0 ≤ s-g := by linarith
  nlinarith [mul_le_mul_of_nonneg_left hu hsg]

/-- After zeroing the inadmissible heights, a large remaining mean
forces more than one percent simultaneous successes. -/
theorem density {ι : Type*} (H : Finset ι) (a : ι → ℝ)
    (cap : ∀ i ∈ H, a i ≤ 101/100)
    (avg : 121/1000 * (H.card : ℝ) < ∑ i ∈ H, a i) :
    (H.card : ℝ)/100 <
      ((H.filter fun i => 11/100 < a i).card : ℝ) := by
  classical
  have hsum : (∑ i ∈ H, a i) ≤
      ∑ i ∈ H, ((11/100 : ℝ) + if 11/100 < a i then (1 : ℝ) else 0) := by
    apply Finset.sum_le_sum
    intro i hi
    by_cases h : 11/100 < a i
    · rw [if_pos h]
      linarith [cap i hi]
    · rw [if_neg h]
      linarith
  rw [Finset.sum_add_distrib, ← Finset.sum_filter] at hsum
  simp only [Finset.sum_const, nsmul_eq_mul, mul_one] at hsum
  linarith [show 0 ≤ (H.card : ℝ) by positivity]

#print axioms no_second_factor
#print axioms previous_rank
#print axioms derivative_sign
#print axioms density

end WilliamsonRankControls
