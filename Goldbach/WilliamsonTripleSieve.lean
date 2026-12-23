import Mathlib

/-! Exponent and local density checks for the three-prime sieve.
No analytic estimate is formalized here. -/
namespace WilliamsonTripleSieve

theorem anchor (d K v p a r : ℝ)
    (hd : 0 < d) (hd' : d ≤ 1/100)
    (hK : K ≤ 5/3+d/1000) (hv : v ≤ 2/3+d/500)
    (hv' : 2/3-d/1000 ≤ v)
    (hp : 1/2+d ≤ p) (ha : 1/2+d ≤ a) (hr : 1/2+d ≤ r)
    (hs : p+a+r ≤ K-d) :
    0 < v+d/500-a ∧ 2*(v+d/500-a) < p+r-v-d/500 ∧
    p < 2*(p+r-v-d/500) ∧ 1/3+19*d/10 < p+r-v-d/500 ∧
    v+d/500-a < p := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem small_mixed (d K v w g₁ g₂ g₃ x : ℝ)
    (hd : 0 < d) (hd' : d ≤ 1/100)
    (hK : 5/3-d/1000 ≤ K) (hv : v ≤ 2/3+d/500)
    (hw : w ≤ d/1000)
    (hg₁ : 1/3+19*d/10 ≤ g₁) (hg₂ : 1/3+19*d/10 ≤ g₂)
    (hg₃ : 1/3+19*d/10 ≤ g₃) (he : x = K-g₁-g₂-g₃) :
    w+v-K/2+max 0 (x-g₃)/2 ≤ -3*d := by
  rcases le_total 0 (x-g₃) with h | h
  · rw [max_eq_right h]
    linarith
  · rw [max_eq_left h]
    linarith

theorem density (p : ℝ) (hp : 2 ≤ p) :
    (p-1)^3*(p-2) ≤ (p-1)^4 := by
  have hn : 0 ≤ (p-1)^3 := pow_nonneg (by linarith) 3
  calc
    _ ≤ (p-1)^3*(p-1) := mul_le_mul_of_nonneg_left (by linarith) hn
    _ = _ := by ring

theorem double_rows (p triple : ℝ) (hp : 2917/10000 ≤ p)
    (ht : triple ≤ 9905/1000000) : 2817/10000 < p-triple := by linarith

#print axioms anchor
#print axioms small_mixed
#print axioms density
#print axioms double_rows
end WilliamsonTripleSieve
