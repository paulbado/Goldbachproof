import Mathlib
open scoped BigOperators

namespace Goldbach.M23DualCofactor

/-- Dual cofactor hybrid exponent. The constraints exactly match the
stationary-phase product transfer; no lower bound on conductor is needed. -/
theorem dual_margin (K u t a D h w L : ℚ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 42/25)
    (hu : 1/2 ≤ u) (hut : u ≤ t) (hs : u+t ≤ 1295/1000)
    (ha : 0 ≤ a) (hD : 0 ≤ D)
    (hh : h ≤ K-1+1/1000000)
    (hw : w = K-u-t-D)
    (hlev : a+D ≤ L)
    (hL : L ≤ 1-K/2-2/1000000)
    (hL' : L ≤ 2-2*u-t-4/1000000) :
    -a-D+(a+h)/2-w+
      (max (a+w-u) 0 + max (2*a+h-t) 0)/2
      ≤ -(1/1000000 : ℚ) := by
  simp only [max_def]
  split_ifs <;> linarith

/-- The full level is admissible across the entire lower product strip. -/
theorem full_lower (K u t : ℚ) (hk : 5/3 ≤ K)
    (hut : u ≤ t) (hs : u+t ≤ 6111/5000) :
    1-K/2-2/1000000 ≤ 2-2*u-t-4/1000000 := by
  linarith

theorem low_poisson_margin (K u t L : ℚ) (hk : 5/3 ≤ K)
    (hs : u+t ≤ 1295/1000) (hL : L ≤ 1-K/2-2/1000000) :
    K-u-t-L-1/100 ≥ 195/1000 := by
  linarith

/-- Algebra behind the conjugated dual product: the twist and character
multiply on the ordinary product, not the ratio. -/
theorem product_convolution {R : Type*} [CommSemiring R]
    (Q Z : Finset ℕ) (A B χ : ℕ → R)
    (hmul : ∀ x y, χ (x*y) = χ x * χ y) :
    (∑ q ∈ Q, A q * χ q) * (∑ k ∈ Z, B k * χ k) =
      ∑ q ∈ Q, ∑ k ∈ Z, (A q * B k) * χ (q*k) := by
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro q hq
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro k hk
  rw [hmul]
  ac_rfl

end Goldbach.M23DualCofactor
#print axioms Goldbach.M23DualCofactor.dual_margin
#print axioms Goldbach.M23DualCofactor.full_lower
#print axioms Goldbach.M23DualCofactor.low_poisson_margin
#print axioms Goldbach.M23DualCofactor.product_convolution
