import Mathlib
import Goldbach.M23Sweep

/-!
# A finite certificate for the proportion of rows having a prime factor at least P

D is the logarithmic mass above the threshold, S the capped small-prime sum.
The analytic estimates for their averages are hypotheses.
-/

set_option autoImplicit false
namespace WilliamsonMurII.M23Sweep

private theorem row_price (K b d s : ℝ) (hk : 5 / 3 ≤ K)
    (hb : b = 0 ∨ b = 1) (hd : d + b * s ≤ K * b) :
    d + (1069 / 2500) * s ≤
      (5 / 3 - (1533 / 4000) + (6 / 25) * (1 - 2 * (1069 / 2500))) * b +
      (25 / 24) * (s - (1533 / 4000)) ^ 2 +
      (K - 5 / 3 + (1069 / 2500) * (1533 / 4000) + (6 / 25) * (1069 / 2500) ^ 2) := by
  have h := sq_nonneg (s - (1533 / 4000) + (12 / 25) * (b - (1069 / 2500)))
  rcases hb with hb | hb <;> subst b <;> linarith only [hd, h, hk]

theorem density_certificate (I : Finset ℕ) (K : ℝ) (b d s : ℕ → ℝ)
    (hi : I.Nonempty) (hk : 5 / 3 ≤ K)
    (hb : ∀ i ∈ I, b i = 0 ∨ b i = 1)
    (hd : ∀ i ∈ I, d i + b i * s i ≤ K * b i)
    (hmass : (K - 1 - (1 / 10000)) * I.card ≤ ∑ i ∈ I, d i)
    (hmean : (1533 / 4000) * (I.card : ℝ) ≤ ∑ i ∈ I, s i)
    (hsecond : (∑ i ∈ I, (s i - (1533 / 4000)) ^ 2) ≤ (2833 / 50000) * (I.card : ℝ)) :
    (1069 / 2500) * (I.card : ℝ) < ∑ i ∈ I, b i := by
  have he := Finset.sum_le_sum (s := I) (fun i h =>
    row_price K (b i) (d i) (s i) hk (hb i h) (hd i h))
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, nsmul_eq_mul] at he
  have hp : (0 : ℝ) < I.card := by exact_mod_cast Finset.card_pos.mpr hi
  linarith only [hmass, hmean, hsecond, he, hp]

theorem good_density (P N : ℕ) (I : Finset ℕ) (K : ℝ) (d s : ℕ → ℝ)
    (hi : I.Nonempty) (hk : 5 / 3 ≤ K)
    (hd : ∀ i ∈ I, d i + (good P (N-i) : ℝ) * s i ≤ K * good P (N-i))
    (hmass : (K - 1 - (1 / 10000)) * I.card ≤ ∑ i ∈ I, d i)
    (hmean : (1533 / 4000) * (I.card : ℝ) ≤ ∑ i ∈ I, s i)
    (hsecond : (∑ i ∈ I, (s i - (1533 / 4000)) ^ 2) ≤ (2833 / 50000) * (I.card : ℝ)) :
    (1069 / 2500) * (I.card : ℝ) < ∑ i ∈ I, (good P (N-i) : ℝ) := by
  refine density_certificate I K (fun i => (good P (N-i) : ℝ)) d s hi hk ?_ hd hmass hmean hsecond
  intro i _
  unfold good
  split <;> simp

#print axioms density_certificate
#print axioms good_density
end WilliamsonMurII.M23Sweep
