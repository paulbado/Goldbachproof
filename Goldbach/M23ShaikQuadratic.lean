import Mathlib

/-! Finite algebra for the large-factor proportion and the integrated terminal band.
The analytic moments and sieve estimates are not asserted here. -/
set_option autoImplicit false
open scoped BigOperators
namespace WilliamsonMurII

def reflectedPrimeBand (N i w z : ℕ) : Finset ℕ :=
  (Finset.Icc (w+1) z).filter (fun q => Nat.Prime q ∧ q ∣ N-i)

noncomputable def reflectedLogMass (N i w z : ℕ) (L : ℝ) : ℝ :=
  ∑ q ∈ reflectedPrimeBand N i w z, Real.log (q : ℝ) / L

theorem shaik_quadratic_row {ι : Type*} (s : Finset ι) (v : ι → ℝ)
    {a S e : ℝ} (ha : 0 ≤ a) (he : 0 ≤ e)
    (hv : ∀ i ∈ s, 0 ≤ v i)
    (hmass : S + (∑ i ∈ s, v i) + e = 1) :
    a^2 - 2*a*e ≤ (S-(1-a))^2 +
      ∑ i ∈ s, (2*a*v i - (v i)^2) := by
  have hs := Finset.sum_sq_le_sq_sum_of_nonneg hv
  have ht : 0 ≤ ∑ i ∈ s, v i := Finset.sum_nonneg hv
  have hcross : 0 ≤ 2*e*(∑ i ∈ s, v i) := by positivity
  have hS : S = 1 - (∑ i ∈ s, v i) - e := by linarith
  rw [hS, Finset.sum_sub_distrib, ← Finset.mul_sum]
  nlinarith only [hs, hcross, sq_nonneg e]

theorem shaik_quadratic_nonnegative {ι : Type*} (s : Finset ι) (v : ι → ℝ)
    {a S : ℝ} (hv : ∀ i ∈ s, 0 ≤ v i ∧ v i ≤ 2*a) :
    0 ≤ (S-(1-a))^2 + ∑ i ∈ s, (2*a*v i - (v i)^2) := by
  apply add_nonneg (sq_nonneg _)
  apply Finset.sum_nonneg
  intro i hi
  have h := mul_nonneg (hv i hi).1 (sub_nonneg.mpr (hv i hi).2)
  nlinarith only [h]

theorem shaik_normalized_cauchy {ι : Type*} (s : Finset ι) (f g : ι → ℝ)
    (hn : (s.card : ℝ) ≠ 0) :
    ((∑ i ∈ s, f i * g i) / (s.card : ℝ))^2 ≤
      ((∑ i ∈ s, (f i)^2) / (s.card : ℝ)) *
      ((∑ i ∈ s, (g i)^2) / (s.card : ℝ)) := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s f g
  calc
    _ = (∑ i ∈ s, f i*g i)^2 / (s.card : ℝ)^2 := by rw [div_pow]
    _ ≤ ((∑ i ∈ s, (f i)^2) * ∑ i ∈ s, (g i)^2) / (s.card : ℝ)^2 :=
      div_le_div_of_nonneg_right h (sq_nonneg _)
    _ = _ := by field_simp [hn]

theorem integrated_terminal_margin :
    (1/2500 : ℝ) < 2/3 - 648/973 - 162/991000 := by norm_num

theorem integrated_terminal_exponent {k : ℝ} (hk : 5/3 ≤ k) :
    1 - (81/500)*(2-k)^2 ≤ (1473/2500)*k := by
  have ht := mul_nonneg (show 0 ≤ 3*k-5 by linarith)
    (show 0 ≤ 135*k+176 by linarith)
  nlinarith only [ht]

theorem shaik_covariance_42 {x c : ℝ} (hx : 0 ≤ x) (hx1 : x ≤ 1)
    (hm : x + (29749/100000 : ℝ)*(1-x) - c ≤ 60003/100000)
    (hc : c^2 ≤ ((119/400 : ℝ)^2/2 + 1/100000)*x*(1-x)) :
    x < (5799/10000 : ℝ) := by
  by_contra hn
  have hx0 : (5799/10000 : ℝ) ≤ x := le_of_not_gt hn
  have hcl : (104845549/1000000000 : ℝ) ≤ c := by linarith
  have hcp := mul_nonneg (sub_nonneg.mpr hcl)
    (show 0 ≤ c + 104845549/1000000000 by linarith)
  have hxp := mul_nonneg (sub_nonneg.mpr hx0)
    (show 0 ≤ x + 5799/10000 - 1 by linarith)
  nlinarith only [hc, hcp, hxp]

theorem shaik_quadratic_43_margin :
    (43/100 : ℝ) * (57841/90000) < 640541/2315250 := by norm_num

#print axioms shaik_quadratic_row
#print axioms shaik_quadratic_nonnegative
#print axioms shaik_normalized_cauchy
#print axioms integrated_terminal_margin
#print axioms integrated_terminal_exponent
#print axioms shaik_covariance_42
#print axioms shaik_quadratic_43_margin
end WilliamsonMurII
