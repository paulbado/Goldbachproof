import Mathlib
namespace Goldbach.M23CofactorSplit

theorem local_factor (p : ℚ) (hp : 2 < p) :
    1 + ((p - 1) / (p - 2)) / (p - 1) = (p - 1) / (p - 2) := by
  have h1 : p - 1 ≠ 0 := by linarith
  have h2 : p - 2 ≠ 0 := by linarith
  field_simp [h1, h2] <;> ring

theorem rough_complement_large (b d t : ℚ) (hd : 0 ≤ d)
    (hb : b ≤ t) (ht : 0 ≤ t) (h : t * t < b * d) : t < d := by
  by_contra hn
  have hdt : d ≤ t := le_of_not_gt hn
  have hbd : b * d ≤ t * d := mul_le_mul_of_nonneg_right hb hd
  have htd : t * d ≤ t * t := mul_le_mul_of_nonneg_left hdt ht
  exact (not_lt_of_ge (hbd.trans htd)) h

theorem cofactor_cap_exact :
    (2 * (18 / 100 : ℚ) / (319 / 1000)) / 200 = 9 / 1595 := by
  norm_num

theorem joint_density_margin (t s r : ℚ) (ht : 815 / 10000 ≤ t)
    (hs : s ≤ 9 / 1595) (hr : r ≤ 1 / 150) :
    69 / 1000 < t - s - r := by
  have hm : (69 / 1000 : ℚ) < 815 / 10000 - 9 / 1595 - 1 / 150 := by norm_num
  linarith

theorem no_shared_prime_on_short_difference (p h d : ℕ)
    (hp : Nat.Prime p) (hd : 0 < d) (hlt : d < p)
    (hh : ¬ p ∣ h) : ¬ p ∣ h * d := by
  intro hdiv
  rcases hp.dvd_mul.mp hdiv with h₁ | h₂
  · exact hh h₁
  · exact (not_le_of_gt hlt) (Nat.le_of_dvd hd h₂)

#print axioms no_shared_prime_on_short_difference
#print axioms local_factor
#print axioms rough_complement_large
#print axioms cofactor_cap_exact
#print axioms joint_density_margin
end Goldbach.M23CofactorSplit
