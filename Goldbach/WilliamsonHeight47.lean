import Mathlib

/-!
Exact rational certificates for the high-height proposal of 2026-12-22.
No analytic prime estimates or Goldbach statement are formalized here.
-/
namespace WilliamsonHeight47

def gain : ℚ := (99/100) * (499/1000)^3 / 2^19

theorem gain_exact : gain = 12300898401/52428800000000000 := by
  norm_num [gain]

theorem phase_parameters :
    (499/1000 : ℚ)/62 > 1/155 ∧
    (2/3 : ℚ)-1/100 > 499/1000 ∧
    (999/1000 : ℚ)^3*(400/401)^2 > 99/100 := by
  norm_num

theorem level_parameters :
    (2/3 : ℚ)*(1/1000+1/310) < 3/1000 ∧
    (3/1000 : ℚ) < (999/1000)*(1/100) ∧
    (999/1000 : ℚ)/310 > gain/16 ∧
    0 < gain ∧
    2*gain/16 < 1/1000 := by
  norm_num [gain]

theorem taylor3 :
    (∑ j ∈ Finset.range 11, (3 : ℚ)^j / (Nat.factorial j : ℚ)) =
    899569/44800 := by
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem taylor146 :
    (∑ j ∈ Finset.range 11, (73/50 : ℚ)^j / (Nat.factorial j : ℚ)) =
    508641253117010745246383/118125000000000000000000 := by
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem height47_certificate :
    (899569/44800 : ℚ)^15 *
      (508641253117010745246383/118125000000000000000000 : ℚ) >
      27*((47 : ℚ)^2/(4*gain))^2 := by
  norm_num [gain]

theorem slope_margin (K : ℝ) (hK : 47 ≤ K) :
    4*(K/47-1) ≤ K-47 := by
  linarith

#print axioms gain_exact
#print axioms phase_parameters
#print axioms level_parameters
#print axioms taylor3
#print axioms taylor146
#print axioms height47_certificate
#print axioms slope_margin

end WilliamsonHeight47
