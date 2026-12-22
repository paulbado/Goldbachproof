import Mathlib

/-! Elementary rational certificates for the 17.85 complementary height
proposal. No derivative test, analytic sieve, or Goldbach result is
formalized here. -/
namespace WilliamsonHBHeight

def g1 : ℚ := 139/625000
def g2 : ℚ := 209/1000000
def g3 (K : ℚ) : ℚ := (249/1000)/(2*K*(2*K-1))

theorem phase_orders :
    1 + ((719/40 : ℚ)-19959/10000)/(4994/10000) < 33 ∧
    1 + ((73/4 : ℚ)-19959/10000)/(4994/10000) < 34 ∧
    3 + ((47 : ℚ)-19959/10000)/(4994/10000) < 94 ∧
    ((719/40 : ℚ)-9979/10000)/(65/100) < 33 ∧
    ((73/4 : ℚ)-9979/10000)/(65/100) < 34 := by
  norm_num

theorem phase_savings :
    (2497/10000 : ℚ)/(34*33) - 1/2000000000 > g1 ∧
    (2497/10000 : ℚ)/(35*34) - 1/2000000000 > g2 ∧
    (2497/10000 : ℚ)/(94*93) - 1/2000000000 > g3 47 ∧
    (1/2000 : ℚ) > g1 ∧ g1 > g2 ∧
    2*g1 < 45/100000 ∧
    (2/3 : ℚ)*(1/1000+g1) < 82/100000 := by
  norm_num [g1, g2, g3]

theorem exp_lower_three :
    (∑ j ∈ Finset.range 13, (3 : ℚ)^j / (Nat.factorial j : ℚ)) >
      20085/1000 := by
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem exp_lower_first :
    (∑ j ∈ Finset.range 16, (2347/1000 : ℚ)^j / (Nat.factorial j : ℚ)) >
      130677/12500 := by
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem exp_lower_second :
    (∑ j ∈ Finset.range 16, (309/125 : ℚ)^j / (Nat.factorial j : ℚ)) >
      2369223/200000 := by
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem exp_lower_third :
    (∑ j ∈ Finset.range 17, (2747/1000 : ℚ)^j / (Nat.factorial j : ℚ)) >
      7797887/500000 := by
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem height_budget_certificates :
    (20085/1000 : ℚ)^5*(130677/12500) > 27/(4*g1)^2 ∧
    (20085/1000 : ℚ)^5*(2369223/200000) > 27/(4*g2)^2 ∧
    (20085/1000 : ℚ)^5*(7797887/500000) > 27/(4*g3 (73/4))^2 := by
  norm_num [g1, g2, g3]

#print axioms phase_orders
#print axioms phase_savings
#print axioms exp_lower_three
#print axioms exp_lower_first
#print axioms exp_lower_second
#print axioms exp_lower_third
#print axioms height_budget_certificates

end WilliamsonHBHeight
