import Goldbach.M23DoubleCharge
open scoped BigOperators
open Finset

namespace Goldbach.M23AdaptiveCollision
open Goldbach.M23RowCount

/-- Signed coefficients may vary separately at every endpoint and modulus. -/
theorem masked_weight_le (w x y : ℝ) (hw : 0 ≤ w)
    (hx : |x| ≤ 1) (hy : |y| ≤ 1) : w * (x*y) ≤ w := by
  have hab : |x*y| ≤ 1 := by
    rw [abs_mul]
    calc
      |x| * |y| ≤ 1 * 1 := mul_le_mul hx hy (abs_nonneg y) (by norm_num)
      _ = 1 := by norm_num
  calc
    w * (x*y) ≤ w * 1 :=
      mul_le_mul_of_nonneg_left ((le_abs_self _).trans hab) hw
    _ = w := by ring

/-- The off-diagonal collision mass for actual distinct prime divisors.
No upper cutoff on these primes is required. -/
theorem prime_log_mass (P n : ℕ) (S : Finset ℕ) (hP : 1 < P)
    (hn : n ≠ 0) (hS : ∀ q ∈ S, Nat.Prime q ∧ q ∣ n) :
    (∑ q ∈ S, weight P q) ≤ Real.log (n:ℝ) / Real.log (P:ℝ) := by
  have hsub : S ⊆ n.primeFactors := by
    intro q hq
    exact Nat.mem_primeFactors.mpr ⟨(hS q hq).1,(hS q hq).2,hn⟩
  have hd : (∏ q ∈ S, q) ∣ n :=
    (Finset.prod_dvd_prod_of_subset _ _ _ hsub).trans (Nat.prod_primeFactors_dvd n)
  have hprod : (∏ q ∈ S, q) ≠ 0 := by
    intro hz
    rw [hz] at hd
    exact hn (by simpa using hd)
  have hp : (0:ℝ) < ((∏ q ∈ S, q : ℕ):ℝ) := by
    exact_mod_cast Nat.pos_of_ne_zero hprod
  have hle : (((∏ q ∈ S, q : ℕ):ℝ)) ≤ (n:ℝ) := by
    exact_mod_cast Nat.le_of_dvd (Nat.pos_of_ne_zero hn) hd
  have hg := Real.log_le_log hp hle
  have hq : ∀ q ∈ S, (q:ℝ) ≠ 0 := by
    intro q hq
    exact_mod_cast (hS q hq).1.ne_zero
  have hcast : (((∏ q ∈ S, q : ℕ):ℝ)) = ∏ q ∈ S, (q:ℝ) := by push_cast; rfl
  rw [hcast,Real.log_prod hq] at hg
  have hpl : 0 < Real.log (P:ℝ) := Real.log_pos (by exact_mod_cast hP)
  unfold weight
  rw [← Finset.sum_div]
  exact div_le_div_of_nonneg_right hg hpl.le

theorem actual_masked_prime_mass (P n : ℕ) (S : Finset ℕ)
    (f g : ℕ → ℝ) (hP : 1 < P) (hn : n ≠ 0)
    (hS : ∀ q ∈ S, Nat.Prime q ∧ q ∣ n)
    (hf : ∀ q ∈ S, |f q| ≤ 1) (hg : ∀ q ∈ S, |g q| ≤ 1) :
    (∑ q ∈ S, weight P q * (f q*g q)) ≤ Real.log (n:ℝ) / Real.log (P:ℝ) := by
  refine (Finset.sum_le_sum ?_).trans (prime_log_mass P n S hP hn hS)
  intro q hq
  have hq1 : (1:ℝ) ≤ (q:ℝ) := by exact_mod_cast (hS q hq).1.one_lt.le
  have hP1 : (1:ℝ) ≤ (P:ℝ) := by exact_mod_cast hP.le
  have hw : 0 ≤ weight P q := div_nonneg (Real.log_nonneg hq1) (Real.log_nonneg hP1)
  exact masked_weight_le _ _ _ hw (hf q hq) (hg q hq)

/-- Two genuine directed prime-label equations force a congruence,
given a Bézout certificate on the two distinct labels. -/
theorem reciprocal_congruence (p q a b N u v : ℤ)
    (h1 : p+a*q=N) (h2 : q+b*p=N) (hbez : u*p+v*q=1) :
    N ∣ a*b-1 := by
  have hp : (a*b-1)*p=N*(a-1) := calc
    _ = a*(q+b*p)-(p+a*q) := by ring
    _ = _ := by rw [h2,h1]; ring
  have hq : (a*b-1)*q=N*(b-1) := calc
    _ = b*(p+a*q)-(q+b*p) := by ring
    _ = _ := by rw [h1,h2]; ring
  refine ⟨u*(a-1)+v*(b-1),?_⟩
  calc
    a*b-1 = (a*b-1)*(u*p+v*q) := by rw [hbez,mul_one]
    _ = u*((a*b-1)*p)+v*((a*b-1)*q) := by ring
    _ = _ := by rw [hp,hq]; ring

theorem triangle_congruence (p q r a b c N u v : ℤ)
    (h1 : p+a*q=N) (h2 : q+b*r=N) (h3 : r+c*p=N)
    (hbez : u*p+v*q=1) : N ∣ a*b*c+1 := by
  have hp : (a*b*c+1)*p=N*(1-a+a*b) := calc
    _ = (p+a*q)-a*(q+b*r)+a*b*(r+c*p) := by ring
    _ = _ := by rw [h1,h2,h3]; ring
  have hq : (a*b*c+1)*q=N*(1-b+b*c) := calc
    _ = (q+b*r)-b*(r+c*p)+b*c*(p+a*q) := by ring
    _ = _ := by rw [h1,h2,h3]; ring
  refine ⟨u*(1-a+a*b)+v*(1-b+b*c),?_⟩
  calc
    a*b*c+1 = (a*b*c+1)*(u*p+v*q) := by rw [hbez,mul_one]
    _ = u*((a*b*c+1)*p)+v*((a*b*c+1)*q) := by ring
    _ = _ := by rw [hp,hq]; ring

end Goldbach.M23AdaptiveCollision
#print axioms Goldbach.M23AdaptiveCollision.masked_weight_le
#print axioms Goldbach.M23AdaptiveCollision.prime_log_mass
#print axioms Goldbach.M23AdaptiveCollision.actual_masked_prime_mass
#print axioms Goldbach.M23AdaptiveCollision.reciprocal_congruence
#print axioms Goldbach.M23AdaptiveCollision.triangle_congruence
