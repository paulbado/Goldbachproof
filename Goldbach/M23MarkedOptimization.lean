import Mathlib
set_option maxHeartbeats 8000000
set_option maxRecDepth 10000
open scoped BigOperators
namespace Goldbach.M23MarkedOptimization

def chooseQ (n k : ℕ) : ℚ := (n.choose k : ℚ)
def low2 (n : ℕ) : ℚ := 1 - chooseQ n 1 + chooseQ n 2
def high2 (B n : ℕ) : ℚ := chooseQ n 1 - (2 / ((B:ℚ)-1)) * chooseQ n 2
def low5a (n : ℕ) : ℚ :=
  1 - chooseQ n 1 + chooseQ n 2 - (68/75)*chooseQ n 3 +
  (47/75)*chooseQ n 4 - (1/15)*chooseQ n 5
def high5a (n : ℕ) : ℚ :=
  chooseQ n 1 - chooseQ n 2 + (68/75)*chooseQ n 3 -
  (47/75)*chooseQ n 4 + (149/630)*chooseQ n 5
def low5b (n : ℕ) : ℚ :=
  1 - chooseQ n 1 + chooseQ n 2 - chooseQ n 3 +
  chooseQ n 4 - (5/42)*chooseQ n 5
def high5b (n : ℕ) : ℚ :=
  chooseQ n 1 - chooseQ n 2 + chooseQ n 3 -
  chooseQ n 4 + (2/3)*chooseQ n 5
def ValidCover (f g : ℕ → ℚ) (B : ℕ) : Prop :=
  ∀ n ≤ B, 0 ≤ f n ∧ 0 ≤ g n ∧ 1 ≤ f n + g n

theorem cover2a : ValidCover low2 (high2 9) 9 := by
  intro n hn
  interval_cases n <;> norm_num [low2, high2, chooseQ, Nat.choose]
theorem cover2b : ValidCover low2 (high2 12) 12 := by
  intro n hn
  interval_cases n <;> norm_num [low2, high2, chooseQ, Nat.choose]
theorem cover5a : ValidCover low5a high5a 45 := by
  intro n hn
  interval_cases n <;> norm_num [low5a, high5a, chooseQ, Nat.choose]
theorem cover5b : ValidCover low5b high5b 42 := by
  intro n hn
  interval_cases n <;> norm_num [low5b, high5b, chooseQ, Nat.choose]

theorem cover_expectation {ι : Type*} (S : Finset ι) (w : ι → ℚ)
    (n : ι → ℕ) (f g : ℕ → ℚ) (B : ℕ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hn : ∀ i ∈ S, n i ≤ B)
    (hv : ValidCover f g B) :
    (∑ i ∈ S, w i) ≤
      (∑ i ∈ S, w i * f (n i)) + ∑ i ∈ S, w i * g (n i) := by
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  have h := (hv (n i) (hn i hi)).2.2
  calc
    w i = w i * 1 := (mul_one _).symm
    _ ≤ w i * (f (n i) + g (n i)) := mul_le_mul_of_nonneg_left h (hw i hi)
    _ = _ := by ring

theorem marked_hybrid (K t j a D h : ℚ)
    (ha : 0 ≤ a) (hD : 0 ≤ D) (hL : a+D ≤ 1-K/2-2/1000000)
    (hh : h ≤ K-1+1/1000000)
    (htj : K-1+1/1000000+1/2000 ≤ t+j)
    (htj' : t+j ≤ 9/10) (hlarge : 1/10000000000 ≤ a+D) :
    -a-D+(max (2*a+h-K+t+j+D) 0+max (2*a+h-t-j) 0)/2
      ≤ -(1/10000000000 : ℚ) := by
  simp only [max_def]
  split_ifs <;> linarith

theorem marked_bad_hybrid (K t jg jb a D h : ℚ)
    (ha : 0 ≤ a) (hD : 0 ≤ D) (hjg : 0 ≤ jg)
    (hjb : 1/1000 ≤ jb) (hL : a+D ≤ 1-K/2-2/1000000)
    (hh : h ≤ K-1+1/1000000)
    (hb : K-1+1/1000000 ≤ t+jb)
    (htj : t+jg+jb ≤ 9/10) :
    -a-D-jb+(max (2*a+h-K+t+jg+jb+D) 0+max (2*a+h-t-jg) 0)/2
      ≤ -(1/1000000 : ℚ) := by
  simp only [max_def]
  split_ifs <;> linarith

theorem adaptive_third_margin (K s j a D h : ℚ)
    (hh : h ≤ K-1+1/1000000) (hsmall : a+D ≤ 1/10000000000)
    (hj : j ≤ K-s-(K-1+1/1000000)/3-17/5000) :
    h/6-(K-s-j-D-a)/2 ≤ -(1/1000 : ℚ) := by linarith

theorem adaptive_gram_margin (K u t j D : ℚ)
    (hd : D ≤ 1/10000000000)
    (hj : j ≤ (4-(u+t)-3*t)/4-1/500) :
    4*(K-1+1/1000000)-3*u-4*(K-u-t-j-D)+3/5000
      ≤ -(7/1000 : ℚ) := by linarith

theorem adaptive_poisson_margin (K s j : ℚ)
    (hk : 5/3 ≤ K)
    (hj : j ≤ K-s-(K-1+1/1000000)/3-17/5000) :
    K-s-j-(1-K/2-2/1000000)-1/100 ≥ (48/1000 : ℚ) := by linarith

end Goldbach.M23MarkedOptimization
#print axioms Goldbach.M23MarkedOptimization.cover2a
#print axioms Goldbach.M23MarkedOptimization.cover2b
#print axioms Goldbach.M23MarkedOptimization.cover5a
#print axioms Goldbach.M23MarkedOptimization.cover5b
#print axioms Goldbach.M23MarkedOptimization.cover_expectation
#print axioms Goldbach.M23MarkedOptimization.marked_hybrid
#print axioms Goldbach.M23MarkedOptimization.marked_bad_hybrid
#print axioms Goldbach.M23MarkedOptimization.adaptive_third_margin
#print axioms Goldbach.M23MarkedOptimization.adaptive_gram_margin
#print axioms Goldbach.M23MarkedOptimization.adaptive_poisson_margin
