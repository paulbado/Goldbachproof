import Mathlib
import Goldbach.M23RowCount
open scoped BigOperators

namespace Goldbach.M23WeightedTrace

/-- Exact weighting of a pair incidence by the number of distinct prime
factors of its remaining cofactor. The dyadic bounds are analytic inputs. -/
def pairRows (P N : ℕ) (Q R : Finset ℕ) : Finset ((ℕ × ℕ) × ℕ) :=
  ((Q.product R).product (M23RowCount.oddLabels P)).filter
    (fun a => Nat.Prime a.1.1 ∧ Nat.Prime a.1.2 ∧ a.1.1 ≠ a.1.2 ∧
      P < a.1.1 * a.1.2 ∧ a.1.1 * a.1.2 ∣ N-a.2)

def cofactorOmega (N : ℕ) (a : (ℕ × ℕ) × ℕ) : ℕ :=
  ((N-a.2)/(a.1.1*a.1.2)).primeFactors.card

theorem pow_antitone_exponent (x : ℝ) (hx : 0 ≤ x) (hx1 : x ≤ 1)
    (a b : ℕ) (hab : a ≤ b) : x^b ≤ x^a := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hab
  clear hab
  have hd : x^d ≤ 1 := by
    induction d with
    | zero => simp
    | succ d ih =>
      rw [pow_succ]
      exact (mul_le_mul_of_nonneg_right ih hx).trans (by simpa using hx1)
  rw [pow_add]
  calc
    _ ≤ x^a * 1 := mul_le_mul_of_nonneg_left hd (pow_nonneg hx a)
    _ = _ := mul_one _

theorem pow_monotone_exponent (x : ℝ) (hx1 : 1 ≤ x)
    (a b : ℕ) (hab : a ≤ b) : x^a ≤ x^b := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hab
  clear hab
  have hx : 0 ≤ x := by linarith
  have hd : 1 ≤ x^d := by
    induction d with
    | zero => simp
    | succ d ih =>
      rw [pow_succ]
      exact (show 1 ≤ 1*x by simpa using hx1).trans (mul_le_mul_of_nonneg_right ih hx)
  rw [pow_add]
  calc
    x^a = x^a * 1 := (mul_one _).symm
    _ ≤ _ := mul_le_mul_of_nonneg_left hd (pow_nonneg hx a)

theorem count_low {α : Type*} (S : Finset α) (w : α → ℕ)
    (x : ℝ) (j : ℕ) (hx : 0 ≤ x) (hx1 : x ≤ 1) :
    ((S.filter (fun a => w a ≤ j)).card : ℝ) * x^j ≤
      ∑ a ∈ S, x^(w a) := by
  classical
  calc
    _ = ∑ _a ∈ S.filter (fun a => w a ≤ j), x^j := by simp [nsmul_eq_mul]
    _ ≤ ∑ a ∈ S.filter (fun a => w a ≤ j), x^(w a) := by
      apply Finset.sum_le_sum
      intro a ha
      exact pow_antitone_exponent x hx hx1 (w a) j (Finset.mem_filter.mp ha).2
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) (fun a _ _ => pow_nonneg hx _)

theorem count_high {α : Type*} (S : Finset α) (w : α → ℕ)
    (x : ℝ) (j : ℕ) (hx1 : 1 ≤ x) :
    ((S.filter (fun a => j ≤ w a)).card : ℝ) * x^j ≤
      ∑ a ∈ S, x^(w a) := by
  classical
  have hx : 0 ≤ x := by linarith
  calc
    _ = ∑ _a ∈ S.filter (fun a => j ≤ w a), x^j := by simp [nsmul_eq_mul]
    _ ≤ ∑ a ∈ S.filter (fun a => j ≤ w a), x^(w a) := by
      apply Finset.sum_le_sum
      intro a ha
      exact pow_monotone_exponent x hx1 j (w a) (Finset.mem_filter.mp ha).2
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) (fun a _ _ => pow_nonneg hx _)

theorem actual_low (P N : ℕ) (Q R : Finset ℕ) (j : ℕ) :
    (((pairRows P N Q R).filter (fun a => cofactorOmega N a ≤ j)).card : ℝ) *
      (9/50:ℝ)^j ≤ ∑ a ∈ pairRows P N Q R, (9/50:ℝ)^(cofactorOmega N a) := by
  exact count_low _ _ _ _ (by norm_num) (by norm_num)

theorem actual_high (P N : ℕ) (Q R : Finset ℕ) (j : ℕ) :
    (((pairRows P N Q R).filter (fun a => j ≤ cofactorOmega N a)).card : ℝ) *
      (11/5:ℝ)^j ≤ ∑ a ∈ pairRows P N Q R, (11/5:ℝ)^(cofactorOmega N a) := by
  exact count_high _ _ _ _ (by norm_num)

/-- Strict log-power gain certified without decimal approximations. -/
theorem low_entropy_margin :
    (9/50:ℝ) * (1 - Real.log (9/50)) ≤ 99/200 := by
  have hp : (50/9:ℝ) ≤ (29/28:ℝ)^49 := by norm_num
  have hl := Real.log_le_log (show (0:ℝ) < 50/9 by norm_num) hp
  rw [Real.log_pow] at hl
  have hh := Real.log_le_sub_one_of_pos (show (0:ℝ) < 29/28 by norm_num)
  have hi : Real.log (9/50:ℝ) = -Real.log (50/9:ℝ) := by
    have he : (9/50:ℝ) = (50/9:ℝ)⁻¹ := by norm_num
    rw [he, Real.log_inv]
  rw [hi]
  norm_num at hl hh ⊢
  linarith

theorem high_entropy_margin :
    (11/5:ℝ) * (1 - Real.log (11/5)) ≤ 22/45 := by
  have hp : (45/44:ℝ)^35 ≤ 11/5 := by norm_num
  have hl := Real.log_le_log (by positivity) hp
  rw [Real.log_pow] at hl
  have hh := Real.log_le_sub_one_of_pos (show (0:ℝ) < (45/44:ℝ)⁻¹ by positivity)
  rw [Real.log_inv] at hh
  norm_num at hl hh ⊢
  linarith

end Goldbach.M23WeightedTrace
#print axioms Goldbach.M23WeightedTrace.pow_antitone_exponent
#print axioms Goldbach.M23WeightedTrace.pow_monotone_exponent
#print axioms Goldbach.M23WeightedTrace.count_low
#print axioms Goldbach.M23WeightedTrace.count_high
#print axioms Goldbach.M23WeightedTrace.actual_low
#print axioms Goldbach.M23WeightedTrace.actual_high
#print axioms Goldbach.M23WeightedTrace.low_entropy_margin
#print axioms Goldbach.M23WeightedTrace.high_entropy_margin
