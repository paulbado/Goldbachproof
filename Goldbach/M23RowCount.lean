import Mathlib
open scoped BigOperators

namespace Goldbach.M23RowCount

def highFactors (P n : ℕ) : Finset ℕ :=
  (Finset.range (P+1)).filter (fun q => Nat.Prime q ∧ P < q*q ∧ q ∣ n)

def oddLabels (P : ℕ) : Finset ℕ :=
  (Finset.range (P+1)).filter (fun l => Nat.Prime l ∧ l ≠ 2)

noncomputable def weight (P q : ℕ) : ℝ :=
  Real.log (q : ℝ) / Real.log (P : ℝ)

noncomputable def rowExcess (S : Finset ℕ) (f : ℕ → ℝ) : ℝ :=
  max ((∑ q ∈ S, min (f q) (9217/10000)) - 9217/10000) 0

theorem excess_pos_iff (S : Finset ℕ) (f : ℕ → ℝ)
    (hf : ∀ q ∈ S, (1/2 : ℝ) ≤ f q) :
    0 < rowExcess S f ↔ 2 ≤ S.card := by
  have hmin : (∑ q ∈ S, min (f q) (9217/10000 : ℝ)) ≤
      (S.card : ℝ) * (9217/10000) := by
    calc
      _ ≤ ∑ _q ∈ S, (9217/10000 : ℝ) :=
        Finset.sum_le_sum (fun q hq => min_le_right _ _)
      _ = _ := by simp [nsmul_eq_mul]
  have hmax : (S.card : ℝ) * (1/2) ≤
      ∑ q ∈ S, min (f q) (9217/10000 : ℝ) := by
    calc
      _ = ∑ _q ∈ S, (1/2 : ℝ) := by simp [nsmul_eq_mul]
      _ ≤ _ := Finset.sum_le_sum (fun q hq => le_min (hf q hq) (by norm_num))
  unfold rowExcess
  constructor
  · intro hz
    by_contra! hc
    have hc' : (S.card : ℝ) < 2 := by exact_mod_cast hc
    have h1 : S.card ≤ 1 := by omega
    have h1' : (S.card : ℝ) ≤ 1 := by exact_mod_cast h1
    have hu : (∑ q ∈ S, min (f q) (9217/10000 : ℝ)) - 9217/10000 ≤ 0 := by linarith
    rw [max_eq_right hu] at hz
    exact (lt_irrefl 0) hz
  · intro hc
    have hc' : (2 : ℝ) ≤ (S.card : ℝ) := by exact_mod_cast hc
    have hh : 0 < (∑ q ∈ S, min (f q) (9217/10000 : ℝ)) - 9217/10000 := by linarith
    exact lt_of_lt_of_le hh (le_max_left _ _)

theorem row_budget (S : Finset ℕ) (f : ℕ → ℝ) :
    (∑ q ∈ S, f q) ≤ 9217/10000 +
      (∑ q ∈ S, (f q - min (f q) (9217/10000))) + rowExcess S f := by
  have h : (∑ q ∈ S, f q) =
      (∑ q ∈ S, min (f q) (9217/10000)) +
      (∑ q ∈ S, (f q - min (f q) (9217/10000))) := by
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro q hq
    ring
  have hh := le_max_left ((∑ q ∈ S, min (f q) (9217/10000 : ℝ)) - 9217/10000) (0:ℝ)
  unfold rowExcess
  linarith

theorem high_weight_half (P n q : ℕ) (hP : 1 < P) (hq : q ∈ highFactors P n) :
    (1/2 : ℝ) ≤ weight P q := by
  have hq' := (Finset.mem_filter.mp hq).2
  have hp' : (1:ℝ) < (P:ℝ) := by exact_mod_cast hP
  have hP0 : (0:ℝ) < (P:ℝ) := by linarith
  have hr : (P:ℝ) < (q:ℝ) * (q:ℝ) := by exact_mod_cast hq'.2.1
  have hq0 : (0:ℝ) < (q:ℝ) := by exact_mod_cast hq'.1.pos
  have hg := Real.log_lt_log hP0 hr
  rw [Real.log_mul (ne_of_gt hq0) (ne_of_gt hq0)] at hg
  unfold weight
  apply (le_div_iff₀ (Real.log_pos hp')).2
  linarith

theorem row_support (P N : ℕ) (hP : 1 < P) :
    (oddLabels P).filter (fun l => 0 < rowExcess (highFactors P (N-l)) (weight P)) =
    (oddLabels P).filter (fun l => 2 ≤ (highFactors P (N-l)).card) := by
  classical
  ext l
  simp only [Finset.mem_filter]
  rw [excess_pos_iff _ _ (fun q hq => high_weight_half P (N-l) q hP hq)]

/-- Scalar certificate for the uniform row-count interface. The analytic
BV tail and clipping estimates remain separate, not proved here. -/
theorem scalar_gap (x : ℚ) (hx : 0 ≤ x) :
    (5/3-9217/10000+x)*(30697/100000) -
      (30697/100000)^2/8 + (30697/100000)^3/48 -
      (30697/100000)^4/384 + (30697/100000)^5/3840
       < 21749029/100000000 + (97709/100000)*x := by
  norm_num at *
  linarith

end Goldbach.M23RowCount
#print axioms Goldbach.M23RowCount.excess_pos_iff
#print axioms Goldbach.M23RowCount.row_budget
#print axioms Goldbach.M23RowCount.high_weight_half
#print axioms Goldbach.M23RowCount.row_support
#print axioms Goldbach.M23RowCount.scalar_gap
