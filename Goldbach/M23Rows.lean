import Mathlib
import Goldbach.WilliamsonMurII

/-!
# Weighted conditional medium-prime moments for Wall II

Project module for Lean and Mathlib v4.36.0. Build Goldbach.WilliamsonMurII
before running `lake env lean M23Rows.lean`. Only Index and BadFamily are used
from that module.

For P > 1, N > P, v > 0 and K = log N / log P, the integer cutoff in
`selected` means log(smallPart)/log P < K - 1 - u/v. No logarithms are needed.
The weight may depend on the row and on N. In particular w = 1 gives counts.

The conditional estimate in `exclude_of_pair_bound` is an input. The finite
reduction provides neither that estimate nor an unconditional Wall II result.
-/

set_option autoImplicit false

namespace WilliamsonMurII.M23Rows

/-- Small factors with multiplicity, including the boundary q² = P. -/
def smallPart (P n : ℕ) : ℕ :=
  (n.primeFactorsList.filter (fun q => decide (q ^ 2 ≤ P))).prod

/-- High prime factors before removing repetitions. -/
def high (P n : ℕ) : List ℕ :=
  n.primeFactorsList.filter (fun q => decide (P < q ^ 2))

/-- Distinct prime divisors in the medium interval. -/
def medium (P N i : ℕ) : Finset ℕ :=
  (high P (N - i)).toFinset.filter (fun q => q ^ 2 ≤ N)

def m (P N i : ℕ) : ℕ := (medium P N i).card

/-- Integer version of D_{u/v}. -/
def selected (P N u v : ℕ) : Finset ℕ :=
  (Finset.range (Nat.succ P)).filter (fun i =>
    Nat.Prime i ∧ 3 ≤ i ∧ smallPart P (N - i) ^ v * P ^ (u + v) < N ^ v)

theorem mem_selected {P N u v i : ℕ} :
    i ∈ selected P N u v ↔ Index P i ∧
      smallPart P (N - i) ^ v * P ^ (u + v) < N ^ v := by
  simp only [selected, Finset.mem_filter, Finset.mem_range, Index, Nat.lt_succ_iff]
  tauto

theorem mem_high {P n q : ℕ} :
    q ∈ high P n ↔ q ∈ n.primeFactorsList ∧ P < q ^ 2 := by
  simp only [high, List.mem_filter, decide_eq_true_eq]

theorem mem_medium {P N i q : ℕ} (hi : i < N) :
    q ∈ medium P N i ↔ Nat.Prime q ∧ q ∣ N - i ∧ P < q ^ 2 ∧ q ^ 2 ≤ N := by
  have hn : N - i ≠ 0 := by omega
  simp only [medium, Finset.mem_filter, List.mem_toFinset, mem_high,
    Nat.mem_primeFactorsList hn, and_assoc]

private theorem split_list (P : ℕ) (l : List ℕ) :
    (l.filter (fun q => decide (q ^ 2 ≤ P))).prod *
      (l.filter (fun q => decide (P < q ^ 2))).prod = l.prod := by
  induction l with
  | nil => simp
  | cons a l ih =>
    rcases le_or_gt (a ^ 2) P with h | h
    · simp only [List.filter_cons, decide_eq_true_eq, if_pos h, if_neg (not_lt.mpr h),
        List.prod_cons]
      rw [mul_assoc, ih]
    · simp only [List.filter_cons, decide_eq_true_eq, if_pos h, if_neg (not_le.mpr h),
        List.prod_cons]
      rw [mul_left_comm, ih]

theorem split_row (P : ℕ) {n : ℕ} (hn : 0 < n) :
    smallPart P n * (high P n).prod = n :=
  (split_list P n.primeFactorsList).trans (Nat.prod_primeFactorsList hn.ne')

private theorem high_prod_le (P : ℕ) {n : ℕ} (hn : 0 < n) :
    (high P n).prod ≤ n := by
  apply Nat.le_of_dvd hn
  exact ⟨smallPart P n, (split_row P hn).symm.trans (mul_comm _ _)⟩

private theorem list_bound (B : ℕ) (l : List ℕ)
    (hl : ∀ q ∈ l, B < q ^ 2) : (B + 1) ^ l.length ≤ l.prod ^ 2 := by
  induction l with
  | nil => simp
  | cons a l ih =>
    have ha : B + 1 ≤ a ^ 2 := hl a (by simp)
    have hr := ih (fun q hq => hl q (List.mem_cons_of_mem a hq))
    rw [List.length_cons, List.prod_cons, Nat.pow_add_one, Nat.mul_pow, mul_comm _ (B + 1)]
    exact Nat.mul_le_mul ha hr

private theorem high_bound {P n k : ℕ} (hk : k ≤ (high P n).length) :
    (P + 1) ^ k ≤ (high P n).prod ^ 2 :=
  (Nat.pow_le_pow_right (Nat.succ_pos P) hk).trans
    (list_bound P (high P n) (fun _ hq => (mem_high.mp hq).2))

theorem m_le_high (P N i : ℕ) : m P N i ≤ (high P (N - i)).length :=
  (Finset.card_filter_le (high P (N - i)).toFinset (fun q => q ^ 2 ≤ N)).trans
    (List.toFinset_card_le (high P (N - i)))

/-- The length bound holds even before removing any repeated high primes. -/
theorem high_le_three {P N i : ℕ} (hi : i < N) (hN : N < P ^ 2) :
    (high P (N - i)).length ≤ 3 := by
  have hprod := high_prod_le P (Nat.sub_pos_of_lt hi)
  have hlt : (high P (N - i)).prod < (P + 1) ^ 2 :=
    lt_of_lt_of_le (lt_of_le_of_lt (hprod.trans (Nat.sub_le N i)) hN)
      (Nat.pow_le_pow_left (Nat.le_succ P) 2)
  by_contra h
  have hk : 2 * 2 ≤ (high P (N - i)).length := by omega
  have hb := high_bound hk
  rw [Nat.pow_mul] at hb
  exact (not_lt_of_ge hb) (Nat.pow_lt_pow_left hlt (by decide))

theorem m_le_three {P N i : ℕ} (hi : i < N) (hN : N < P ^ 2) :
    m P N i ≤ 3 :=
  (m_le_high P N i).trans (high_le_three hi hN)

/-- On these rows the small part alone rules out three high factors. -/
def noTriple (P N i : ℕ) : Prop :=
  (N - i) ^ 2 < smallPart P (N - i) ^ 2 * (P + 1) ^ 3

theorem m_le_two {P N i : ℕ} (hi : i < N) (ht : noTriple P N i) :
    m P N i ≤ 2 := by
  by_contra h
  have hk : 3 ≤ (high P (N - i)).length :=
    le_trans (show 3 ≤ m P N i by omega) (m_le_high P N i)
  have hb := Nat.mul_le_mul_left (smallPart P (N - i) ^ 2) (high_bound hk)
  rw [← Nat.mul_pow, split_row P (Nat.sub_pos_of_lt hi)] at hb
  exact (not_lt_of_ge hb) ht

/-- Exact integer margin needed to pass from the common cutoff to a row cutoff. -/
def margin (P N u v : ℕ) : Prop := N ^ v ≤ (N - P) ^ v * P ^ u

/-- In particular, η = 1/60 works for N ≥ 2P and P ≥ 2^60. -/
theorem margin_of_twice {P N u v : ℕ} (hN : 2 * P ≤ N) (hP : 2 ^ v ≤ P ^ u) :
    margin P N u v := by
  have h : N ≤ (N - P) * 2 := by omega
  unfold margin
  calc
    N ^ v ≤ ((N - P) * 2) ^ v := Nat.pow_le_pow_left h v
    _ = (N - P) ^ v * 2 ^ v := Nat.mul_pow _ _ _
    _ ≤ (N - P) ^ v * P ^ u := Nat.mul_le_mul_left _ hP

theorem selected_small {P N u v i : ℕ} (hgap : margin P N u v)
    (hi : i ∈ selected P N u v) : smallPart P (N - i) * P < N - i := by
  unfold margin at hgap
  obtain ⟨hi', hc⟩ := mem_selected.mp hi
  by_contra h
  have hle : N - P ≤ smallPart P (N - i) * P :=
    le_trans (Nat.sub_le_sub_left hi'.2.2 N) (le_of_not_gt h)
  have hh := Nat.mul_le_mul_right (P ^ u) (Nat.pow_le_pow_left hle v)
  rw [Nat.mul_pow, mul_assoc, ← Nat.pow_add, Nat.add_comm v u] at hh
  exact (not_lt_of_ge (le_trans hgap hh)) hc

/-- Without a medium prime, all high factors exceed √N. At most one can occur,
even with multiplicity. The smoothness clause then contradicts the cutoff. -/
theorem covered {P N u v i : ℕ} (hb : BadFamily P N) (hgap : margin P N u v)
    (hi : i ∈ selected P N u v) : 1 ≤ m P N i := by
  have hidx := (mem_selected.mp hi).1
  have hiN : i < N := lt_of_le_of_lt hidx.2.2 hb.1
  have hn := Nat.sub_pos_of_lt hiN
  have hs := selected_small hgap hi
  by_contra h
  have hbig : ∀ q ∈ high P (N - i), N < q ^ 2 := by
    intro q hq
    by_contra hle
    have hmem : q ∈ medium P N i :=
      Finset.mem_filter.mpr ⟨List.mem_toFinset.mpr hq, le_of_not_gt hle⟩
    exact h (Finset.one_le_card.mpr ⟨q, hmem⟩)
  have hlen : (high P (N - i)).length ≤ 1 := by
    by_contra hlen'
    have hk : 2 ≤ (high P (N - i)).length := by omega
    have hu := (high_prod_le P hn).trans (Nat.sub_le N i)
    have hbad : (N + 1) ^ 2 ≤ N ^ 2 :=
      (Nat.pow_le_pow_right (Nat.succ_pos N) hk).trans
        ((list_bound N _ hbig).trans (Nat.pow_le_pow_left hu 2))
    exact (not_lt_of_ge hbad) (Nat.pow_lt_pow_left (Nat.lt_succ_self N) (by decide))
  have hprod : (high P (N - i)).prod ≤ P := by
    cases he : high P (N - i) with
    | nil =>
      have h3 := hidx.2.1
      have hP := hidx.2.2
      simp only [List.prod_nil]
      omega
    | cons q qs =>
      have hq : q ∈ high P (N - i) := by rw [he]; simp
      have hq' := (mem_high.mp hq).1
      have hqP := (hb.2.2 i hidx).2 q (Nat.prime_of_mem_primeFactorsList hq')
        (Nat.dvd_of_mem_primeFactorsList hq')
      rw [he, List.length_cons] at hlen
      have hnil : qs = [] := List.length_eq_zero_iff.mp (by omega)
      simpa [hnil] using hqP.le
  have hrow := Nat.mul_le_mul_left (smallPart P (N - i)) hprod
  rw [split_row P hn] at hrow
  exact (not_lt_of_ge hrow) hs

/-- The j-th unordered factorial moment, with M₀ equal to the row weight. -/
noncomputable def M (P N : ℕ) (D : Finset ℕ) (w : ℕ → ℝ) (j : ℕ) : ℝ :=
  ∑ i ∈ D, w i * ((m P N i).choose j : ℝ)

theorem mass (P N : ℕ) (D : Finset ℕ) (w : ℕ → ℝ) :
    M P N D w 0 = ∑ i ∈ D, w i := by
  simp [M]

theorem count (P N : ℕ) (D : Finset ℕ) :
    M P N D (fun _ => 1) 0 = (D.card : ℝ) := by
  simp [mass]

theorem unordered (P N : ℕ) (D : Finset ℕ) (w : ℕ → ℝ) (j : ℕ) :
    M P N D w j =
      ∑ i ∈ D, w i * (((medium P N i).powersetCard j).card : ℝ) := by
  simp only [M, m, Finset.card_powersetCard]

private theorem row_identity (k : ℕ) (hk : 1 ≤ k) (hk' : k ≤ 3) (a : ℝ) :
    a * (k.choose 1 : ℝ) + a * (k.choose 3 : ℝ) =
      a * (k.choose 0 : ℝ) + a * (k.choose 2 : ℝ) := by
  have he : k.choose 1 + k.choose 3 = k.choose 0 + k.choose 2 := by
    interval_cases k <;> decide
  rw [← mul_add, ← mul_add, ← Nat.cast_add, ← Nat.cast_add, he]

/-- Exact identity on any covered set. No positivity hypothesis on the weights. -/
theorem exact_identity {P N : ℕ} {D : Finset ℕ} (hN : N < P ^ 2)
    (hiN : ∀ i ∈ D, i < N) (hc : ∀ i ∈ D, 1 ≤ m P N i) (w : ℕ → ℝ) :
    M P N D w 1 + M P N D w 3 = M P N D w 0 + M P N D w 2 := by
  unfold M
  rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl (fun i hi =>
    row_identity _ (hc i hi) (m_le_three (hiN i hi) hN) (w i))

/-- Rows with no room for triples, determined by the small part alone. -/
def narrow (P N : ℕ) (D : Finset ℕ) : Finset ℕ :=
  D.filter (fun i => (N - i) ^ 2 < smallPart P (N - i) ^ 2 * (P + 1) ^ 3)

private theorem row_relax (k : ℕ) (hk : k ≤ 3) (a : ℝ) (ha : 0 ≤ a) :
    3 * (a * (k.choose 3 : ℝ)) ≤ a * (k.choose 2 : ℝ) := by
  have hn : 3 * k.choose 3 ≤ k.choose 2 := by interval_cases k <;> decide
  have hr : (3 : ℝ) * (k.choose 3 : ℝ) ≤ (k.choose 2 : ℝ) := by exact_mod_cast hn
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left hr ha

/-- On the narrow rows the whole pair term is usable. Elsewhere charge 1/3
of each pair to the possible triple. This bound needs no covering hypothesis. -/
theorem triple_budget {P N : ℕ} {D : Finset ℕ} {w : ℕ → ℝ}
    (hN : N < P ^ 2) (hiN : ∀ i ∈ D, i < N) (hw : ∀ i ∈ D, 0 ≤ w i) :
    3 * M P N D w 3 + M P N (narrow P N D) w 2 ≤ M P N D w 2 := by
  unfold M narrow
  rw [Finset.mul_sum, Finset.sum_filter, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum ?_
  intro i hi
  split
  · rename_i ht
    have hz : (m P N i).choose 3 = 0 :=
      Nat.choose_eq_zero_of_lt (Nat.lt_succ_of_le (m_le_two (hiN i hi) ht))
    simp [hz]
  · rw [add_zero]
    exact row_relax _ (m_le_three (hiN i hi) hN) _ (hw i hi)

theorem selected_identity {P N u v : ℕ} (hb : BadFamily P N)
    (hN : N < P ^ 2) (hgap : margin P N u v) (w : ℕ → ℝ) :
    M P N (selected P N u v) w 1 + M P N (selected P N u v) w 3 =
      M P N (selected P N u v) w 0 + M P N (selected P N u v) w 2 := by
  exact exact_identity hN
    (fun _ hi => lt_of_le_of_lt (mem_selected.mp hi).1.2.2 hb.1)
    (fun _ hi => covered hb hgap hi) w

/-- Finite conditional exclusion. The strict inequality must hold on the
selected set itself. An estimate with the mass of all indices does not suffice. -/
theorem exclude_of_pair_bound {P N u v : ℕ} {w : ℕ → ℝ}
    (hN : N < P ^ 2) (hgap : margin P N u v)
    (hw : ∀ i ∈ selected P N u v, 0 ≤ w i)
    (hc : 3 * M P N (selected P N u v) w 1 <
      3 * M P N (selected P N u v) w 0 + 2 * M P N (selected P N u v) w 2 +
        M P N (narrow P N (selected P N u v)) w 2) :
    ¬ BadFamily P N := by
  intro hb
  have he := selected_identity hb hN hgap w
  have ht := triple_budget (D := selected P N u v) (w := w) hN (fun _ hi =>
    lt_of_le_of_lt (mem_selected.mp hi).1.2.2 hb.1) hw
  linarith only [hc, he, ht]

#print axioms margin_of_twice
#print axioms covered
#print axioms m_le_three
#print axioms m_le_two
#print axioms selected_identity
#print axioms triple_budget
#print axioms exclude_of_pair_bound

end WilliamsonMurII.M23Rows
