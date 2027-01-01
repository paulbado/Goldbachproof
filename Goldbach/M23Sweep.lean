import Goldbach.WilliamsonSmoothRows

/-! A moving cutoff identity for Wall II. Prime factors in (y,P)
are counted with multiplicity. The weights and y can vary by row. -/

set_option autoImplicit false
namespace WilliamsonMurII.M23Sweep

def low (y n : ℕ) : ℕ :=
  (n.primeFactorsList.filter (fun q => decide (q ≤ y))).prod

def mid (P y n : ℕ) : List ℕ :=
  n.primeFactorsList.filter (fun q => decide (y < q ∧ q < P))

def topPart (P n : ℕ) : List ℕ :=
  n.primeFactorsList.filter (fun q => decide (P ≤ q))

def cut (P y n : ℕ) : ℕ := if low y n * P ≤ n then 1 else 0

def good (P n : ℕ) : ℕ := if topPart P n = [] then 0 else 1

theorem good_iff {P n : ℕ} (hn : 0 < n) :
    good P n = 1 ↔ ∃ q, Nat.Prime q ∧ P ≤ q ∧ q ∣ n := by
  have hm : ∀ q, q ∈ topPart P n ↔ Nat.Prime q ∧ P ≤ q ∧ q ∣ n := by
    intro q
    simp only [topPart, List.mem_filter, Nat.mem_primeFactorsList hn.ne', decide_eq_true_eq]
    tauto
  rw [← exists_congr hm]
  unfold good
  cases topPart P n with
  | nil => simp
  | cons a l =>
    constructor
    · intro _
      exact ⟨a, by simp⟩
    · intro _
      simp

private theorem split_list {P y : ℕ} (hy : y < P) (l : List ℕ) :
    (l.filter (fun q => decide (q ≤ y))).prod *
      ((l.filter (fun q => decide (y < q ∧ q < P))).prod *
        (l.filter (fun q => decide (P ≤ q))).prod) = l.prod := by
  induction l with
  | nil => simp
  | cons q l ih =>
    rw [List.prod_cons, ← ih]
    by_cases h : q ≤ y
    · have h' : q < P := lt_of_le_of_lt h hy
      simp [h, not_lt.mpr h, not_le.mpr h', mul_assoc]
    · have h' : y < q := lt_of_not_ge h
      by_cases hq : q < P
      · simp [h, h', hq, not_le.mpr hq, mul_left_comm, mul_comm]
      · simp [h, hq, le_of_not_gt hq, mul_assoc, mul_left_comm, mul_comm]

theorem split_row {P y n : ℕ} (hy : y < P) (hn : 0 < n) :
    low y n * ((mid P y n).prod * (topPart P n).prod) = n :=
  (split_list hy n.primeFactorsList).trans (Nat.prod_primeFactorsList hn.ne')

private theorem prod_lower (s : ℕ) (l : List ℕ) (h : ∀ q ∈ l, s ≤ q) :
    s ^ l.length ≤ l.prod := by
  induction l with
  | nil => simp
  | cons a l ih =>
    have ht := ih (fun q hq => h q (List.mem_cons_of_mem a hq))
    rw [List.length_cons, List.prod_cons, pow_succ']
    exact Nat.mul_le_mul (h a (by simp)) ht

private theorem mid_bounds {P y n q : ℕ} (h : q ∈ mid P y n) :
    y < q ∧ q < P := by
  simpa only [decide_eq_true_eq] using (List.mem_filter.mp h).2

theorem mid_lower (P y n : ℕ) :
    (y + 1) ^ (mid P y n).length ≤ (mid P y n).prod :=
  prod_lower (y+1) (mid P y n) (fun _ hq => (mid_bounds hq).1)

private theorem lower_two {P y n : ℕ} (hs : P < (y + 1) ^ 2)
    (h : 2 ≤ (mid P y n).length) : P < (mid P y n).prod :=
  lt_of_lt_of_le hs ((Nat.pow_le_pow_right (Nat.succ_pos y) h).trans (mid_lower P y n))

private theorem prod_bounds {P y n : ℕ} (hy : y < P) (hn : 0 < n) :
    0 < low y n ∧ 0 < (mid P y n).prod ∧ 0 < (topPart P n).prod ∧
      (mid P y n).prod * (topPart P n).prod ≤ n := by
  have eq := split_row hy hn
  have hp : 0 < low y n * ((mid P y n).prod * (topPart P n).prod) := by rw [eq]; exact hn
  have h1 := Nat.pos_of_mul_pos_right hp
  have h2 := Nat.pos_of_mul_pos_left hp
  exact ⟨h1, Nat.pos_of_mul_pos_right h2, Nat.pos_of_mul_pos_left h2,
    Nat.le_of_dvd hn ⟨low y n, eq.symm.trans (mul_comm _ _)⟩⟩

theorem mid_le_three {P y n : ℕ} (hy : y < P) (hs : P < (y + 1) ^ 2)
    (hn : 0 < n) (hN : n < P ^ 2) : (mid P y n).length ≤ 3 := by
  have hb := prod_bounds hy hn
  have hm : (mid P y n).prod ≤ n :=
    (Nat.le_mul_of_pos_right _ hb.2.2.1).trans hb.2.2.2
  by_contra h
  have h4 : 4 ≤ (mid P y n).length := by omega
  have hle := (Nat.pow_le_pow_right (Nat.succ_pos y) h4).trans ((mid_lower P y n).trans hm)
  have hlt : P ^ 2 < (y + 1) ^ 4 := by
    rw [show (4 : ℕ) = 2 * 2 by decide, pow_mul]
    exact Nat.pow_lt_pow_left hs (by decide)
  exact (not_le.mpr (hN.trans hlt)) hle

theorem mid_le_two {P y n : ℕ} (hy : y < P) (hn : 0 < n)
    (h3 : n < (y + 1) ^ 3) : (mid P y n).length ≤ 2 := by
  have hb := prod_bounds hy hn
  have hm : (mid P y n).prod ≤ n :=
    (Nat.le_mul_of_pos_right _ hb.2.2.1).trans hb.2.2.2
  by_contra h
  have k : 3 ≤ (mid P y n).length := by omega
  exact (not_le.mpr h3) ((Nat.pow_le_pow_right (Nat.succ_pos y) k).trans
    ((mid_lower P y n).trans hm))

private theorem cut_iff {P y n : ℕ} (hy : y < P) (hn : 0 < n) :
    low y n * P ≤ n ↔ P ≤ (mid P y n).prod * (topPart P n).prod := by
  have hp := (prod_bounds hy hn).1
  exact (show low y n * P ≤ n ↔
      low y n * P ≤ low y n * ((mid P y n).prod * (topPart P n).prod) by
    rw [split_row hy hn]).trans (Nat.mul_le_mul_left_iff hp)

private theorem mid_short {P y n : ℕ} (hP : 1 < P)
    (h : (mid P y n).length ≤ 1) : (mid P y n).prod < P := by
  cases e : mid P y n with
  | nil => simpa using hP
  | cons q l =>
    have hq : q ∈ mid P y n := by rw [e]; simp
    have hl : l = [] := by
      rw [e, List.length_cons] at h
      exact List.length_eq_zero_iff.mp (by omega)
    simpa [hl] using (mid_bounds hq).2

theorem cut_split {P y n : ℕ} (hP : 1 < P) (hy : y < P)
    (hs : P < (y + 1) ^ 2) (hn : 0 < n) (hN : n < P ^ 2) :
    cut P y n = good P n + (if 2 ≤ (mid P y n).length then 1 else 0) := by
  have hb := prod_bounds hy hn
  by_cases ht : topPart P n = []
  · by_cases hm : 2 ≤ (mid P y n).length
    · have he : low y n * P ≤ n := (cut_iff hy hn).2 (by
        simpa [ht] using (lower_two hs hm).le)
      simp [cut, good, ht, he, hm]
    · have he : ¬low y n * P ≤ n := by
        rw [cut_iff hy hn, ht, List.prod_nil, mul_one]
        exact not_le.mpr (mid_short hP (by omega))
      simp [cut, good, ht, he, hm]
  · have hp : P ≤ (topPart P n).prod := by
      have hk : 1 ≤ (topPart P n).length := by
        cases e : topPart P n with
        | nil => exact (ht e).elim
        | cons => simp
      have ha : ∀ q ∈ topPart P n, P ≤ q := by
        intro q hq
        simpa only [decide_eq_true_eq] using (List.mem_filter.mp hq).2
      simpa using (Nat.pow_le_pow_right (by omega : 0 < P) hk).trans
        (prod_lower P (topPart P n) ha)
    have he : low y n * P ≤ n := (cut_iff hy hn).2
      (hp.trans (Nat.le_mul_of_pos_left _ hb.2.1))
    have hm : ¬2 ≤ (mid P y n).length := by
      intro hk
      have hle := (Nat.mul_le_mul (lower_two hs hk).le hp).trans hb.2.2.2
      rw [sq] at hN
      omega
    simp [cut, good, ht, he, hm]

theorem row_identity {P y n : ℕ} (hP : 1 < P) (hy : y < P)
    (hs : P < (y + 1) ^ 2) (hn : 0 < n) (hN : n < P ^ 2) :
    cut P y n + 2 * Nat.choose (mid P y n).length 3 =
      good P n + Nat.choose (mid P y n).length 2 := by
  have hm := mid_le_three hy hs hn hN
  rw [cut_split hP hy hs hn hN, add_assoc]
  apply congrArg (good P n + ·)
  generalize (mid P y n).length = k at hm ⊢
  interval_cases k <;> decide

theorem pair_only {P y n : ℕ} (hP : 1 < P) (hy : y < P)
    (hs : P < (y + 1) ^ 2) (hn : 0 < n) (hN : n < P ^ 2)
    (h3 : n < (y + 1) ^ 3) :
    cut P y n = good P n + Nat.choose (mid P y n).length 2 := by
  have H := row_identity hP hy hs hn hN
  have hz : (mid P y n).length.choose 3 = 0 :=
    Nat.choose_eq_zero_of_lt (Nat.lt_succ_of_le (mid_le_two hy hn h3))
  simpa only [hz, mul_zero, add_zero] using H

theorem sweep (P N : ℕ) (D : Finset ℕ) (Y W : ℕ → ℕ)
    (hP : 1 < P) (hN : N < P ^ 2)
    (hD : ∀ i ∈ D, i < N) (hy : ∀ i ∈ D, Y i < P)
    (hs : ∀ i ∈ D, P < (Y i + 1) ^ 2) :
    (∑ i ∈ D, W i * cut P (Y i) (N - i)) +
        2 * (∑ i ∈ D, W i * Nat.choose (mid P (Y i) (N - i)).length 3) =
      (∑ i ∈ D, W i * good P (N - i)) +
        ∑ i ∈ D, W i * Nat.choose (mid P (Y i) (N - i)).length 2 := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl ?_
  intro i hi
  have hr := row_identity hP (hy i hi) (hs i hi) (Nat.sub_pos_of_lt (hD i hi))
    (lt_of_le_of_lt (Nat.sub_le N i) hN)
  rw [mul_left_comm 2 (W i), ← mul_add, hr, mul_add]

theorem bad_sweep (P N : ℕ) (D : Finset ℕ) (Y W : ℕ → ℕ)
    (hP : 1 < P) (hN : N < P ^ 2) (hb : BadFamily P N)
    (hD : ∀ i ∈ D, Index P i) (hy : ∀ i ∈ D, Y i < P)
    (hs : ∀ i ∈ D, P < (Y i + 1) ^ 2) :
    (∑ i ∈ D, W i * cut P (Y i) (N - i)) +
        2 * (∑ i ∈ D, W i * Nat.choose (mid P (Y i) (N - i)).length 3) =
      ∑ i ∈ D, W i * Nat.choose (mid P (Y i) (N - i)).length 2 := by
  have hi : ∀ i ∈ D, i < N := fun i h => lt_of_le_of_lt (hD i h).2.2 hb.1
  have hz : (∑ i ∈ D, W i * good P (N - i)) = 0 := by
    refine Finset.sum_eq_zero ?_
    intro i h
    have hne : good P (N - i) ≠ 1 := fun he =>
      badFamily_no_good_row hb i (mem_idxFin.2 (hD i h))
        ((good_iff (Nat.sub_pos_of_lt (hi i h))).1 he)
    have hg : good P (N - i) = 0 := by
      unfold good at hne ⊢
      by_cases he : topPart P (N - i) = []
      · simp [he]
      · exact (hne (by simp [he])).elim
    rw [hg, mul_zero]
  rw [sweep P N D Y W hP hN hi hy hs, hz, zero_add]

/-- Subtraction of two cutoffs on identical rows cancels the good-row count. -/
theorem two_cuts {P y z n : ℕ} (hP : 1 < P) (hy : y < P) (hz : z < P)
    (hs : P < (y + 1) ^ 2) (ht : P < (z + 1) ^ 2)
    (hn : 0 < n) (hN : n < P ^ 2) :
    cut P y n + 2 * Nat.choose (mid P y n).length 3 + Nat.choose (mid P z n).length 2 =
      cut P z n + 2 * Nat.choose (mid P z n).length 3 + Nat.choose (mid P y n).length 2 := by
  rw [row_identity hP hy hs hn hN, row_identity hP hz ht hn hN, add_right_comm]

/-- Exact target after taking the cube cutoff, with arbitrary nonnegative weights. -/
theorem pair_gap_iff (P N y : ℕ) (D : Finset ℕ) (W : ℕ → ℕ)
    (hP : 1 < P) (hN : N < P ^ 2) (hD : ∀ i ∈ D, i < N)
    (hy : y < P) (hs : P < (y + 1) ^ 2) (h3 : N < (y + 1) ^ 3) :
    (∑ i ∈ D, W i * Nat.choose (mid P y (N - i)).length 2) <
      (∑ i ∈ D, W i * cut P y (N - i)) ↔
      0 < ∑ i ∈ D, W i * good P (N - i) := by
  have he : (∑ i ∈ D, W i * cut P y (N - i)) =
      (∑ i ∈ D, W i * good P (N - i)) +
        ∑ i ∈ D, W i * Nat.choose (mid P y (N - i)).length 2 := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl ?_
    intro i hi
    rw [pair_only hP hy hs (Nat.sub_pos_of_lt (hD i hi))
      (lt_of_le_of_lt (Nat.sub_le N i) hN) (lt_of_le_of_lt (Nat.sub_le N i) h3), mul_add]
  rw [he]
  omega

#print axioms two_cuts
#print axioms pair_gap_iff
#print axioms good_iff
#print axioms row_identity
#print axioms pair_only
#print axioms sweep
#print axioms bad_sweep
end WilliamsonMurII.M23Sweep
