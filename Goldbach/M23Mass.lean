import Goldbach.M23Sweep

set_option autoImplicit false
namespace WilliamsonMurII.M23Sweep

private theorem mid_pred_nil (P n : ℕ) : mid P (P-1) n = [] := by
  cases e : mid P (P-1) n with
  | nil => rfl
  | cons q l =>
    have h : q ∈ mid P (P-1) n := by rw [e]; simp
    have hq : P-1 < q ∧ q < P := by
      simpa only [decide_eq_true_eq] using (List.mem_filter.mp h).2
    omega

theorem bad_low_full {P N : ℕ} (hP : 0 < P) (hb : BadFamily P N)
    {i : ℕ} (hi : Index P i) : low (P-1) (N-i) = N-i := by
  have hn : 0 < N-i := by have := hi.2.2; have := hb.1; omega
  have ht : topPart P (N-i) = [] := by
    by_contra he
    have hg : good P (N-i) = 1 := by simp [good, he]
    exact badFamily_no_good_row hb i (mem_idxFin.2 hi) ((good_iff hn).1 hg)
  have hs := split_row (P := P) (y := P-1) (n := N-i) (by omega) hn
  simpa [mid_pred_nil, ht] using hs

/-- A single product bound suffices, with no capped moment assumptions. -/
theorem not_bad_of_integer_mass {P N : ℕ} (D : Finset ℕ) (hP : 0 < P)
    (hD : ∀ i ∈ D, Index P i)
    (hupper : (∏ i ∈ D, low (P-1) (N-i)) < (N-P)^D.card) :
    ¬ BadFamily P N := by
  intro hb
  have h : (N-P)^D.card ≤ ∏ i ∈ D, low (P-1) (N-i) := by
    calc
      (N-P)^D.card = ∏ _i ∈ D, (N-P) := by simp
      _ ≤ ∏ i ∈ D, low (P-1) (N-i) := by
        apply Finset.prod_le_prod'
        intro i hi
        rw [bad_low_full hP hb (hD i hi)]
        have hp := (hD i hi).2.2
        omega
  exact (not_lt_of_ge h) hupper

#print axioms bad_low_full
#print axioms not_bad_of_integer_mass
end WilliamsonMurII.M23Sweep
