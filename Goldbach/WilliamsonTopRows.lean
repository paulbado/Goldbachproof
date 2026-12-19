import Goldbach.WilliamsonFirstHeight

/-! # A computable exact absence count on the upper half

At a prime `r` with `P - 3 < 2*r`, the least odd candidate at least
three in the required class is the only possible row. This test includes
all geometric absences and also rejects odd composite candidates. -/

namespace WilliamsonMurII
open Finset

def topCandidate (N r : ℕ) : ℕ := 3 + (N - 3 - r) % (2 * r)

def topMissing (P N : ℕ) : Finset ℕ :=
  (supSet P).filter fun r =>
    P - 3 < 2 * r ∧ (P < topCandidate N r ∨ ¬ Nat.Prime (topCandidate N r))

/-- The candidate represents an actual odd multiple whenever it is an index. -/
theorem topCandidate_multiple {N r t : ℕ} (hrN : r + 3 ≤ N) (ht : t = topCandidate N r) :
    N - t = r * (2 * ((N - 3 - r) / (2 * r)) + 1) := by
  have h := Nat.mod_add_div (N - 3 - r) (2 * r)
  unfold topCandidate at ht
  rw [mul_add, mul_one, ← mul_assoc, mul_comm r 2]
  omega

/-- Exact congruence test, valid even for composite positive moduli. -/
theorem topCandidate_iff {P N r t : ℕ} (hPN : P < N) (hNe : Even N)
    (hrN : r + 3 ≤ N) (hlarge : P - 3 < 2 * r)
    (ht3 : 3 ≤ t) (htP : t ≤ P) (hto : t % 2 = 1) :
    r ∣ N - t ↔ t = topCandidate N r := by
  constructor
  · rintro ⟨m, hm⟩
    have hmo : m % 2 = 1 := by
      have ho : (N - t) % 2 = 1 := by
        obtain ⟨k, hk⟩ := hNe
        omega
      rw [hm, Nat.mul_mod] at ho
      by_contra h
      have hz : m % 2 = 0 := by omega
      rw [hz, mul_zero, Nat.zero_mod] at ho
      omega
    have hmul : N - t = 2 * r * (m / 2) + r := by
      calc N - t = r * m := hm
        _ = r * (2 * (m / 2) + 1) := congrArg (r * ·) (by omega)
        _ = 2 * r * (m / 2) + r := by ring
    have he : N - 3 - r = (t - 3) + 2 * r * (m / 2) := by omega
    have htlt : t - 3 < 2 * r := by omega
    rw [topCandidate, he, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt htlt]
    omega
  · intro ht
    exact ⟨_, topCandidate_multiple hrN ht⟩

/-- On the upper half the computable count captures all absent primes. -/
theorem mem_topMissing_iff {P N r : ℕ} (hNe : Even N) (hsize : P + 2 ≤ N) :
    r ∈ topMissing P N ↔ r ∈ absentSet P N ∧ P - 3 < 2 * r := by
  constructor
  · intro h
    obtain ⟨hr, hlarge, hbad⟩ := mem_filter.1 h
    have hrP : r < P := mem_range.1 (mem_filter.1 hr).1
    refine ⟨mem_filter.2 ⟨hr, ?_⟩, hlarge⟩
    intro t ht hd
    have hi := mem_idxSet.1 ht
    have he := (topCandidate_iff (by omega : P < N) hNe (by omega : r + 3 ≤ N) hlarge
      hi.2.1 hi.2.2 (idx_odd hi)).1 hd
    rw [he] at hi
    exact hbad.elim (fun hlt => (not_lt_of_ge hi.2.2) hlt) (fun hnp => hnp hi.1)
  · rintro ⟨ha, hlarge⟩
    obtain ⟨hr, hno⟩ := mem_filter.1 ha
    have hrP : r < P := mem_range.1 (mem_filter.1 hr).1
    refine mem_filter.2 ⟨hr, hlarge, ?_⟩
    by_cases hlt : P < topCandidate N r
    · exact Or.inl hlt
    · refine Or.inr (fun hp => ?_)
      have hi : Index P (topCandidate N r) :=
        ⟨hp, by unfold topCandidate; omega, by omega⟩
      exact hno _ (mem_idxSet.2 hi)
        ⟨_, topCandidate_multiple (by omega : r + 3 ≤ N) rfl⟩

theorem geomAbs_subset_topMissing {P N : ℕ} (h5 : 5 ≤ P)
    (hb : BadFamily P N) (hsize : P + 2 ≤ N) :
    geomAbsSet P N ⊆ topMissing P N := by
  classical
  intro r hr
  have ha := geomAbs_subset_absent h5 hb hr
  have hlarge : P < 2 * r := (mem_filter.1 hr).2.2.1
  exact (mem_topMissing_iff hb.2.1 hsize).2 ⟨ha, by omega⟩

theorem height_of_topMissing {P N k : ℕ} (hP : Nat.Prime P) (h5 : 5 ≤ P)
    (hb : BadFamily P N) (hsize : P + 2 ≤ N) (hk : k ≤ 1 + #(topMissing P N)) :
    (N - P) ^ k ≤ deficitBudget P k := by
  classical
  have hsub : topMissing P N ⊆ absentSet P N :=
    fun _ hr => ((mem_topMissing_iff hb.2.1 hsize).1 hr).1
  have hc := card_le_card hsub
  have hz := one_add_absent_le_deficient hP (by omega) hb
  obtain ⟨D, hDsub, hDcard⟩ := exists_subset_card_eq (s := defSet P N) (n := k) (by omega)
  have hD : ∀ i ∈ D, Deficient P N i := by
    intro i hi
    have h := hDsub hi
    unfold defSet at h
    exact (mem_filter.1 h).2
  have := deficit_height_bound D hb hD
  rwa [hDcard] at this

#print axioms topCandidate_iff
#print axioms mem_topMissing_iff
#print axioms geomAbs_subset_topMissing
#print axioms height_of_topMissing

end WilliamsonMurII
