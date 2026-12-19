import Goldbach.WilliamsonFirstHeight
import Goldbach.WilliamsonResidual

/-! # Interior composite witnesses below the preceding prime gap

At a first failing rank the previous rank succeeds at every admissible height.
Shifts within the prime gap keep the translated witness inside the index range.
Only the previous prime itself can intervene below the cutoff. -/

namespace WilliamsonMurII

/-- An arbitrary odd index in the range has the same uniqueness property
as a prime index for a divisor exceeding half the length of the range. -/
theorem odd_index_unique {P N p t u : ℕ} (hPN : P < N)
    (hp : p % 2 = 1) (hlarge : P - 3 < 2 * p)
    (ht3 : 3 ≤ t) (htP : t ≤ P) (hto : t % 2 = 1)
    (hu3 : 3 ≤ u) (huP : u ≤ P) (huo : u % 2 = 1)
    (hdt : p ∣ N - t) (hdu : p ∣ N - u) : t = u := by
  exact WilliamsonResidual.large_prime_unique_row hp hlarge htP huP ht3 hu3 hto huo hPN hdt hdu

/-- For each shift in the gap either the owner shifts back to a prime row,
or an interior composite index has a prime divisor at least P in its complement. -/
theorem previous_rank_shift {P p N u h : ℕ} (hf : FirstFailure P)
    (hp : PreviousPrime p P) (hb : BadFamily P N) (hu : Index p u)
    (hdu : p ∣ N - u) (he : Even h) (hgap : p + h ≤ P) :
    Index p (u - h) ∨
      ∃ j r, Index p j ∧ j + h ≤ P ∧ ¬ Nat.Prime (j + h) ∧
        Nat.Prime r ∧ P ≤ r ∧ r ∣ N - (j + h) := by
  have hlarge := previous_prime_large hf.1 hp
  have hbound := (first_failure_previous_conditions hf hp hb).2.1
  have hp3 := hp.1.2.1
  have hpP := hp.2.1
  have hMe : Even (N - h) := by
    obtain ⟨a, ha⟩ := hb.2.1
    obtain ⟨b, hb'⟩ := he
    exact ⟨a - b, by omega⟩
  have hs := hf.2.2 p hp.1.1 hp3 hpP (N - h) (by omega)
  obtain ⟨j, r, m, hj, hr, hpr, heq⟩ :=
    (not_badFamily_iff_rep hp3 (show 2 * p ≤ N - h by omega) hMe).1 hs
  have hj3 := hj.2.1
  have hjp := hj.2.2
  have htP : j + h ≤ P := by omega
  have hd : r ∣ N - (j + h) := ⟨m, by rw [mul_comm r m]; omega⟩
  rcases Nat.lt_or_ge r P with hlt | hge
  · have hrp := hp.2.2 r hr hlt
    have hre : r = p := by omega
    rw [hre] at hd
    have hto : (j + h) % 2 = 1 := by
      have hjo := idx_odd hj
      obtain ⟨b, hb'⟩ := he
      omega
    have heq' := odd_index_unique hb.1 (idx_odd hp.1) hlarge (by omega) htP hto
      hu.2.1 (le_trans hu.2.2 (le_of_lt hpP)) (idx_odd hu) hd hdu
    left
    rwa [show u - h = j by omega]
  · right
    refine ⟨j, r, hj, htP, ?_, hr, hge, hd⟩
    intro ht
    have hidx : Index P (j + h) := ⟨ht, by omega, htP⟩
    exact (not_lt_of_ge hge) ((hb.2.2 _ hidx).2 r hr hd)

private theorem index_three {p i : ℕ} (hi : Index p i) : i = 3 ∨ i % 3 ≠ 0 := by
  by_cases h : i % 3 = 0
  · have hdiv : 3 ∣ i := Nat.dvd_of_mod_eq_zero h
    have he := (Nat.dvd_prime hi.1).1 hdiv
    omega
  · exact Or.inr h

private theorem owner_misses_shift {p u : ℕ} (hu : Index p u) :
    ∃ h : ℕ, 0 < h ∧ h ≤ 6 ∧ Even h ∧ ¬ Index p (u - h) := by
  by_cases h₂ : Index p (u - 2)
  · by_cases h₄ : Index p (u - 4)
    · refine ⟨6, by decide, by decide, by decide, ?_⟩
      intro h₆
      have hu3 := index_three hu
      have h₂3 := index_three h₂
      have h₄3 := index_three h₄
      have h₆le := h₆.2.1
      omega
    · exact ⟨4, by decide, by decide, by decide, h₄⟩
  · exact ⟨2, by decide, by decide, by decide, h₂⟩

/-- A gap of at least six forces an interior composite index at distance two,
four or six above a prime, with a large prime factor on the complementary row. -/
theorem interior_witness_of_gap {P p N : ℕ} (hf : FirstFailure P)
    (hp : PreviousPrime p P) (hb : BadFamily P N) (hgap : p + 6 ≤ P) :
    ∃ h j r, 0 < h ∧ h ≤ 6 ∧ Even h ∧ Index p j ∧ j + h ≤ P ∧
      ¬ Nat.Prime (j + h) ∧ Nat.Prime r ∧ P ≤ r ∧ r ∣ N - (j + h) := by
  have hbound := (first_failure_previous_conditions hf hp hb).2.1
  have hp3 := hp.1.2.1
  obtain ⟨u, hu, hdu⟩ := previous_prime_divides hp hb
    (hf.2.2 p hp.1.1 hp.1.2.1 hp.2.1 N (by omega))
  obtain ⟨h, hh, hh6, he, hn⟩ := owner_misses_shift hu
  obtain ⟨j, r, hj, htP, ht, hr, hPr, hd⟩ :=
    (previous_rank_shift hf hp hb hu hdu he (by omega)).resolve_left hn
  exact ⟨h, j, r, hh, hh6, he, hj, htP, ht, hr, hPr, hd⟩

/-- The height N + 2 only introduces the one extra positive index 1.
Compare the two multiples of p directly at that shifted height. -/
theorem previous_rank_shift_back_two {P p N u : ℕ} (hf : FirstFailure P)
    (hp : PreviousPrime p P) (hb : BadFamily P N) (hu : Index p u)
    (hdu : p ∣ N - u) :
    Index p (u + 2) ∨
      ∃ t r, 1 ≤ t ∧ t ≤ P ∧ ¬ Nat.Prime t ∧
        Nat.Prime r ∧ P ≤ r ∧ r ∣ N - t ∧ Index p (t + 2) := by
  have hbound := (first_failure_previous_conditions hf hp hb).2.1
  have hp3 := hp.1.2.1
  have hpP := hp.2.1
  have hu3 := hu.2.1
  have hup := hu.2.2
  have hMe : Even (N + 2) := by
    obtain ⟨a, ha⟩ := hb.2.1
    exact ⟨a + 1, by omega⟩
  have hs := hf.2.2 p hp.1.1 hp3 hpP (N + 2) (by omega)
  obtain ⟨j, r, m, hj, hr, hpr, heq⟩ :=
    (not_badFamily_iff_rep hp3 (show 2 * p ≤ N + 2 by omega) hMe).1 hs
  have hj3 := hj.2.1
  have hjp := hj.2.2
  have hjo := idx_odd hj
  have hd : r ∣ N + 2 - j := ⟨m, by rw [mul_comm r m]; omega⟩
  rcases Nat.lt_or_ge r P with hlt | hge
  · have hrp := hp.2.2 r hr hlt
    have hre : r = p := by omega
    rw [hre] at hd
    have hd' : p ∣ N + 2 - (u + 2) := by rwa [show N + 2 - (u + 2) = N - u by omega]
    have huo := idx_odd hu
    have heq' : j = u + 2 := odd_index_unique (P := p + 2) (N := N + 2) (by omega)
      (idx_odd hp.1) (by omega) hj3 (by omega) hjo (by omega) (by omega) (by omega) hd hd'
    left
    rwa [← heq']
  · right
    have hd' : r ∣ N - (j - 2) := by rwa [show N - (j - 2) = N + 2 - j by omega]
    refine ⟨j - 2, r, by omega, by omega, ?_, hr, hge, hd', ?_⟩
    · intro ht
      have ht2 := ht.two_le
      have hidx : Index P (j - 2) := ⟨ht, by omega, by omega⟩
      exact (not_lt_of_ge hge) ((hb.2.2 _ hidx).2 r hr hd')
    · rwa [show j - 2 + 2 = j by omega]

/-- At heights N ± 2, failure to expose a nonprime positive index at most P
would force three prime neighbours u−2, u, u+2, hence u = 5. -/
theorem previous_rank_two_shifts {P p N u : ℕ} (hf : FirstFailure P)
    (hp : PreviousPrime p P) (hb : BadFamily P N) (hu : Index p u)
    (hdu : p ∣ N - u) :
    u = 5 ∨ ∃ t r, 1 ≤ t ∧ t ≤ P ∧ ¬ Nat.Prime t ∧ Nat.Prime r ∧ P ≤ r ∧
      r ∣ N - t ∧ (Index p (t - 2) ∨ Index p (t + 2)) := by
  have hpo := idx_odd hp.1
  have hp3 := hp.1.2.1
  have hpP := hp.2.1
  have hPo := idx_odd (show Index P P from ⟨hf.1, by omega, le_rfl⟩)
  rcases previous_rank_shift hf hp hb hu hdu (show Even 2 by decide) (by omega) with
    hleft | ⟨j, r, hj, hle, hn, hr, hPr, hd⟩
  · rcases previous_rank_shift_back_two hf hp hb hu hdu with
      hright | ⟨t, r, ht, hle, hn, hr, hPr, hd, hj⟩
    · left
      have hlo := hleft.2.1
      have h₂ := index_three hu
      have hmod := Nat.mod_add_div u 3
      rcases (show u % 3 = 1 ∨ u % 3 = 2 by omega) with h | h
      · have hd : 3 ∣ u + 2 := ⟨u / 3 + 1, by omega⟩
        have := (Nat.dvd_prime hright.1).1 hd
        omega
      · have hd : 3 ∣ u - 2 := ⟨u / 3, by omega⟩
        have := (Nat.dvd_prime hleft.1).1 hd
        omega
    · exact Or.inr ⟨t, r, ht, hle, hn, hr, hPr, hd, Or.inr hj⟩
  · exact Or.inr ⟨j + 2, r, by omega, hle, hn, hr, hPr, hd,
      Or.inl (by simpa using hj)⟩

/-- Uniform conclusion. The only possible index above P is P+2 in the
twin-prime gap with preceding owner 5. The index 1 is allowed. -/
theorem previous_rank_uniform_shift {P p N u : ℕ} (hf : FirstFailure P)
    (hp : PreviousPrime p P) (hb : BadFamily P N) (hu : Index p u)
    (hdu : p ∣ N - u) :
    ∃ t r, 1 ≤ t ∧ ((t ≤ P ∧ ¬ Nat.Prime t) ∨ (u = 5 ∧ P = p + 2 ∧ t = P + 2)) ∧
      Nat.Prime r ∧ P ≤ r ∧ r ∣ N - t ∧
      (Index p (t - 2) ∨ Index p (t + 2) ∨ Index p (t - 4)) := by
  rcases previous_rank_two_shifts hf hp hb hu hdu with
    hu5 | ⟨t, r, ht, hle, hn, hr, hPr, hd, hj⟩
  · have hbound := (first_failure_previous_conditions hf hp hb).2.1
    have hp3 := hp.1.2.1
    have hpP := hp.2.1
    have hpo := idx_odd hp.1
    have hPo := idx_odd (show Index P P from ⟨hf.1, by omega, le_rfl⟩)
    have hup := hu.2.2
    have hMe : Even (N - 4) := by
      obtain ⟨a, ha⟩ := hb.2.1
      exact ⟨a - 2, by omega⟩
    have hs := hf.2.2 p hp.1.1 hp3 hpP (N - 4) (by omega)
    obtain ⟨j, r, m, hj, hr, hpr, heq⟩ :=
      (not_badFamily_iff_rep hp3 (show 2 * p ≤ N - 4 by omega) hMe).1 hs
    have hj3 := hj.2.1
    have hjp := hj.2.2
    have hjo := idx_odd hj
    have hd : r ∣ N - (j + 4) := ⟨m, by rw [mul_comm r m]; omega⟩
    have hPr : P ≤ r := by
      by_contra hlt
      have hrp := hp.2.2 r hr (by omega)
      have hre : r = p := by omega
      rw [hre] at hd
      have heq' : j + 4 = u := odd_index_unique (P := p + 4) (N := N) (by omega)
        hpo (by omega) (by omega) (by omega) (by omega) hu.2.1 (by omega) (idx_odd hu) hd hdu
      omega
    refine ⟨j + 4, r, by omega, ?_, hr, hPr, hd, Or.inr (Or.inr (by simpa using hj))⟩
    rcases Nat.lt_or_ge P (j + 4) with hlt | hle
    · right
      exact ⟨hu5, by omega, by omega⟩
    · left
      refine ⟨hle, fun ht => ?_⟩
      have hidx : Index P (j + 4) := ⟨ht, by omega, hle⟩
      exact (not_lt_of_ge hPr) ((hb.2.2 _ hidx).2 r hr hd)
  · refine ⟨t, r, ht, Or.inl ⟨hle, hn⟩, hr, hPr, hd, ?_⟩
    rcases hj with hj | hj
    · exact Or.inl hj
    · exact Or.inr (Or.inl hj)

#print axioms odd_index_unique
#print axioms previous_rank_shift
#print axioms interior_witness_of_gap
#print axioms previous_rank_shift_back_two
#print axioms previous_rank_two_shifts
#print axioms previous_rank_uniform_shift

end WilliamsonMurII


/-! # The interval adjoining the preceding prime

If `N = j + b * p` with `b` odd, primes sufficiently close to `p` from
below can occur only on a single explicitly determined row. The interval
test also detects missing primes when that row is an odd composite. -/

namespace WilliamsonMurII
open Finset

/-- The division convention for the predecessor includes `j = p` when
    `p ∣ N`. The quotient `b` is odd and at least three. -/
theorem previous_rank_odd_data {P p N : ℕ} (hprc : PreviousRankConditions p P N)
    (hb : BadFamily P N) :
    ∃ b j : ℕ, Index p j ∧ 3 ≤ b ∧ b % 2 = 1 ∧ N = j + b * p := by
  obtain ⟨hp, hsize, j, hj, hmod⟩ := hprc
  have hjp := hj.2.2
  have hjN : j ≤ N := by omega
  have hd : p ∣ N - j := (Nat.modEq_iff_dvd' hjN).1 hmod.symm
  obtain ⟨b, hmul⟩ := hd
  have hodd : (N - j) % 2 = 1 := by
    obtain ⟨k, hk⟩ := hb.2.1
    have := idx_odd hj
    omega
  have hbo : b % 2 = 1 := by
    rw [hmul, Nat.mul_mod] at hodd
    by_contra h
    have hz : b % 2 = 0 := by omega
    rw [hz, mul_zero, Nat.zero_mod] at hodd
    omega
  rw [mul_comm p b] at hmul
  have hb3 : 3 ≤ b := by
    by_contra h
    have he : b = 1 := by omega
    rw [he, one_mul] at hmul
    omega
  exact ⟨b, j, hj, hb3, hbo, by omega⟩

/-- On this interval the only possible odd cofactor is `b`.
    Neither `r` nor the trial row `t` has to be prime. -/
theorem owner_interval {P p N b j s r t : ℕ}
    (hPN : P < N) (hNe : Even N) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : P < 2 * s) (hcut : N - 3 < (b + 2) * s)
    (hsr : s ≤ r) (hrp : r ≤ p) (ht3 : 3 ≤ t) (htP : t ≤ P) (hto : t % 2 = 1) :
    r ∣ N - t ↔ t = j + b * (p - r) := by
  have hframe : N = j + b * (p - r) + b * r := by
    rw [add_assoc, ← mul_add, Nat.sub_add_cancel hrp]
    exact hN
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
    have hle : m ≤ b := by
      by_contra h
      have hbm : b + 2 ≤ m := by omega
      have hbound := Nat.mul_le_mul hbm hsr
      rw [mul_comm m r] at hbound
      omega
    have hge : b ≤ m := by
      by_contra h
      have hmb : m + 2 ≤ b := by omega
      have hbound := Nat.mul_le_mul_right r hmb
      rw [add_mul, mul_comm m r] at hbound
      omega
    have he : m = b := le_antisymm hle hge
    rw [he, mul_comm r b] at hm
    omega
  · intro ht
    refine ⟨b, ?_⟩
    rw [mul_comm r b]
    omega

/-- Exact absence criterion. It checks primality as well as the length
    of the interval, using only the predecessor representation. -/
theorem owner_interval_absent_iff {P p N b j s r : ℕ}
    (hb : BadFamily P N) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : P < 2 * s) (hcut : N - 3 < (b + 2) * s)
    (hsr : s ≤ r) (hrp : r ≤ p) (hr : Nat.Prime r) (hr3 : 3 ≤ r) (hrP : r < P) :
    r ∈ absentSet P N ↔ ¬ Index P (j + b * (p - r)) := by
  have htest : ∀ t, Index P t → (r ∣ N - t ↔ t = j + b * (p - r)) :=
    fun _ ht => owner_interval hb.1 hb.2.1 hN hbo hs hcut hsr hrp
      ht.2.1 ht.2.2 (idx_odd ht)
  constructor
  · intro h hidx
    exact (mem_filter.1 h).2 _ (mem_idxSet.2 hidx) ((htest _ hidx).2 rfl)
  · intro h
    refine mem_filter.2 ⟨mem_filter.2 ⟨mem_range.2 hrP, hr, hr3⟩, ?_⟩
    intro t ht hd
    have hi := mem_idxSet.1 ht
    have he := (htest t hi).1 hd
    rw [he] at hi
    exact h hi

#print axioms previous_rank_odd_data
#print axioms owner_interval
#print axioms owner_interval_absent_iff

end WilliamsonMurII
