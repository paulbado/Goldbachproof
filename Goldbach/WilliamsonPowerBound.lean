import Goldbach.WilliamsonFirstHeight
import Goldbach.WilliamsonParityRows
import Goldbach.WilliamsonTopRows

/-! # Count higher prime powers without a logarithmic loss

For odd q and a ≥ 2, write y = q^(a/2), with integer division. Encode q^a
by y−1 for a even and y−2 for a odd. These codes have opposite parities.
Their range gives a single square-root error in the parity relations. -/

namespace WilliamsonMurII
open Finset

def decodeHigherPower (m : ℕ) : ℕ :=
  if m % 2 = 0 then (m + 1) ^ 2 else (m + 2) ^ 2 * (m + 2).minFac

theorem higherPower_mem {r a N : ℕ} (hr : Nat.Prime r) (hr3 : 3 ≤ r)
    (ha : 2 ≤ a) (hsize : r ^ a ≤ N) :
    r ^ a ∈ (range N.sqrt).image decodeHigherPower := by
  let b := a / 2
  let y := r ^ b
  have hb : 1 ≤ b := by unfold b; omega
  have hy : 3 ≤ y := by
    have h := Nat.pow_le_pow_right hr.pos hb
    rw [pow_one] at h
    exact le_trans hr3 h
  have hyodd : y % 2 = 1 := by
    have ho : Odd r := Nat.odd_iff.2 (by rcases hr.eq_two_or_odd with h | h <;> omega)
    exact Nat.odd_iff.1 (show Odd y from ho.pow)
  have hysq : y ^ 2 = r ^ (b * 2) := (pow_mul r b 2).symm
  have hyle : y ≤ N.sqrt := by
    rw [Nat.le_sqrt', hysq]
    exact le_trans (Nat.pow_le_pow_right hr.pos (by unfold b; omega)) hsize
  rcases (show a = b * 2 ∨ a = b * 2 + 1 by unfold b; omega) with he | he
  · refine mem_image.2 ⟨y - 1, mem_range.2 (by omega), ?_⟩
    rw [decodeHigherPower, if_pos (by omega : (y - 1) % 2 = 0),
      show y - 1 + 1 = y by omega, hysq, ← he]
  · have hp := Nat.minFac_prime (show y ≠ 1 by omega)
    have hd : y.minFac ∣ r := hp.dvd_of_dvd_pow (show y.minFac ∣ r ^ b from Nat.minFac_dvd y)
    have hmin := (Nat.prime_dvd_prime_iff_eq hp hr).1 hd
    refine mem_image.2 ⟨y - 2, mem_range.2 (by omega), ?_⟩
    rw [decodeHigherPower, if_neg (by omega : (y - 2) % 2 ≠ 0),
      show y - 2 + 2 = y by omega, hmin, hysq, ← pow_succ, ← he]

/-- Count the labels of any selected set of rows by the present primes and
the square-root error for the higher powers. -/
theorem powerLabels_bound {P N : ℕ} (hb : BadFamily P N)
    (J : Finset ℕ) (hJ : ∀ i ∈ J, Index P i) :
    #(powerLabels N J) ≤ #(supSet P \ absentSet P N) + N.sqrt := by
  classical
  have hsub : powerLabels N J ⊆
      (supSet P \ absentSet P N) ∪ (range N.sqrt).image decodeHigherPower := by
    intro t ht
    obtain ⟨htN, ⟨r, a, hr, ha, hpow⟩, i, hi, hd⟩ := mem_filter.1 ht
    have hle := mem_range.1 htN
    subst t
    have hd' := dvd_trans (dvd_pow_self r ha.ne') hd
    have hrP := (hb.2.2 i (hJ i hi)).2 r hr hd'
    have hr3 : 3 ≤ r := by
      have ho := compl_odd hb (hJ i hi)
      rcases hr.eq_two_or_odd with he | he
      · rw [he] at hd'
        omega
      · have := hr.two_le
        omega
    by_cases h : a = 1
    · rw [h, pow_one]
      refine mem_union.2 (Or.inl (mem_sdiff.2 ⟨?_, ?_⟩))
      · exact mem_filter.2 ⟨mem_range.2 hrP, hr, hr3⟩
      · intro habs
        exact (mem_filter.1 habs).2 i (mem_idxSet.2 (hJ i hi)) hd'
    · exact mem_union.2 (Or.inr (higherPower_mem hr hr3 (by omega) (by omega)))
  have h1 := card_le_card hsub
  have h2 := card_union_le (supSet P \ absentSet P N) ((range N.sqrt).image decodeHigherPower)
  have h3 : #((range N.sqrt).image decodeHigherPower) ≤ N.sqrt := by
    exact le_trans card_image_le (le_of_eq (card_range _))
  omega

/-- A fully explicit count using only the computable upper-half absences. -/
theorem parity_count_of_topMissing {P N : ℕ} (hP : Nat.Prime P) (h3 : 3 ≤ P)
    (hb : BadFamily P N) (hsize : P + 2 ≤ N) :
    2 ^ (1 + #(topMissing P N) - N.sqrt) ≤
      #(parityRelations N (powerLabels N (idxSet P)) (idxSet P)) := by
  have hsub : topMissing P N ⊆ absentSet P N :=
    fun _ hr => ((mem_topMissing_iff hb.2.1 hsize).1 hr).1
  have hcard := card_le_card hsub
  have hi := card_idxSet hP h3
  have ha : absentSet P N ⊆ supSet P := filter_subset _ _
  have habs := card_le_card ha
  have hbound := powerLabels_bound hb (idxSet P) (fun _ hi => mem_idxSet.1 hi)
  rw [card_sdiff_of_subset ha] at hbound
  refine le_trans ?_ (parity_count_lower N (powerLabels N (idxSet P)) (idxSet P))
  exact Nat.pow_le_pow_right (by decide) (by omega)

#print axioms higherPower_mem
#print axioms powerLabels_bound
#print axioms parity_count_of_topMissing

end WilliamsonMurII
