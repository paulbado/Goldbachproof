import Goldbach.M23LocalDeficits
import Goldbach.M23Sweep

set_option autoImplicit false
namespace WilliamsonMurII
open M23Sweep

def localRadius (P i : ℕ) : ℕ := max 2 (max (i-3) (P-i))

/-- A row-dependent low-part cut forcing two distinct high primes. -/
theorem deficient_local_cut_pair {P N i y : ℕ}
    (hb : BadFamily P N) (hi : Deficient P N i)
    (hy : y < P) (hY : P-3 < 2*(y+1)^2)
    (hcut : low y (N-i) * localRadius P i < 2*(N-i)) :
    ∃ q r, Nat.Prime q ∧ Nat.Prime r ∧ y<q ∧ y<r ∧ q≠r ∧ q∣N-i ∧ r∣N-i := by
  have hn : 0 < N-i := Nat.sub_pos_of_lt (lt_of_le_of_lt hi.1.2.2 hb.1)
  have ht : topPart P (N-i) = [] := by
    by_contra h
    have hgood : good P (N-i) = 1 := by simp [good,h]
    exact badFamily_no_good_row hb i (mem_idxFin.2 hi.1) ((good_iff hn).1 hgood)
  have hrow : low y (N-i) * (mid P y (N-i)).prod = N-i := by
    simpa [ht] using split_row hy hn
  have hlarge : localRadius P i < 2 * (mid P y (N-i)).prod := by
    by_contra h
    have hm := Nat.mul_le_mul_left (low y (N-i)) (le_of_not_gt h)
    have he : low y (N-i) * (2 * (mid P y (N-i)).prod) = 2*(N-i) := by
      calc
        _ = 2*(low y (N-i) * (mid P y (N-i)).prod) := by ring
        _ = _ := by rw [hrow]
    rw [he] at hm
    exact (not_lt_of_ge hm) hcut
  have hmember : ∀ q ∈ mid P y (N-i), Nat.Prime q ∧ y < q ∧ q ∣ N-i := by
    intro q hq
    have hq' := List.mem_filter.mp hq
    have hh : y < q ∧ q < P := by
      simpa only [decide_eq_true_eq] using hq'.2
    exact ⟨Nat.prime_of_mem_primeFactorsList hq'.1, hh.1, Nat.dvd_of_mem_primeFactorsList hq'.1⟩
  cases e : mid P y (N-i) with
  | nil =>
    exfalso
    simp only [e, List.prod_nil, mul_one] at hlarge
    exact (not_lt_of_ge (le_max_left 2 _)) hlarge
  | cons q qs =>
    obtain ⟨hq,hqy,hqd⟩ := hmember q (by rw [e]; simp)
    cases qs with
    | nil =>
      exfalso
      have hc : 2*q ≤ max (i-3) (P-i) := by
        simpa only [pow_one] using deficient_local_power_cap (r := q) (a := 1) hb hi hq (by decide : 0<1) (by simpa using hqd)
      simp only [e,List.prod_cons,List.prod_nil,mul_one] at hlarge
      exact (not_lt_of_ge (hc.trans (le_max_right 2 _))) hlarge
    | cons r rs =>
      obtain ⟨hr,hry,hrd⟩ := hmember r (by rw [e]; simp)
      have hne : q ≠ r := by
        intro heq
        have hd : q^2 ∣ N-i := by
          refine ⟨low y (N-i) * rs.prod, ?_⟩
          calc
            N-i = low y (N-i) * (mid P y (N-i)).prod := hrow.symm
            _ = q^2 * (low y (N-i) * rs.prod) := by
              rw [e, ← heq]
              simp only [List.prod_cons]
              ring
        have hc := deficient_prime_power_bound hb hi hq (by decide : 0<2) hd
        have hsq := Nat.pow_le_pow_left (by omega : y+1≤q) 2
        exact (not_lt_of_ge ((Nat.mul_le_mul_left 2 hsq).trans hc)) hY
      exact ⟨q,r,hq,hr,hqy,hry,hne,hqd,hrd⟩

theorem deficient_cut_wedge {P N i y : ℕ}
    (hb : BadFamily P N) (hi : Deficient P N i)
    (hy : y<P) (hY : P-3<2*(y+1)^2)
    (hc : low y (N-i) * localRadius P i < 2*(N-i)) :
    ∃ q r j k, Nat.Prime q ∧ Nat.Prime r ∧ y<q ∧ y<r ∧ q≠r ∧
      q∣N-i ∧ r∣N-i ∧ Index P j ∧ Index P k ∧ j≠i ∧ k≠i ∧ j≠k ∧
      q∣N-j ∧ r∣N-k := by
  obtain ⟨q,r,hq,hr,hqy,hry,hne,hqi,hri⟩ := deficient_local_cut_pair hb hi hy hY hc
  obtain ⟨j,hj,hji,hqj⟩ := shared_power (r := q) (a := 1) hi hq (by decide : 0<1) (by simpa using hqi)
  obtain ⟨k,hk,hki,hrk⟩ := shared_power (r := r) (a := 1) hi hr (by decide : 0<1) (by simpa using hri)
  have hqj' : q∣N-j := by simpa using hqj
  have hrk' : r∣N-k := by simpa using hrk
  have hjk : j≠k := by
    intro heq
    have hcop : Nat.Coprime q r := (Nat.coprime_primes hq hr).2 hne
    have hdi := hcop.mul_dvd_of_dvd_of_dvd hqi hri
    have hrj : r∣N-j := by rw [heq]; exact hrk'
    have hdj := hcop.mul_dvd_of_dvd_of_dvd hqj' hrj
    have hoi : i%2=1 := hi.1.1.eq_two_or_odd.resolve_left (by have := hi.1.2.1; omega)
    obtain ⟨_,_,ho,_⟩ := WilliamsonResidual.switch_pair hb.2.1 hoi
      (lt_of_le_of_lt hi.1.2.2 hb.1) hdi
    have hcap := shared_odd_bound hb.1 hi.1 hj (Ne.symm hji) ho hdi hdj
    have hmul : (y+1)^2 ≤ q*r := by
      rw [pow_two]
      exact Nat.mul_le_mul (by omega) (by omega)
    exact (not_lt_of_ge ((Nat.mul_le_mul_left 2 hmul).trans hcap)) hY
  exact ⟨q,r,j,k,hq,hr,hqy,hry,hne,hqi,hri,hj,hk,hji,hki,hjk,hqj',hrk'⟩

/-- The number of rows with a singleton owner from a finite modulus set
is bounded by the number of moduli, even without a bad family. -/
theorem singleton_owner_card (C D Q : Finset ℕ) (N : ℕ) (hD : D ⊆ C)
    (h : ∀ i ∈ D, ∃ t ∈ Q, t ∣ N-i ∧ ∀ j ∈ C, j ≠ i → ¬ t ∣ N-j) :
    D.card ≤ Q.card := by
  classical
  have hw : ∀ i : ℕ, ∃ t : ℕ, i ∈ D →
      t ∈ Q ∧ t ∣ N-i ∧ ∀ j ∈ C, j ≠ i → ¬ t ∣ N-j := by
    intro i
    by_cases hi : i ∈ D
    · obtain ⟨t,ht,hdiv,huniq⟩ := h i hi
      exact ⟨t, fun _ => ⟨ht,hdiv,huniq⟩⟩
    · exact ⟨0,fun hc => (hi hc).elim⟩
  choose t ht using hw
  refine Finset.card_le_card_of_injOn t ?_ ?_
  · intro i hi
    change i ∈ D at hi
    exact (ht i hi).1
  · intro i hi j hj he
    change i ∈ D at hi
    change j ∈ D at hj
    by_contra hne
    have hd := (ht j hj).2.1
    rw [← he] at hd
    exact (ht i hi).2.2 j (hD hj) (Ne.symm hne) hd

#print axioms deficient_local_cut_pair
#print axioms deficient_cut_wedge
#print axioms singleton_owner_card
end WilliamsonMurII
