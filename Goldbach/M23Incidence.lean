import Goldbach.WilliamsonSmoothRows
import Goldbach.WilliamsonResidual
import Goldbach.WilliamsonMurIIExtensions

set_option autoImplicit false
namespace WilliamsonMurII
open Finset

theorem card_interval_dvd_gaps (D : Finset ℕ) {A B t : ℕ} (ht : 0 < t)
    (hb : ∀ i ∈ D, A ≤ i ∧ i ≤ B)
    (hd : ∀ i ∈ D, ∀ j ∈ D, j ≤ i → t ∣ i-j) :
    D.card ≤ (B-A)/t+1 := by
  classical
  rcases D.eq_empty_or_nonempty with h | h
  · simp [h]
  let m := D.min' h
  have hm : m ∈ D := D.min'_mem h
  let f : ℕ → ℕ := fun i => (i-m)/t
  have hmul : ∀ i ∈ D, f i * t = i-m := by
    intro i hi
    exact Nat.div_mul_cancel (hd i hi m hm (D.min'_le i hi))
  have hc : D.card ≤ (Finset.range ((B-A)/t+1)).card := by
    refine Finset.card_le_card_of_injOn f ?_ ?_
    · intro i hi
      change i ∈ D at hi
      change f i ∈ Finset.range ((B-A)/t+1)
      have hiB := (hb i hi).2
      have hmA := (hb m hm).1
      have hh : f i * t ≤ B-A := by rw [hmul i hi]; omega
      have hdiv := (Nat.le_div_iff_mul_le ht).2 hh
      exact Finset.mem_range.2 (by omega)
    · intro i hi j hj heq
      change i ∈ D at hi
      change j ∈ D at hj
      have hi' := hmul i hi
      have hj' := hmul j hj
      rw [heq] at hi'
      have hmi : m ≤ i := D.min'_le i hi
      have hmj : m ≤ j := D.min'_le j hj
      omega
  simpa using hc

noncomputable def incidenceRows (P N t : ℕ) : Finset ℕ :=
  (idxFin P).filter (fun i => t ∣ N-i)

theorem incidence_card (P N t : ℕ) (hPN : P < N) (ht : 0 < t) :
    (incidenceRows P N t).card ≤ (P-3)/t+1 := by
  classical
  unfold incidenceRows
  refine card_interval_dvd_gaps _ ht (fun i hi => (mem_idxFin.1 (Finset.mem_filter.1 hi).1).2) ?_
  intro i hi j hj hji
  obtain ⟨hi,hdi⟩ := Finset.mem_filter.1 hi
  obtain ⟨hj,hdj⟩ := Finset.mem_filter.1 hj
  have hiP := (mem_idxFin.1 hi).2.2
  have hjP := (mem_idxFin.1 hj).2.2
  have h := Nat.dvd_sub hdj hdi
  have he : (N-j)-(N-i) = i-j := by omega
  rwa [he] at h

theorem incidence_card_odd (P N t : ℕ) (hPN : P < N) (ht : t % 2 = 1) :
    (incidenceRows P N t).card ≤ (P-3)/(2*t)+1 := by
  classical
  unfold incidenceRows
  refine card_interval_dvd_gaps _ (by omega : 0 < 2*t)
    (fun i hi => (mem_idxFin.1 (Finset.mem_filter.1 hi).1).2) ?_
  intro i hi j hj hji
  obtain ⟨hi,hdi⟩ := Finset.mem_filter.1 hi
  obtain ⟨hj,hdj⟩ := Finset.mem_filter.1 hj
  have hiI := mem_idxFin.1 hi
  have hjI := mem_idxFin.1 hj
  have hiP := hiI.2.2
  have hjP := hjI.2.2
  have h := Nat.dvd_sub hdj hdi
  have he : (N-j)-(N-i) = i-j := by omega
  rw [he] at h
  have hoi : i % 2 = 1 := hiI.1.eq_two_or_odd.resolve_left (by have := hiI.2.1; omega)
  have hoj : j % 2 = 1 := hjI.1.eq_two_or_odd.resolve_left (by have := hjI.2.1; omega)
  have h2 : 2 ∣ i-j := by omega
  have hcop : Nat.Coprime 2 t := by
    rw [Nat.coprime_two_left]; exact Nat.odd_iff.mpr ht
  exact hcop.mul_dvd_of_dvd_of_dvd h2 h

theorem incidence_even_empty (P N t : ℕ) (hPN : P < N)
    (hE : Even N) (ht : t % 2 = 0) : incidenceRows P N t = ∅ := by
  classical
  ext i
  simp only [incidenceRows, Finset.mem_filter, Finset.notMem_empty, iff_false]
  intro hi
  have hiI := mem_idxFin.1 hi.1
  have hoi : i % 2 = 1 := hiI.1.eq_two_or_odd.resolve_left (by have := hiI.2.1; omega)
  obtain ⟨_,_,ho,_⟩ := WilliamsonResidual.switch_pair hE hoi (lt_of_le_of_lt hiI.2.2 hPN) hi.2
  omega

theorem high_repeated_rows_bound {P N : ℕ} (D : Finset ℕ) (hPN : P < N) (hE : Even N)
    (hD : ∀ i ∈ D, Index P i)
    (hEx : ∀ i ∈ D, ∃ q e : ℕ, Nat.Prime q ∧ 2 ≤ e ∧ P-3 < 2*q^e ∧ q^e ∣ N-i) :
    D.card ≤ ((Finset.range (Nat.sqrt N+1)).filter Nat.Prime).card := by
  classical
  have hw : ∀ i : ℕ, ∃ q e : ℕ, i ∈ D → Nat.Prime q ∧ 2 ≤ e ∧ P-3 < 2*q^e ∧ q^e ∣ N-i := by
    intro i
    by_cases hi : i ∈ D
    · obtain ⟨q,e,h⟩ := hEx i hi
      exact ⟨q,e,fun _ => h⟩
    · exact ⟨0,0,fun h => (hi h).elim⟩
  choose q e hq using hw
  have ho : ∀ i ∈ D, i % 2 = 1 := by
    intro i hi
    exact (hD i hi).1.eq_two_or_odd.resolve_left (by have := (hD i hi).2.1; omega)
  have hlt : ∀ i ∈ D, i < N := fun i hi => lt_of_le_of_lt (hD i hi).2.2 hPN
  refine Finset.card_le_card_of_injOn q ?_ ?_
  · intro i hi
    change i ∈ D at hi
    change q i ∈ (Finset.range (Nat.sqrt N+1)).filter Nat.Prime
    obtain ⟨hpr,he,_,hd⟩ := hq i hi
    have hd2 : q i ^ 2 ∣ N-i := (Nat.pow_dvd_pow _ he).trans hd
    have hs : q i ≤ Nat.sqrt N := Nat.le_sqrt'.2 ((Nat.le_of_dvd (Nat.sub_pos_of_lt (hlt i hi)) hd2).trans (Nat.sub_le N i))
    exact Finset.mem_filter.2 ⟨Finset.mem_range.2 (by omega),hpr⟩
  · intro i hi j hj heq
    change i ∈ D at hi
    change j ∈ D at hj
    obtain ⟨_,_,hil,hid⟩ := hq i hi
    obtain ⟨_,_,hjl,hjd⟩ := hq j hj
    have hiI := hD i hi
    have hjI := hD j hj
    by_cases hle : e i ≤ e j
    · have hd' : q i ^ e i ∣ N-j := by
        rw [heq]
        exact (Nat.pow_dvd_pow _ hle).trans hjd
      obtain ⟨_,_,hodd,_⟩ := WilliamsonResidual.switch_pair hE (ho i hi) (hlt i hi) hid
      exact WilliamsonResidual.large_prime_unique_row hodd hil hiI.2.2 hjI.2.2 hiI.2.1 hjI.2.1 (ho i hi) (ho j hj) hPN hid hd'
    · have hd' : q j ^ e j ∣ N-i := by
        rw [← heq]
        exact (Nat.pow_dvd_pow _ (by omega : e j ≤ e i)).trans hid
      obtain ⟨_,_,hodd,_⟩ := WilliamsonResidual.switch_pair hE (ho j hj) (hlt j hj) hjd
      exact WilliamsonResidual.large_prime_unique_row hodd hjl hiI.2.2 hjI.2.2 hiI.2.1 hjI.2.1 (ho i hi) (ho j hj) hPN hd' hjd

/-- Distinct private rows have distinct prime bases, and a large base must hit a row. -/
theorem private_band_budget {P N Q : ℕ} (D : Finset ℕ) (hb : BadFamily P N)
    (hD : ∀ i ∈ D, Index P i) (hp : ∀ i ∈ D, Private P N i) :
    D.card ≤ ((Finset.range P).filter (fun q =>
      Nat.Prime q ∧ (q < Q ∨ (incidenceRows P N q).Nonempty))).card := by
  classical
  have hw : ∀ i : ℕ, ∃ q e : ℕ, i ∈ D →
      Nat.Prime q ∧ 0 < e ∧ q ^ e ∣ N-i ∧
      ∀ j : ℕ, Index P j → j ≠ i → ¬ q ^ e ∣ N-j := by
    intro i
    by_cases hi : i ∈ D
    · obtain ⟨q,e,h⟩ := hp i hi
      exact ⟨q,e,fun _ => h⟩
    · exact ⟨0,0,fun h => (hi h).elim⟩
  choose q e hq using hw
  refine Finset.card_le_card_of_injOn q ?_ ?_
  · intro i hi
    change i ∈ D at hi
    obtain ⟨hpr,he,hd,_⟩ := hq i hi
    have hqi : q i ∣ N-i := by
      have h1 : q i ^ 1 ∣ q i ^ e i := Nat.pow_dvd_pow _ (by omega)
      simpa using h1.trans hd
    have hlt := (hb.2.2 i (hD i hi)).2 (q i) hpr hqi
    apply Finset.mem_filter.2
    refine ⟨Finset.mem_range.2 hlt,hpr,?_⟩
    exact Or.inr ⟨i,Finset.mem_filter.2 ⟨mem_idxFin.2 (hD i hi),hqi⟩⟩
  · intro i hi j hj heq
    change i ∈ D at hi
    change j ∈ D at hj
    obtain ⟨_,_,hdi,hpi⟩ := hq i hi
    obtain ⟨_,_,hdj,hpj⟩ := hq j hj
    rw [← heq] at hdj hpj
    exact private_prime_unique (hD i hi) (hD j hj) hdi hdj hpi hpj

#print axioms private_band_budget

#print axioms card_interval_dvd_gaps
#print axioms incidence_card
#print axioms incidence_card_odd
#print axioms incidence_even_empty
#print axioms high_repeated_rows_bound
end WilliamsonMurII
