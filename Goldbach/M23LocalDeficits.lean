import Goldbach.M23Incidence

set_option autoImplicit false
namespace WilliamsonMurII

/-- Every shared odd divisor is bounded by the actual row gap. -/
theorem shared_odd_gap {P N i j t : ℕ}
    (hN : P < N) (hi : Index P i) (hj : Index P j) (hne : i ≠ j)
    (ht : t % 2 = 1) (hdi : t ∣ N - i) (hdj : t ∣ N - j) :
    2 * t ≤ max i j - min i j := by
  have hoi : i % 2 = 1 := hi.1.eq_two_or_odd.resolve_left (by have := hi.2.1; omega)
  have hoj : j % 2 = 1 := hj.1.eq_two_or_odd.resolve_left (by have := hj.2.1; omega)
  have hg : 0 < max i j - min i j := by omega
  have he : (max i j - min i j) % 2 = 0 := by omega
  obtain ⟨k, hk⟩ := dvd_difference N i j t
    (le_trans hi.2.2 (le_of_lt hN)) (le_trans hj.2.2 (le_of_lt hN)) hdi hdj
  have hk0 : k ≠ 0 := by
    intro h
    rw [h, mul_zero] at hk
    omega
  have hk1 : k ≠ 1 := by
    intro h
    rw [h, mul_one] at hk
    omega
  have hm : t * 2 ≤ t * k := Nat.mul_le_mul_left t (by omega)
  rw [mul_comm t 2] at hm
  omega

/-- A central deficient row has a sharper cap than the global one. -/
theorem deficient_local_power_cap {P N i r a : ℕ}
    (hb : BadFamily P N) (hi : Deficient P N i)
    (hr : Nat.Prime r) (ha : 0 < a) (hd : r ^ a ∣ N - i) :
    2 * r ^ a ≤ max (i - 3) (P - i) := by
  obtain ⟨j,hj,hji,hdj⟩ := shared_power hi hr ha hd
  have hoi : i % 2 = 1 := hi.1.1.eq_two_or_odd.resolve_left (by have := hi.1.2.1; omega)
  obtain ⟨_,_,ht,_⟩ := WilliamsonResidual.switch_pair hb.2.1 hoi
    (lt_of_le_of_lt hi.1.2.2 hb.1) hd
  have hg := shared_odd_gap hb.1 hi.1 hj (Ne.symm hji) ht hd hdj
  have hiP := hi.1.2.2
  have hi3 := hi.1.2.1
  have hjP := hj.2.2
  have hj3 := hj.2.1
  omega

/-- Coprime, mutually large powers require distinct far neighbours. -/
theorem deficient_far_neighbor_budget {P N i T : ℕ} (Q : Finset ℕ)
    (hb : BadFamily P N) (hi : Deficient P N i)
    (hpow : ∀ t ∈ Q, ∃ r a : ℕ, Nat.Prime r ∧ 0 < a ∧ r^a = t)
    (hd : ∀ t ∈ Q, t ∣ N-i) (hmin : ∀ t ∈ Q, T ≤ t)
    (hc : ∀ t ∈ Q, ∀ u ∈ Q, t ≠ u → Nat.Coprime t u)
    (hbig : ∀ t ∈ Q, ∀ u ∈ Q, t ≠ u → P-3 < 2*(t*u)) :
    Q.card ≤ ((idxFin P).filter (fun j => 2*T ≤ max i j - min i j)).card := by
  classical
  have hw : ∀ t : ℕ, ∃ j : ℕ, t ∈ Q → Index P j ∧ j ≠ i ∧ t ∣ N-j := by
    intro t
    by_cases ht : t ∈ Q
    · obtain ⟨r,a,hr,ha,he⟩ := hpow t ht
      have hd' : r^a ∣ N-i := by rw [he]; exact hd t ht
      obtain ⟨j,hj,hji,hjdiv⟩ := shared_power hi hr ha hd'
      rw [he] at hjdiv
      exact ⟨j,fun _ => ⟨hj,hji,hjdiv⟩⟩
    · exact ⟨0,fun h => (ht h).elim⟩
  choose j hj using hw
  have hoi : i % 2 = 1 := hi.1.1.eq_two_or_odd.resolve_left (by have := hi.1.2.1; omega)
  have hiN : i < N := lt_of_le_of_lt hi.1.2.2 hb.1
  refine Finset.card_le_card_of_injOn j ?_ ?_
  · intro t ht
    change t ∈ Q at ht
    change j t ∈ (idxFin P).filter (fun j => 2*T ≤ max i j - min i j)
    obtain ⟨hjt,hne,hjdiv⟩ := hj t ht
    obtain ⟨_,_,hot,_⟩ := WilliamsonResidual.switch_pair hb.2.1 hoi hiN (hd t ht)
    exact Finset.mem_filter.2 ⟨mem_idxFin.2 hjt,
      (Nat.mul_le_mul_left 2 (hmin t ht)).trans (shared_odd_gap hb.1 hi.1 hjt (Ne.symm hne) hot (hd t ht) hjdiv)⟩
  · intro t ht u hu he
    change t ∈ Q at ht
    change u ∈ Q at hu
    by_contra hne
    obtain ⟨hjt,hjit,hjdt⟩ := hj t ht
    have hjdu : u ∣ N-j t := by rw [he]; exact (hj u hu).2.2
    have hdt : t*u ∣ N-i := (hc t ht u hu hne).mul_dvd_of_dvd_of_dvd (hd t ht) (hd u hu)
    have hdj : t*u ∣ N-j t := (hc t ht u hu hne).mul_dvd_of_dvd_of_dvd hjdt hjdu
    obtain ⟨_,_,hot,_⟩ := WilliamsonResidual.switch_pair hb.2.1 hoi hiN hdt
    have hh := shared_odd_bound hb.1 hi.1 hjt (Ne.symm hjit) hot hdt hdj
    exact (not_lt_of_ge hh) (hbig t ht u hu hne)

#print axioms shared_odd_gap
#print axioms deficient_local_power_cap
#print axioms deficient_far_neighbor_budget
end WilliamsonMurII
