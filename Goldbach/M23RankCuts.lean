import Goldbach.WilliamsonMurIIExtensions

/-! Every smaller prime rank must have an eligible witness under FirstFailure.
This result is restricted to the minimal-rank bridge, not arbitrary WallIIAt. -/
set_option autoImplicit false
namespace WilliamsonMurII

theorem firstFailure_rank_cut {P N s : ℕ} (hf : FirstFailure P)
    (hb : BadFamily P N) (hN : 6 ≤ N) (hs : Nat.Prime s)
    (hs3 : 3 ≤ s) (hsP : s < P) :
    ∃ i q : ℕ, Index s i ∧ Nat.Prime q ∧ s ≤ q ∧ q < P ∧ q ∣ N-i := by
  classical
  by_contra hn
  apply hf.2.2 s hs hs3 hsP N hN
  refine ⟨lt_trans hsP hb.1, hb.2.1, ?_⟩
  intro i hi
  have hiP : Index P i := ⟨hi.1, hi.2.1, le_trans hi.2.2 (le_of_lt hsP)⟩
  refine ⟨(hb.2.2 i hiP).1, ?_⟩
  intro q hq hqd
  have hqP := (hb.2.2 i hiP).2 q hq hqd
  by_contra hqs
  exact hn ⟨i,q,hi,hq,by omega,hqP,hqd⟩

theorem firstFailure_high_cut {P N s : ℕ} (hf : FirstFailure P)
    (hb : BadFamily P N) (hN : 6 ≤ N) (hs : Nat.Prime s)
    (hs3 : 3 ≤ s) (hsP : s < P) (hlarge : P-3 < 2*s) :
    ∃ i q : ℕ, Index s i ∧ Nat.Prime q ∧ s ≤ q ∧ q < P ∧
      q ∣ N-i ∧ Private P N i := by
  obtain ⟨i,q,hi,hq,hsq,hqP,hd⟩ := firstFailure_rank_cut hf hb hN hs hs3 hsP
  have hiP : Index P i := ⟨hi.1, hi.2.1, le_trans hi.2.2 (le_of_lt hsP)⟩
  exact ⟨i,q,hi,hq,hsq,hqP,hd,large_prime_private hb hiP hq (by omega) (by omega) hd⟩

theorem firstFailure_high_cut_second_private {P N s r j : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN : 6 ≤ N)
    (hs : Nat.Prime s) (hs3 : 3 ≤ s) (hsP : s < P)
    (hlarge : P-3 < 2*s) (hr : Nat.Prime r) (hsr : s ≤ r)
    (hj : Index P j) (hjs : s < j) (hdj : r ∣ N-j) :
    ∃ i q : ℕ, Index s i ∧ Nat.Prime q ∧ s ≤ q ∧ q < P ∧
      q ∣ N-i ∧ Private P N i ∧ i ≠ j ∧ q ≠ r ∧ Private P N j := by
  obtain ⟨i,q,hi,hq,hsq,hqP,hdi,hpriv⟩ :=
    firstFailure_high_cut hf hb hN hs hs3 hsP hlarge
  have hiP : Index P i := ⟨hi.1, hi.2.1, le_trans hi.2.2 (le_of_lt hsP)⟩
  have hiS := hi.2.2
  have hij : i ≠ j := by omega
  have hr3 : 3 ≤ r := by omega
  have hlarger : P-3 < 2*r := by omega
  have hodd : r % 2 = 1 := by
    rcases hr.eq_two_or_odd with h | h
    · omega
    · exact h
  have hqr : q ≠ r := by
    intro h
    have hdri : r ∣ N-i := h ▸ hdi
    have hh := shared_odd_bound hb.1 hiP hj hij hodd hdri hdj
    omega
  exact ⟨i,q,hi,hq,hsq,hqP,hdi,hpriv,hij,hqr,
    large_prime_private hb hj hr hr3 hlarger hdj⟩

#print axioms firstFailure_rank_cut
#print axioms firstFailure_high_cut
#print axioms firstFailure_high_cut_second_private
end WilliamsonMurII
