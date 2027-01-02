import Goldbach.M23RankRecords
open scoped BigOperators
set_option autoImplicit false
namespace WilliamsonMurII

/-- Direct owner-gap inequality: only the preceding-rank cut and the record
condition are needed, not identification of a predecessor record. -/
theorem highRecord_owner_gap {P N i r b q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hr : HighRankRecord P N i r b)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqi : q < i) :
    r+3 ≤ (b+1)*(r-i)+(b+2)*(i-q) := by
  have hg := highRecord_rank_gap hf hb hN6 hr hq hq3 hqi
  obtain ⟨hi,hrp,hir,hrP,hl,hodd,he,hmax⟩ := hr
  have hA : i*b+(r-i)*b=r*b := by
    rw [← Nat.add_mul, Nat.add_comm i (r-i), Nat.sub_add_cancel hir]
  have hB : q*(b+2)+(i-q)*(b+2)=i*(b+2) := by
    rw [← Nat.add_mul, Nat.add_comm q (i-q), Nat.sub_add_cancel (le_of_lt hqi)]
  have hC : i*(b+2)=i*b+2*i := by ring
  have hD : (b+1)*(r-i)=(r-i)*b+(r-i) := by ring
  have hE : (b+2)*(i-q)=(i-q)*(b+2) := Nat.mul_comm _ _
  omega

/-- Half of the natural late-owner tail forces the owner to be the right
endpoint of a large ordinary prime gap. -/
theorem highRecord_halfTail_gap {P N i r b q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hr : HighRankRecord P N i r b)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqi : q < i)
    (ht : 2*((b+2)*(r-i)) ≤ r+3) :
    r+3 ≤ 2*((b+2)*(i-q)) ∧ r-i ≤ i-q := by
  have hg := highRecord_owner_gap hf hb hN6 hr hq hq3 hqi
  have hm := Nat.mul_le_mul_right (r-i) (show b+1 ≤ b+2 by omega)
  have hbnd : r+3 ≤ 2*((b+2)*(i-q)) := by omega
  refine ⟨hbnd,?_⟩
  by_contra hn
  have hstrict := mul_lt_mul_of_pos_left (show i-q < r-i by omega)
    (show 0 < b+2 by omega)
  omega

/-- An integer lower threshold on the own-prime gap, with no division
rounding and without assumptions on the size of the gap in advance. -/
theorem highRecord_gap_threshold {P N i r b q D : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hr : HighRankRecord P N i r b)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqi : q < i)
    (ht : 2*((b+2)*(r-i)) ≤ r+3)
    (hD : 2*((b+2)*D) ≤ r+3) :
    D ≤ i-q := by
  have hg := (highRecord_halfTail_gap hf hb hN6 hr hq hq3 hqi ht).1
  by_contra hn
  have hc := mul_lt_mul_of_pos_left (show i-q < D by omega)
    (show 0 < b+2 by omega)
  omega

/-- No prime below an arbitrary high record can lie in its natural late tail.
The earlier theorem covered only the terminal modulus. -/
theorem highRecord_tail_no_earlier {P N i r b q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hr : HighRankRecord P N i r b)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqi : q < i)
    (ht : (r-q)*(b+2) < r+3) : False := by
  have hg := highRecord_rank_gap hf hb hN6 hr hq hq3 hqi
  obtain ⟨hi,hrp,hir,hrP,hl,hodd,he,hmax⟩ := hr
  have hsplit : (r-q)*(b+2)+q*(b+2)=r*(b+2) := by
    rw [← Nat.add_mul, Nat.sub_add_cancel (show q ≤ r by omega)]
  have hexp : r*(b+2)=r*b+2*r := by ring
  omega

/-- Uniqueness across different heights, and even different radius parameters,
for the late-tail owner of a fixed modulus and cofactor. -/
theorem highRecord_tail_unique_crossHeight {P Q N M i j r b : ℕ}
    (hf : FirstFailure P) (hf' : FirstFailure Q)
    (hb : BadFamily P N) (hb' : BadFamily Q M) (hN6 : 6 ≤ N) (hM6 : 6 ≤ M)
    (hi : HighRankRecord P N i r b) (hj : HighRankRecord Q M j r b)
    (hci : (r-i)*(b+2) < r+3) (hcj : (r-j)*(b+2) < r+3) :
    i=j ∧ N=M := by
  have he : i=j := by
    rcases lt_trichotomy i j with h | h | h
    · exact False.elim (highRecord_tail_no_earlier hf' hb' hM6 hj hi.1.1 hi.1.2.1 h hci)
    · exact h
    · exact False.elim (highRecord_tail_no_earlier hf hb hN6 hi hj.1.1 hj.1.2.1 h hcj)
  obtain ⟨_,_,_,_,_,_,hei,_⟩ := hi
  obtain ⟨_,_,_,_,_,_,hej,_⟩ := hj
  exact ⟨he,by omega⟩

/-- A collection of arbitrary-height late-tail triples injects into the
modulus/cofactor pairs. The hypotheses quantify actual first failures. -/
theorem highRecord_tail_card_crossHeight
    (F : Finset (ℕ × ℕ × ℕ)) (H : Finset (ℕ × ℕ))
    (hF : ∀ x ∈ F, (∃ P, FirstFailure P ∧ BadFamily P (x.1+x.2.1*x.2.2) ∧
      6 ≤ x.1+x.2.1*x.2.2 ∧ HighRankRecord P (x.1+x.2.1*x.2.2) x.1 x.2.1 x.2.2) ∧
      (x.2.1-x.1)*(x.2.2+2) < x.2.1+3 ∧ x.2∈H) :
    F.card ≤ H.card := by
  classical
  apply Finset.card_le_card_of_injOn Prod.snd
  · intro x hx
    exact (hF x hx).2.2
  · intro x hx y hy he
    rcases x with ⟨i,r,b⟩
    rcases y with ⟨j,s,c⟩
    change (r,b)=(s,c) at he
    have hrs := congrArg Prod.fst he
    have hbc := congrArg Prod.snd he
    change r=s at hrs
    change b=c at hbc
    subst s
    subst c
    obtain ⟨⟨P,hfp,hbp,hNp,hip⟩,hc,_⟩ := hF _ hx
    obtain ⟨⟨Q,hfq,hbq,hMq,hjq⟩,hd,_⟩ := hF _ hy
    have hh := (highRecord_tail_unique_crossHeight hfp hfq hbp hbq hNp hMq hip hjq hc hd).1
    change i=j at hh
    subst j
    rfl

/-- Every prime cut forces a prime divisor at least as large as the cut;
therefore a prefix maximum cannot be smaller than that cut. -/
theorem firstFailure_prefix_cap {P N q R : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqP : q < P)
    (hcap : ∀ i, Index q i → ∀ r, Nat.Prime r → r ∣ N-i → r ≤ R) :
    q ≤ R := by
  obtain ⟨i,r,hi,hr,hqr,hrP,hd⟩ := firstFailure_rank_cut hf hb hN6 hq hq3 hqP
  exact le_trans hqr (hcap i hi r hr hd)

/-- Finite squared-gap budget, for any set of distinct owner endpoints.
The analytic estimate for the ordinary prime-gap moment is external. -/
theorem ownerGap_card_squared (F : Finset ℕ) (g : ℕ → ℕ) (D : ℕ)
    (hg : ∀ i ∈ F, D ≤ g i) :
    F.card*D^2 ≤ ∑ i ∈ F, (g i)^2 := by
  calc
    F.card*D^2 = ∑ _i ∈ F, D^2 := by simp [Nat.mul_comm]
    _ ≤ ∑ i ∈ F, (g i)^2 := by
      apply Finset.sum_le_sum
      intro i hi
      have h := hg i hi
      simpa [pow_two] using Nat.mul_le_mul h h

#print axioms highRecord_owner_gap
#print axioms highRecord_halfTail_gap
#print axioms highRecord_gap_threshold
#print axioms highRecord_tail_no_earlier
#print axioms highRecord_tail_unique_crossHeight
#print axioms highRecord_tail_card_crossHeight
#print axioms firstFailure_prefix_cap
#print axioms ownerGap_card_squared
end WilliamsonMurII
