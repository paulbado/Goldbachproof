import Goldbach.M23RankOwnerGaps
import Goldbach.M23LocalDeficits
set_option autoImplicit false
namespace WilliamsonMurII

/-- A prime owner which is maximal over all earlier owners, inclusive.
The record is an actual divisibility certificate at a common height. -/
def FullRankRecord (P N i r b : ℕ) : Prop :=
  Index P i ∧ Nat.Prime r ∧ i ≤ r ∧ r < P  ∧
  b%2=1 ∧ N=i+r*b ∧
  ∀ j, Index P j → j ≤ i → ∀ s, Nat.Prime s → s ∣ N-j → s ≤ r

private theorem fullrec_odd_index {P i : ℕ} (hi : Index P i) : i%2=1 := by
  rcases hi.1.eq_two_or_odd with h | h
  · have := hi.2.1
    omega
  · exact h

private theorem fullrec_odd_factor {a b : ℕ} (h : (a*b)%2=1) : b%2=1 := by
  rw [Nat.mul_mod] at h
  by_contra hn
  have hz : b%2=0 := by omega
  rw [hz,mul_zero,Nat.zero_mod] at h
  omega

private theorem fullrec_odd_compl {P N i : ℕ} (hb : BadFamily P N)
    (hi : Index P i) : (N-i)%2=1 := by
  have ho := fullrec_odd_index hi
  have hip := hi.2.2
  have hPN := hb.1
  obtain ⟨k,hk⟩ := hb.2.1
  omega

/-- Every odd-prime rank is covered by the interval from the owner of a
genuine prefix record to its prime divisor. -/
theorem allRank_record_covers {P N q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N)
    (hN6 : 6 ≤ N) (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqP : q < P) :
    ∃ i r b, FullRankRecord P N i r b ∧ i ≤ q ∧ q ≤ r := by
  classical
  obtain ⟨i₀,r₀,hi₀,hr₀,hqr₀,hr₀P,hd₀⟩ :=
    firstFailure_rank_cut hf hb hN6 hq hq3 hqP
  let S := (Finset.range P).filter
    (fun r : ℕ => Nat.Prime r ∧ ∃ i, Index q i ∧ r ∣ N-i)
  have hr₀S : r₀ ∈ S := Finset.mem_filter.mpr
    ⟨Finset.mem_range.mpr hr₀P,hr₀, i₀,hi₀,hd₀⟩
  have hS : S.Nonempty := ⟨r₀,hr₀S⟩
  let r := S.max' hS
  have hrS : r ∈ S := Finset.max'_mem S hS
  have hrP : r < P := Finset.mem_range.mp (Finset.mem_filter.mp hrS).1
  obtain ⟨hr,i,hi,hd⟩ := (Finset.mem_filter.mp hrS).2
  have hrle : r₀ ≤ r := Finset.le_max' S r₀ hr₀S
  have hqr : q ≤ r := by omega
  have hiq := hi.2.2
  have hiP : Index P i := ⟨hi.1,hi.2.1,by omega⟩
  obtain ⟨b,he⟩ := hd
  have hN := hb.1
  have hsplit : N=i+r*b := by omega
  have hob : b%2=1 := fullrec_odd_factor (a:=r) (by
    rw [← he]
    exact fullrec_odd_compl hb hiP)
  refine ⟨i,r,b,⟨hiP,hr,by omega,hrP,hob,hsplit,?_⟩,hiq,hqr⟩
  intro j hj hji s hs hsd
  have hjq : Index q j := ⟨hj.1,hj.2.1,by omega⟩
  have hsP := (hb.2.2 j hj).2 s hs hsd
  have hsS : s ∈ S := Finset.mem_filter.mpr
    ⟨Finset.mem_range.mpr hsP,hs,j,hjq,hsd⟩
  exact Finset.le_max' S s hsS

/-- Distinct records have strictly increasing divisors and strictly decreasing
odd cofactors when their owners increase. -/
theorem fullRecord_order {P N i j r s b c : ℕ}
    (hPN : P < N) (hi : FullRankRecord P N i r b)
    (hj : FullRankRecord P N j s c) (hij : i < j) :
    r < s ∧ c+2 ≤ b := by
  rcases hi with ⟨hiI,hr,h_ir,hrP,hob,he,hmax⟩
  rcases hj with ⟨hjI,hs,h_js,hsP,hoc,he',hmax'⟩
  have hdr : r ∣ N-i := ⟨b,by omega⟩
  have hds : s ∣ N-j := ⟨c,by omega⟩
  have hrs : r ≤ s := hmax' i hiI (by omega) r hr hdr
  have hrlt : r < s := by
    by_contra hn
    have hh : r=s := by omega
    subst s
    have hro : r%2=1 := by
      rcases hr.eq_two_or_odd with h | h
      · have := hiI.2.1
        omega
      · exact h
    have hd := shared_odd_gap hPN hiI hjI (show i≠j by omega) hro hdr hds
    omega
  have hcb : c < b := by
    by_contra hn
    have hmul := Nat.mul_le_mul hrs (show b ≤ c by omega)
    omega
  exact ⟨hrlt,by omega⟩



/-- A shared record prime has no earlier owner and a companion is far right. -/
theorem fullRecord_shared_right {P N i r b j : ℕ}
    (hPN : P < N) (hr : FullRankRecord P N i r b)
    (hj : Index P j) (hne : i ≠ j) (hdj : r ∣ N-j) :
    i+2*r ≤ j := by
  obtain ⟨hi,hrp,hir,hrP,hob,he,hmax⟩ := hr
  have hodd : r%2=1 := hrp.eq_two_or_odd.resolve_left (by have := hi.2.1; omega)
  have hdi : r ∣ N-i := ⟨b,by omega⟩
  have hg := shared_odd_gap hPN hi hj hne hodd hdi hdj
  have hj3 := hj.2.1
  omega

/-- Private even below P/2 when the owner is far enough to the right. -/
theorem fullRecord_private_right {P N i r b : ℕ}
    (hPN : P < N) (hr : FullRankRecord P N i r b)
    (hcap : P < i+2*r) : Private P N i := by
  have he := hr.2.2.2.2.2.1
  have hdi : r ∣ N-i := ⟨b,by omega⟩
  refine ⟨r,1,hr.2.1,by decide,by simpa using hdi,?_⟩
  intro j hj hji hdj
  have hg := fullRecord_shared_right hPN hr hj (Ne.symm hji) (by simpa using hdj)
  have hjP := hj.2.2
  omega

/-- At most one companion if the available right span is less than 4r. -/
theorem fullRecord_unique_companion {P N i r b j k : ℕ}
    (hPN : P < N) (hr : FullRankRecord P N i r b)
    (hj : Index P j) (hk : Index P k)
    (hji : i ≠ j) (hki : i ≠ k)
    (hdj : r ∣ N-j) (hdk : r ∣ N-k)
    (hcap : P < i+4*r) : j=k := by
  have h1 := fullRecord_shared_right hPN hr hj hji hdj
  have h2 := fullRecord_shared_right hPN hr hk hki hdk
  by_contra hn
  have hodd : r%2=1 := hr.2.1.eq_two_or_odd.resolve_left
    (by have := hr.1.2.1; have := hr.2.2.1; omega)
  have h3 := shared_odd_gap hPN hj hk hn hodd hdj hdk
  have hjP := hj.2.2
  have hkP := hk.2.2
  omega

/-- Descending-cofactor constraint for every record modulus. -/
theorem fullRecord_rank_gap {P N i r b q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hr : FullRankRecord P N i r b)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqi : q < i) :
    q*(b+2)+3 ≤ N := by
  have hqP : q < P := by have := hr.1.2.2; omega
  obtain ⟨j,s,c,hj,hjq,hqs⟩ := allRank_record_covers hf hb hN6 hq hq3 hqP
  have horder := fullRecord_order hb.1 hj hr (show j < i by omega)
  have hm := Nat.mul_le_mul hqs horder.2
  have hj3 := hj.1.2.1
  have he := hj.2.2.2.2.2.1
  omega

/-- A shared record forces a third, strictly intermediate record when
an odd-prime cut q lies above r and at or below the companion j.
The product cap excludes the companion itself as the new owner. -/
theorem fullRecord_shared_third {P N i r b j q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hr : FullRankRecord P N i r b)
    (hj : Index P j) (hij : i ≠ j) (hdj : r ∣ N-j)
    (hq : Nat.Prime q) (hqr : r < q) (hqj : q ≤ j) (hqP : q < P)
    (hprod : N-j < r*q) :
    ∃ k s c, FullRankRecord P N k s c ∧ i < k ∧ k < j ∧
      q ≤ s ∧ c+2 ≤ b := by
  have hq3 : 3 ≤ q := by
    have := hr.1.2.1
    have := hr.2.2.1
    omega
  obtain ⟨k,s,c,hk,hkq,hqs⟩ := allRank_record_covers hf hb hN6 hq hq3 hqP
  have hs := hk.2.1
  have hke := hk.2.2.2.2.2.1
  have hds : s ∣ N-k := ⟨c,by omega⟩
  have hik : i < k := by
    by_contra hn
    have hsle := hr.2.2.2.2.2.2 k hk.1 (show k ≤ i by omega) s hs hds
    omega
  have hkj : k < j := by
    by_contra hn
    have heq : k=j := by omega
    subst k
    have hcop : Nat.Coprime r s := (Nat.coprime_primes hr.2.1 hs).2 (by omega)
    have hdiv := hcop.mul_dvd_of_dvd_of_dvd hdj hds
    have hpos : 0 < N-j := by have := hb.1; have := hj.2.2; omega
    have hle := Nat.le_of_dvd hpos hdiv
    have hm := Nat.mul_le_mul_left r hqs
    omega
  have horder := fullRecord_order hb.1 hr hk hik
  exact ⟨k,s,c,hk,hik,hkj,hqs,horder.2⟩

/-- Deficiency combined with a middle record can force a far companion
and a third private record, under the displayed arithmetic conditions. -/
theorem fullRecord_deficit_private_third {P N i r b q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hr : FullRankRecord P N i r b) (hdef : Deficient P N i)
    (hq : Nat.Prime q) (hqr : r < q) (hqP : q < P)
    (hqbound : q ≤ i+2*r) (hlarge : P-3 < 2*q)
    (hprod : N < r*q) :
    ∃ j k s c, Index P j ∧ i+2*r ≤ j ∧ r ∣ N-j ∧
      FullRankRecord P N k s c ∧ i < k ∧ k < j ∧
      q ≤ s ∧ c+2 ≤ b ∧ Private P N k := by
  have he := hr.2.2.2.2.2.1
  have hdi : r ∣ N-i := ⟨b,by omega⟩
  obtain ⟨j,hj,hji,hdj'⟩ := shared_power hdef hr.2.1 (a:=1)
    (by decide) (by simpa using hdi)
  have hdj : r ∣ N-j := by simpa using hdj'
  have hjfar := fullRecord_shared_right hb.1 hr hj (Ne.symm hji) hdj
  obtain ⟨k,s,c,hk,hik,hkj,hqs,hcb⟩ :=
    fullRecord_shared_third hf hb hN6 hr hj (Ne.symm hji) hdj
      hq hqr (by omega) hqP (by omega)
  have hke := hk.2.2.2.2.2.1
  have hds : s ∣ N-k := ⟨c,by omega⟩
  have hs3 : 3 ≤ s := by have := hk.1.2.1; have := hk.2.2.1; omega
  exact ⟨j,k,s,c,hj,hjfar,hdj,hk,hik,hkj,hqs,hcb,
    large_prime_private hb hk.1 hk.2.1 hs3 (by omega) hds⟩

/-- In the middle band the companion has exact gap 2r, not just at least 2r. -/
theorem fullRecord_companion_exact {P N i r b j : ℕ}
    (hPN : P < N) (hr : FullRankRecord P N i r b)
    (hj : Index P j) (hne : i ≠ j) (hdj : r ∣ N-j)
    (hcap : P < i+4*r) : j=i+2*r ∧ N-j=r*(b-2) := by
  have hg := fullRecord_shared_right hPN hr hj hne hdj
  obtain ⟨hi,hrp,hir,hrP,hob,he,hmax⟩ := hr
  have hdi : r ∣ N-i := ⟨b,by omega⟩
  have hdiv := dvd_difference N i j r (le_trans hi.2.2 (le_of_lt hPN))
    (le_trans hj.2.2 (le_of_lt hPN)) hdi hdj
  have hij : i ≤ j := by omega
  rw [max_eq_right hij,min_eq_left hij] at hdiv
  obtain ⟨d,hd⟩ := hdiv
  have hoi := fullrec_odd_index hi
  have hoj := fullrec_odd_index hj
  have hro : r%2=1 := hrp.eq_two_or_odd.resolve_left (by have := hi.2.1; omega)
  have hdo : d%2=0 := by
    have hm : (r*d)%2=0 := by omega
    rw [Nat.mul_mod,hro,one_mul,Nat.mod_mod] at hm
    exact hm
  have hd4 : d < 4 := by
    by_contra hn
    have hm := Nat.mul_le_mul_left r (show 4 ≤ d by omega)
    have hjP := hj.2.2
    omega
  have hd0 : d ≠ 0 := by
    intro hz
    rw [hz,mul_zero] at hd
    omega
  have hd2 : d=2 := by omega
  rw [hd2] at hd
  have hjexact : j=i+2*r := by omega
  have hb2 : 2 ≤ b := by
    by_contra hn
    have hb1 := Nat.mul_le_mul_left r (show b ≤ 1 by omega)
    have hrpos := hrp.pos
    have hjP := hj.2.2
    omega
  have hexp : r*(b-2)+r*2=r*b := by
    rw [← Nat.mul_add,Nat.sub_add_cancel hb2]
  exact ⟨hjexact,by omega⟩

#print axioms fullRecord_companion_exact
#print axioms allRank_record_covers
#print axioms fullRecord_shared_right
#print axioms fullRecord_private_right
#print axioms fullRecord_order
#print axioms fullRecord_unique_companion
#print axioms fullRecord_rank_gap
#print axioms fullRecord_shared_third
#print axioms fullRecord_deficit_private_third
end WilliamsonMurII
