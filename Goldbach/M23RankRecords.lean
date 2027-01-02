import Goldbach.M23RankTerminal
set_option autoImplicit false
namespace WilliamsonMurII

/-- A high prime owner which is maximal over all earlier owners, inclusive.
The record is an actual divisibility certificate at a common height. -/
def HighRankRecord (P N i r b : ℕ) : Prop :=
  Index P i ∧ Nat.Prime r ∧ i ≤ r ∧ r < P ∧ P-3 < 2*r ∧
  b%2=1 ∧ N=i+r*b ∧
  ∀ j, Index P j → j ≤ i → ∀ s, Nat.Prime s → s ∣ N-j → s ≤ r

private theorem rec_odd_index {P i : ℕ} (hi : Index P i) : i%2=1 := by
  rcases hi.1.eq_two_or_odd with h | h
  · have := hi.2.1
    omega
  · exact h

private theorem rec_odd_factor {a b : ℕ} (h : (a*b)%2=1) : b%2=1 := by
  rw [Nat.mul_mod] at h
  by_contra hn
  have hz : b%2=0 := by omega
  rw [hz,mul_zero,Nat.zero_mod] at h
  omega

private theorem rec_odd_compl {P N i : ℕ} (hb : BadFamily P N)
    (hi : Index P i) : (N-i)%2=1 := by
  have ho := rec_odd_index hi
  have hip := hi.2.2
  have hPN := hb.1
  obtain ⟨k,hk⟩ := hb.2.1
  omega

/-- Every large prime rank is covered by the interval from the owner of a
genuine prefix record to its prime divisor. -/
theorem firstFailure_high_record_covers {P N q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N)
    (hN6 : 6 ≤ N) (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqP : q < P)
    (hlarge : P-3 < 2*q) :
    ∃ i r b, HighRankRecord P N i r b ∧ i ≤ q ∧ q ≤ r := by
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
  have hob : b%2=1 := rec_odd_factor (a:=r) (by
    rw [← he]
    exact rec_odd_compl hb hiP)
  refine ⟨i,r,b,⟨hiP,hr,by omega,hrP,by omega,hob,hsplit,?_⟩,hiq,hqr⟩
  intro j hj hji s hs hsd
  have hjq : Index q j := ⟨hj.1,hj.2.1,by omega⟩
  have hsP := (hb.2.2 j hj).2 s hs hsd
  have hsS : s ∈ S := Finset.mem_filter.mpr
    ⟨Finset.mem_range.mpr hsP,hs,j,hjq,hsd⟩
  exact Finset.le_max' S s hsS

/-- Distinct records have strictly increasing divisors and strictly decreasing
odd cofactors when their owners increase. -/
theorem highRecord_order {P N i j r s b c : ℕ}
    (hPN : P < N) (hi : HighRankRecord P N i r b)
    (hj : HighRankRecord P N j s c) (hij : i < j) :
    r < s ∧ c+2 ≤ b := by
  rcases hi with ⟨hiI,hr,h_ir,hrP,hlarge,hob,he,hmax⟩
  rcases hj with ⟨hjI,hs,h_js,hsP,hlarge',hoc,he',hmax'⟩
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
    have hd := shared_odd_bound hPN hiI hjI (show i≠j by omega) hro hdr hds
    omega
  have hcb : c < b := by
    by_contra hn
    have hmul := Nat.mul_le_mul hrs (show b ≤ c by omega)
    omega
  exact ⟨hrlt,by omega⟩

/-- Exact separation of successive high records: the cofactor's odd drop
forces a substantial divisor jump, except for the owner displacement. -/
theorem highRecord_jump {P N i j r s b c : ℕ}
    (hPN : P < N) (hi : HighRankRecord P N i r b)
    (hj : HighRankRecord P N j s c) (hij : i < j) :
    2*r ≤ c*(s-r)+(j-i) := by
  have ho := highRecord_order hPN hi hj hij
  rcases hi with ⟨hiI,hr,h_ir,hrP,hlarge,hob,he,hmax⟩
  rcases hj with ⟨hjI,hs,h_js,hsP,hlarge',hoc,he',hmax'⟩
  have hmul := Nat.mul_le_mul_left r ho.2
  have hsplit : r*c+(s-r)*c=s*c := by
    rw [← Nat.add_mul, Nat.add_comm r (s-r), Nat.sub_add_cancel (show r ≤ s by omega)]
  have he2 : r*(c+2)=r*c+2*r := by ring
  have hcomm : c*(s-r)=(s-r)*c := Nat.mul_comm _ _
  omega

/-- The same cofactor can occur in at most one genuine high rank record. -/
theorem highRecord_cofactor_unique {P N i j r s b : ℕ}
    (hPN : P < N) (hi : HighRankRecord P N i r b)
    (hj : HighRankRecord P N j s b) : i=j ∧ r=s := by
  have hij : i=j := by
    rcases lt_trichotomy i j with h | h | h
    · have hh := (highRecord_order hPN hi hj h).2
      omega
    · exact h
    · have hh := (highRecord_order hPN hj hi h).2
      omega
  subst j
  rcases hi with ⟨hiI,hr,h_ir,hrP,hlarge,hob,he,hmax⟩
  rcases hj with ⟨hjI,hs,h_js,hsP,hlarge',hoc,he',hmax'⟩
  have hdr : r ∣ N-i := ⟨b,by omega⟩
  have hds : s ∣ N-i := ⟨b,by omega⟩
  have h₁ := hmax i hiI (le_refl i) s hs hds
  have h₂ := hmax' i hjI (le_refl i) r hr hdr
  exact ⟨rfl,by omega⟩

/-- A finite collection of actual high records injects into its cofactor set. -/
theorem highRecord_card {P N : ℕ} (hPN : P < N)
    (F : Finset (ℕ × ℕ × ℕ)) (H : Finset ℕ)
    (hF : ∀ x ∈ F, HighRankRecord P N x.1 x.2.1 x.2.2 ∧ x.2.2 ∈ H) :
    F.card ≤ H.card := by
  classical
  apply Finset.card_le_card_of_injOn (fun x : ℕ × ℕ × ℕ => x.2.2)
  · intro x hx
    exact (hF x hx).2
  · intro x hx y hy he
    rcases x with ⟨i,r,b⟩
    rcases y with ⟨j,s,c⟩
    change b=c at he
    subst c
    have h₁ := (hF _ hx).1
    have h₂ := (hF _ hy).1
    change HighRankRecord P N i r b at h₁
    change HighRankRecord P N j s b at h₂
    obtain ⟨hij,hrs⟩ := highRecord_cofactor_unique hPN h₁ h₂
    subst j
    subst s
    rfl

/-- The descending-cofactor exclusion extends from the terminal prime to every
record covered by the exact rank-cut system. -/
theorem highRecord_rank_gap {P N i r b q : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N) (hN6 : 6 ≤ N)
    (hrec : HighRankRecord P N i r b)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqi : q < i) :
    q*(b+2)+3 ≤ N := by
  rcases hrec with ⟨hi,hr,hir,hrP,hlarge,hob,he,hmax⟩
  have hqP : q < P := by omega
  obtain ⟨j,s,hj,hs,hqs,hsP,hd⟩ :=
    firstFailure_rank_cut hf hb hN6 hq hq3 hqP
  have hjq := hj.2.2
  have hjP : Index P j := ⟨hj.1,hj.2.1,by omega⟩
  have hdr : r ∣ N-i := ⟨b,by omega⟩
  have hsr : s ≤ r := hmax j hjP (by omega) s hs hd
  have hlt : s < r := by
    by_contra hn
    have hh : s=r := by omega
    subst s
    have hro : r%2=1 := by
      rcases hr.eq_two_or_odd with h | h
      · have := hi.2.1
        omega
      · exact h
    have h := shared_odd_bound hb.1 hjP hi (show j≠i by omega) hro hd hdr
    omega
  obtain ⟨c,hc⟩ := hd
  have hPN := hb.1
  have he' : N=j+s*c := by omega
  have hoc : c%2=1 := rec_odd_factor (a:=s) (by
    rw [← hc]
    exact rec_odd_compl hb hjP)
  have hbc : b < c := by
    by_contra hn
    have hmul := Nat.mul_le_mul hsr (show c ≤ b by omega)
    omega
  have hm := Nat.mul_le_mul hqs (show b+2 ≤ c by omega)
  have hj3 := hj.2.1
  omega

/-- The terminal owner is a record; the prefix maximum follows from actual
smoothness and the preceding-prime property, not from an extra hypothesis. -/
theorem terminal_highRecord {P p N j b : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N)
    (hp : PreviousPrime p P) (hj : Index p j) (he : N=j+p*b) :
    HighRankRecord P N j p b := by
  have hpP := hp.2.1
  have hjp := hj.2.2
  have hjP : Index P j := ⟨hj.1,hj.2.1,by omega⟩
  have hPN := hb.1
  have hodd : b%2=1 := rec_odd_factor (a:=p) (by
    have hd : N-j=p*b := by omega
    rw [← hd]
    exact rec_odd_compl hb hjP)
  refine ⟨hjP,hp.1.1,hjp,hpP,previous_prime_large hf.1 hp,hodd,he,?_⟩
  intro i hi hij s hs hd
  exact hp.2.2 s hs ((hb.2.2 i hi).2 s hs hd)

/-- All records lie below the unique terminal owner and above its cofactor.
This bounds the entire prefix-record staircase at the same height. -/
theorem terminal_record_dominates {P p N j h i r b : ℕ}
    (hf : FirstFailure P) (hb : BadFamily P N)
    (hp : PreviousPrime p P) (hj : Index p j) (he : N=j+p*h)
    (hrec : HighRankRecord P N i r b) : i ≤ j ∧ r ≤ p ∧ h ≤ b := by
  have ht := terminal_highRecord hf hb hp hj he
  have hPN := hb.1
  have hrp : r ≤ p := hp.2.2 r hrec.2.1 hrec.2.2.2.1
  have hij : i ≤ j := by
    by_contra hn
    have ho := (highRecord_order hPN ht hrec (show j < i by omega)).1
    omega
  have hhb : h ≤ b := by
    by_contra hn
    have hmul := Nat.mul_le_mul_right b hrp
    have hstrict := mul_lt_mul_of_pos_left (show b < h by omega) hp.1.1.pos
    rcases hrec with ⟨hi,hr,hir,hrP,hlarge,hob,he',hmax⟩
    omega
  exact ⟨hij,hrp,hhb⟩

/-- Exact cofactor window at a common height, with no asymptotic error. -/
theorem highRecord_cofactor_bounds {P N i r b R : ℕ}
    (hrec : HighRankRecord P N i r b) (hR : R ≤ r) :
    N-P ≤ (P-1)*b ∧ R*b ≤ N-3 := by
  rcases hrec with ⟨hi,hr,hir,hrP,hlarge,hob,he,hmax⟩
  have hlow := Nat.mul_le_mul_right b (show r ≤ P-1 by omega)
  have hup := Nat.mul_le_mul_right b hR
  have hip := hi.2.2
  have hi3 := hi.2.1
  omega

#print axioms firstFailure_high_record_covers
#print axioms highRecord_order
#print axioms highRecord_jump
#print axioms highRecord_cofactor_unique
#print axioms highRecord_card
#print axioms highRecord_rank_gap
#print axioms terminal_highRecord
#print axioms terminal_record_dominates
#print axioms highRecord_cofactor_bounds
end WilliamsonMurII
