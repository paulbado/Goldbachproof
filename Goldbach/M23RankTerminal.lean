import Goldbach.M23RankCuts
open scoped BigOperators
namespace WilliamsonMurII

private theorem odd_cofactor {a b : ℕ} (h : (a*b)%2=1) : b%2=1 := by
  rw [Nat.mul_mod] at h
  by_contra hn
  have hz : b%2=0 := by omega
  rw [hz,mul_zero,Nat.zero_mod] at h
  omega

private theorem odd_index' {P i : ℕ} (hi : Index P i) : i%2=1 := by
  rcases hi.1.eq_two_or_odd with h | h
  · have := hi.2.1
    omega
  · exact h

private theorem odd_complement' {P N i : ℕ} (hb : BadFamily P N) (hi : Index P i) :
    (N-i)%2=1 := by
  have ho := odd_index' hi
  have hip := hi.2.2
  have hp := hb.1
  obtain ⟨k,hk⟩ := hb.2.1
  omega

/-- A preceding-rank witness before the terminal owner must use a strictly
larger odd cofactor. This uses actual FirstFailure, not PreviousRankConditions. -/
theorem terminal_rank_witness {P p N j h q : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (he : N=j+p*h)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqj : q < j) :
    ∃ i r b, Index q i ∧ Nat.Prime r ∧ q ≤ r ∧ r < p ∧ h+2 ≤ b ∧
      b%2=1 ∧ N=i+r*b := by
  have hjp := hj.2.2
  have hpP := hp.2.1
  have hqP : q < P := by omega
  have hjP : Index P j := ⟨hj.1,hj.2.1,by omega⟩
  have hN6 : 6 ≤ N := by
    have hPN := hb.1
    have hp3 := hp.1.2.1
    obtain ⟨k,hk⟩ := hb.2.1
    omega
  obtain ⟨i,r,hi,hr,hqr,hrP,hd⟩ := firstFailure_rank_cut hf hb hN6 hq hq3 hqP
  have hiq := hi.2.2
  have hiP : Index P i := ⟨hi.1,hi.2.1,by omega⟩
  have hdp : p ∣ N-j := ⟨h,by omega⟩
  have hrp : r < p := by
    have hle := hp.2.2 r hr hrP
    by_contra hnot
    have hr_eq : r=p := by omega
    subst r
    have hodd := odd_index' hp.1
    have hh := shared_odd_bound hb.1 hiP hjP (show i≠j by omega) hodd hd hdp
    have hbig := previous_prime_large hf.1 hp
    omega
  obtain ⟨b,hd_eq⟩ := hd
  have hN := hb.1
  have hN_i : N=i+r*b := by omega
  have hbodd : b%2=1 := odd_cofactor (a:=r) (by rw [← hd_eq]; exact odd_complement' hb hiP)
  have hhodd : h%2=1 := odd_cofactor (a:=p) (by
    have hh : N-j=p*h := by omega
    rw [← hh]
    exact odd_complement' hb hjP)
  have hbh : h < b := by
    by_contra hnot
    have h1 : b ≤ h := by omega
    have hh := Nat.mul_le_mul (show r ≤ p by omega) h1
    omega
  exact ⟨i,r,b,hi,hr,hqr,hrp,by omega,hbodd,hN_i⟩

/-- No prime rank below j may exceed the exact descending-cofactor threshold. -/
theorem terminal_rank_gap {P p N j h q : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (he : N=j+p*h)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqj : q < j) :
    q*(h+2)+3 ≤ N := by
  obtain ⟨i,r,b,hi,hr,hqr,hrp,hh,hodd,hN⟩ :=
    terminal_rank_witness hf hp hb hj he hq hq3 hqj
  have hmul := Nat.mul_le_mul hqr hh
  have hi3 := hi.2.1
  omega

/-- In the late terminal tail, the owner must be the first prime: no earlier
prime rank with (p-q)(h+2)<p+3 is allowed. -/
theorem terminal_tail_no_earlier {P p N j h q : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (he : N=j+p*h)
    (hq : Nat.Prime q) (hq3 : 3 ≤ q) (hqj : q < j)
    (hclose : (p-q)*(h+2)<p+3) : False := by
  have hg := terminal_rank_gap hf hp hb hj he hq hq3 hqj
  have hjp := hj.2.2
  have hdecomp : (p-q)*(h+2)+q*(h+2)=p*(h+2) := by
    rw [← Nat.add_mul, Nat.sub_add_cancel (show q≤p by omega)]
  have hexpand : p*(h+2)=p*h+2*p := by ring
  omega

/-- Even across different heights at the same rank and cofactor, at most one
owner in the late terminal tail can satisfy the first-failure constraints. -/
theorem terminal_tail_unique {P p h i j : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P)
    (hi : Index p i) (hj : Index p j)
    (hbi : BadFamily P (i+p*h)) (hbj : BadFamily P (j+p*h))
    (hci : (p-i)*(h+2)<p+3) (hcj : (p-j)*(h+2)<p+3) : i=j := by
  rcases lt_trichotomy i j with hlt | he | hgt
  · exact False.elim (terminal_tail_no_earlier hf hp hbj hj rfl hi.1 hi.2.1 hlt hci)
  · exact he
  · exact False.elim (terminal_tail_no_earlier hf hp hbi hi rfl hj.1 hj.2.1 hgt hcj)

/-- Exact finite-cardinality bound on late-terminal candidates, without
counting a height more than once inside its cofactor fiber. -/
theorem terminal_tail_card {P p : ℕ} (hf : FirstFailure P) (hp : PreviousPrime p P)
    (F : Finset (ℕ × ℕ)) (H : Finset ℕ)
    (hF : ∀ x ∈ F, Index p x.1 ∧ BadFamily P (x.1+p*x.2) ∧
      (p-x.1)*(x.2+2)<p+3 ∧ x.2∈H) : F.card ≤ H.card := by
  classical
  apply Finset.card_le_card_of_injOn Prod.snd
  · intro x hx
    exact (hF x hx).2.2.2
  · intro x hx y hy he
    rcases x with ⟨i,h⟩
    rcases y with ⟨j,k⟩
    change h=k at he
    subst k
    obtain ⟨hi,hbi,hci,_⟩ := hF _ hx
    obtain ⟨hj,hbj,hcj,_⟩ := hF _ hy
    have hh := terminal_tail_unique hf hp hi hj hbi hbj hci hcj
    change i = j at hh
    subst j
    rfl

#print axioms terminal_rank_witness
#print axioms terminal_rank_gap
#print axioms terminal_tail_no_earlier
#print axioms terminal_tail_unique
#print axioms terminal_tail_card
end WilliamsonMurII
