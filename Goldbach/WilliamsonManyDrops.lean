import Goldbach.WilliamsonFirstHeight
import Goldbach.WilliamsonCofactorDrop

/-! # Excluding a list of odd cofactors at once

At a smaller successful rank, a cofactor m with common divisor d(m)>1 of
m and every shifted height forces prime index d(m). Since its other factor
is odd, the shift is then fixed modulo 2m. Thus on a short interval each
such cofactor can account for at most one shift. -/

namespace WilliamsonMurII
open Finset

/-- The smaller cofactor also avoids all elements of B. -/
def DropOutside (P N s b h : ℕ) (B : Finset ℕ) : Prop :=
  ∃ i r m : ℕ, Index s i ∧ i + h ≤ P ∧ ¬ Nat.Prime (i + h) ∧
    Nat.Prime r ∧ P ≤ r ∧ m % 2 = 1 ∧ m + 2 ≤ b ∧ N = i + h + m * r ∧ m ∉ B

theorem DropOutside.toDrop {P N s b h : ℕ} {B : Finset ℕ}
    (hw : DropOutside P N s b h B) : CofactorDrop P N s b h := by
  obtain ⟨i, r, m, hi, ht, hn, hr, hPr, ho, hle, heq, _⟩ := hw
  exact ⟨i, r, m, hi, ht, hn, hr, hPr, ho, hle, heq⟩

open Classical in
/-- The residue list is explicit. A composite marking divisor cannot
be the prime index, so it contributes no exception. -/
noncomputable def blockedShifts (N s : ℕ) (B : Finset ℕ) (d : ℕ → ℕ) : Finset ℕ :=
  (B.filter fun m => Index s (d m)).image fun m => (N - d m - m) % (2 * m)

theorem card_blockedShifts_le (N s : ℕ) (B : Finset ℕ) (d : ℕ → ℕ) :
    #(blockedShifts N s B d) ≤ #B := by
  classical
  unfold blockedShifts
  exact le_trans card_image_le (card_filter_le _ _)

/-- Each usable shift outside the explicit list gives a strictly smaller
cofactor and an interior composite index. -/
theorem drop_outside_blocked {P p N j b s h : ℕ} {B : Finset ℕ} {d : ℕ → ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : Index p s) (hcut : N - 3 < (b + 2) * s)
    (he : Even h) (hfit : s + h ≤ P) (hbB : b ∈ B)
    (hmark : ∀ m ∈ B, h < 2 * m ∧ 1 < d m ∧ d m ∣ m ∧ d m ∣ N - h)
    (hout : h ∉ blockedShifts N s B d) :
    DropOutside P N s b h B := by
  classical
  have hlarge := previous_prime_large hf.1 hp
  have hbound := (first_failure_previous_conditions hf hp hb).2.1
  have hs3 := hs.2.1
  have hsp := hs.2.2
  have hsp' := hp.2.1
  have hj3 := hj.2.1
  have hMe : Even (N - h) := by
    obtain ⟨a, ha⟩ := hb.2.1
    obtain ⟨c, hc⟩ := he
    exact ⟨a - c, by omega⟩
  have hsucc := hf.2.2 s hs.1 hs3 (by omega) (N - h) (by omega)
  obtain ⟨i, r, m, hi, hr, hsr, heq⟩ :=
    (not_badFamily_iff_rep hs3 (show 2 * s ≤ N - h by omega) hMe).1 hsucc
  have hi3 := hi.2.1
  have his := hi.2.2
  have heqN : N = i + h + m * r := by omega
  have hmo : m % 2 = 1 := by
    have hprod : (m * r) % 2 = 1 := by
      obtain ⟨a, ha⟩ := hMe
      have := idx_odd hi
      omega
    rw [Nat.mul_mod] at hprod
    by_contra hn
    have hz : m % 2 = 0 := by omega
    rw [hz, zero_mul, Nat.zero_mod] at hprod
    omega
  have hmb : m ≤ b := by
    by_contra hn
    have hbig := Nat.mul_le_mul (show b + 2 ≤ m by omega) hsr
    omega
  have hmB : m ∉ B := by
    intro hm
    obtain ⟨hhh, hd, hdm, hdiv⟩ := hmark m hm
    have hdi : d m ∣ i := by
      have hd' := Nat.dvd_sub hdiv (dvd_mul_of_dvd_left hdm r)
      rwa [show N - h - m * r = i by omega] at hd'
    have hde : d m = i := by
      have := (Nat.dvd_prime hi.1).1 hdi
      omega
    have hro : r % 2 = 1 := idx_odd (show Index r r from ⟨hr, by omega, le_rfl⟩)
    have hrm : m * r = 2 * m * (r / 2) + m := by
      calc m * r = m * (2 * (r / 2) + 1) := congrArg (m * ·) (by omega)
        _ = 2 * m * (r / 2) + m := by ring
    apply hout
    unfold blockedShifts
    refine mem_image.2 ⟨m, mem_filter.2 ⟨hm, by rwa [hde]⟩, ?_⟩
    have hrem : N - d m - m = h + 2 * m * (r / 2) := by omega
    rw [hrem, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hhh]
  have hne : m ≠ b := by
    intro hh
    exact hmB (hh.symm ▸ hbB)
  have hdrop : m + 2 ≤ b := by omega
  have hPr : P ≤ r := by
    by_contra hn
    have hrp := hp.2.2 r hr (by omega)
    have hmp := Nat.mul_le_mul_left m hrp
    have hbp := Nat.mul_le_mul_right p hdrop
    rw [add_mul] at hbp
    omega
  refine ⟨i, r, m, hi, by omega, ?_, hr, hPr, hmo, hdrop, heqN, hmB⟩
  intro hit
  have hidx : Index P (i + h) := ⟨hit, by omega, by omega⟩
  have hdv : r ∣ N - (i + h) := ⟨m, by rw [mul_comm r m]; omega⟩
  exact (not_lt_of_ge hPr) ((hb.2.2 _ hidx).2 r hr hdv)

/-- All but at most #B of the supplied shifts admit a drop outside B.
The sharper loss is the size of the explicit set of blocked residues. -/
theorem many_cofactor_drops {P p N j b s H : ℕ} {E B : Finset ℕ} (d : ℕ → ℕ)
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : Index p s) (hcut : N - 3 < (b + 2) * s)
    (hfit : s + H ≤ P) (hE : ∀ h ∈ E, Even h ∧ h ≤ H) (hbB : b ∈ B)
    (hmark : ∀ m ∈ B, H < 2 * m ∧ 1 < d m ∧ d m ∣ m ∧ ∀ h ∈ E, d m ∣ N - h) :
    ∃ F ⊆ E, #E ≤ #F + #(blockedShifts N s B d) ∧
      ∀ h ∈ F, DropOutside P N s b h B := by
  classical
  let A := blockedShifts N s B d
  refine ⟨E \ A, (fun _ hh => (mem_sdiff.1 hh).1), ?_, ?_⟩
  · have hsub : E ⊆ (E \ A) ∪ A := by
      intro h hh
      by_cases ha : h ∈ A
      · exact mem_union.2 (Or.inr ha)
      · exact mem_union.2 (Or.inl (mem_sdiff.2 ⟨hh, ha⟩))
    exact le_trans (card_le_card hsub) (card_union_le _ _)
  · intro h hh
    obtain ⟨hhE, hout⟩ := mem_sdiff.1 hh
    obtain ⟨he, hle⟩ := hE h hhE
    refine drop_outside_blocked hf hp hb hj hN hbo hs hcut he
      (by omega) hbB ?_ (show h ∉ blockedShifts N s B d from hout)
    intro m hm
    obtain ⟨hmH, hd, hdm, hdiv⟩ := hmark m hm
    exact ⟨by omega, hd, hdm, hdiv h hhE⟩

/-- Avoid k successive odd cofactors starting at b, whenever their marking
divisors are available on more than k shifts. -/
theorem cofactor_drop_of_depth {P p N j b s H k : ℕ} {E : Finset ℕ} (d : ℕ → ℕ)
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : Index p s) (hcut : N - 3 < (b + 2) * s)
    (hfit : s + H ≤ P) (hE : ∀ h ∈ E, Even h ∧ h ≤ H)
    (hk : 0 < k) (hcard : k < #E)
    (hmark : ∀ l < k, H < 2 * (b - 2 * l) ∧ 1 < d (b - 2 * l) ∧
        d (b - 2 * l) ∣ b - 2 * l ∧ ∀ h ∈ E, d (b - 2 * l) ∣ N - h) :
    ∃ h ∈ E, ∃ i r m : ℕ, Index s i ∧ i + h ≤ P ∧ ¬ Nat.Prime (i + h) ∧
      Nat.Prime r ∧ P ≤ r ∧ m % 2 = 1 ∧ m + 2 * k ≤ b ∧ N = i + h + m * r := by
  classical
  let B := (range k).image (fun l => b - 2 * l)
  have hbB : b ∈ B := mem_image.2 ⟨0, mem_range.2 hk, by simp⟩
  have hmarkB : ∀ m ∈ B, H < 2 * m ∧ 1 < d m ∧ d m ∣ m ∧ ∀ h ∈ E, d m ∣ N - h := by
    intro m hm
    obtain ⟨l, hl, he⟩ := mem_image.1 hm
    subst m
    exact hmark l (mem_range.1 hl)
  obtain ⟨F, hFE, hsize, hF⟩ :=
    many_cofactor_drops d hf hp hb hj hN hbo hs hcut hfit hE hbB hmarkB
  have hBK : #B ≤ k := by
    unfold B
    exact le_trans card_image_le (le_of_eq (card_range k))
  have hAB := card_blockedShifts_le N s B d
  have hpos : 0 < #F := by omega
  obtain ⟨h, hh⟩ := card_pos.1 hpos
  obtain ⟨i, r, m, hi, ht, hn, hr, hp', hmo, hle, heq, hmB⟩ := hF h hh
  refine ⟨h, hFE hh, i, r, m, hi, ht, hn, hr, hp', hmo, ?_, heq⟩
  by_contra hbad
  apply hmB
  refine mem_image.2 ⟨b / 2 - m / 2, mem_range.2 (by omega), ?_⟩
  omega

/-- At the preceding rank a shift past the previous owner's index minus
three rules out every cofactor at least b, even when b is prime. -/
theorem cofactor_drop_past_owner {P p N j b h : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (he : Even h) (hfit : p + h ≤ P) (hpast : j < h + 3) :
    CofactorDrop P N p b h := by
  have hlarge := previous_prime_large hf.1 hp
  have hbound := (first_failure_previous_conditions hf hp hb).2.1
  have hp3 := hp.1.2.1
  have hj3 := hj.2.1
  have hMe : Even (N - h) := by
    obtain ⟨a, ha⟩ := hb.2.1
    obtain ⟨c, hc⟩ := he
    exact ⟨a - c, by omega⟩
  have hsucc := hf.2.2 p hp.1.1 hp3 hp.2.1 (N - h) (by omega)
  obtain ⟨i, r, m, hi, hr, hpr, heq⟩ :=
    (not_badFamily_iff_rep hp3 (show 2 * p ≤ N - h by omega) hMe).1 hsucc
  have hi3 := hi.2.1
  have hip := hi.2.2
  have heqN : N = i + h + m * r := by omega
  have hmo : m % 2 = 1 := by
    have hprod : (m * r) % 2 = 1 := by
      obtain ⟨a, ha⟩ := hMe
      have := idx_odd hi
      omega
    rw [Nat.mul_mod] at hprod
    by_contra hn
    have hz : m % 2 = 0 := by omega
    rw [hz, zero_mul, Nat.zero_mod] at hprod
    omega
  have hmb : m < b := by
    by_contra hn
    have := Nat.mul_le_mul (show b ≤ m by omega) hpr
    omega
  have hdrop : m + 2 ≤ b := by omega
  have hPr : P ≤ r := by
    by_contra hn
    have hrp := hp.2.2 r hr (by omega)
    have hmp := Nat.mul_le_mul_left m hrp
    have hbp := Nat.mul_le_mul_right p hdrop
    rw [add_mul] at hbp
    omega
  refine ⟨i, r, m, hi, by omega, ?_, hr, hPr, hmo, hdrop, heqN⟩
  intro hit
  have hidx : Index P (i + h) := ⟨hit, by omega, by omega⟩
  have hdv : r ∣ N - (i + h) := ⟨m, by rw [mul_comm r m]; omega⟩
  exact (not_lt_of_ge hPr) ((hb.2.2 _ hidx).2 r hr hdv)

/-- When the owner is three every positive even shift inside the gap
forces an interior composite witness with smaller cofactor. -/
theorem three_owner_all_shifts {P p N b : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hN : N = 3 + b * p) :
    ∀ h : ℕ, 0 < h → Even h → p + h ≤ P → CofactorDrop P N p b h := by
  have hbo : b % 2 = 1 := by
    have hprod : (b * p) % 2 = 1 := by
      obtain ⟨a, ha⟩ := hb.2.1
      omega
    rw [Nat.mul_mod] at hprod
    by_contra hn
    have hz : b % 2 = 0 := by omega
    rw [hz, zero_mul, Nat.zero_mod] at hprod
    omega
  intro h hh he hfit
  exact cofactor_drop_past_owner hf hp hb ⟨Nat.prime_three, le_rfl, hp.1.2.1⟩
    hN hbo he hfit (by omega)

#print axioms cofactor_drop_past_owner
#print axioms three_owner_all_shifts

#print axioms drop_outside_blocked
#print axioms many_cofactor_drops
#print axioms cofactor_drop_of_depth

end WilliamsonMurII
