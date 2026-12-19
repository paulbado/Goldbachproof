import Goldbach.WilliamsonFirstHeight
import Goldbach.WilliamsonShiftedRows
import Goldbach.WilliamsonTopRows

/-! # A forced decrease of the odd cofactor at a translated row

Only the first failing rank is needed. The assumption on a smaller prime s
places all possible witnesses of rank s below the next odd cofactor.
Two shifts at distance 2d exclude the old cofactor at least once. -/

namespace WilliamsonMurII

/-- An interior translated prime row whose complement has a large prime
factor and whose odd cofactor has fallen by at least two. -/
def CofactorDrop (P N s b h : ℕ) : Prop :=
  ∃ i r m : ℕ, Index s i ∧ i + h ≤ P ∧ ¬ Nat.Prime (i + h) ∧
    Nat.Prime r ∧ P ≤ r ∧ m % 2 = 1 ∧ m + 2 ≤ b ∧ N = i + h + m * r

/-- If a divisor d > 1 of b divides the shifted height, a witness with
cofactor b must have prime index exactly d. -/
theorem shifted_drop_or_index {P p N j b s d h : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : Index p s) (hcut : N - 3 < (b + 2) * s)
    (hd : 1 < d) (hdb : d ∣ b) (he : Even h) (hfit : s + h ≤ P)
    (hdiv : d ∣ N - h) :
    CofactorDrop P N s b h ∨ ∃ r : ℕ, N = h + d + b * r := by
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
  by_cases hsame : m = b
  · right
    rw [hsame] at heq
    have hdi : d ∣ i := by
      have hd' := Nat.dvd_sub hdiv (dvd_mul_of_dvd_left hdb r)
      rwa [show N - h - b * r = i by omega] at hd'
    have hedi := (Nat.dvd_prime hi.1).1 hdi
    exact ⟨r, by omega⟩
  · have hdrop : m + 2 ≤ b := by omega
    have hPr : P ≤ r := by
      by_contra hn
      have hrp := hp.2.2 r hr (by omega)
      have hmp := Nat.mul_le_mul_left m hrp
      have hbp := Nat.mul_le_mul_right p hdrop
      rw [add_mul] at hbp
      omega
    left
    refine ⟨i, r, m, hi, by omega, ?_, hr, hPr, hmo, hdrop, heqN⟩
    intro hit
    have hidx : Index P (i + h) := ⟨hit, by omega, by omega⟩
    have hdv : r ∣ N - (i + h) := ⟨m, by rw [mul_comm r m]; omega⟩
    exact (not_lt_of_ge hPr) ((hb.2.2 _ hidx).2 r hr hdv)

/-- At most one of the two shifted heights can retain cofactor b.
No lower bound for primes in short intervals is used. -/
theorem two_shifts_force_drop {P p N j b s d h : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : Index p s) (hcut : N - 3 < (b + 2) * s)
    (hd : 1 < d) (hdb : d ∣ b) (hsmall : 2 * d < b)
    (he : Even h) (hfit : s + (h + 2 * d) ≤ P) (hdiv : d ∣ N - h) :
    CofactorDrop P N s b h ∨ CofactorDrop P N s b (h + 2 * d) := by
  have he' : Even (h + 2 * d) := by
    obtain ⟨k, hk⟩ := he
    exact ⟨k + d, by omega⟩
  have hd' : d ∣ N - (h + 2 * d) := by
    rw [← Nat.sub_sub]
    exact Nat.dvd_sub hdiv (dvd_mul_left d 2)
  rcases shifted_drop_or_index hf hp hb hj hN hbo hs hcut hd hdb he (by omega) hdiv with
    hw | ⟨r, hr⟩
  · exact Or.inl hw
  rcases shifted_drop_or_index hf hp hb hj hN hbo hs hcut hd hdb he' hfit hd' with
    hw | ⟨r', hr'⟩
  · exact Or.inr hw
  have hdif : b ∣ 2 * d := by
    have hdv := Nat.dvd_sub (dvd_mul_right b r) (dvd_mul_right b r')
    rwa [show b * r - b * r' = 2 * d by omega] at hdv
  have := Nat.le_of_dvd (show 0 < 2 * d by omega) hdif
  omega

/-- A short interval of permitted shifts always provides a suitable pair.
The conclusion is internal to [3,P]. The shift is strictly positive. -/
theorem interior_cofactor_drop {P p N j b s d : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : Index p s) (hcut : N - 3 < (b + 2) * s)
    (hd : 1 < d) (hdb : d ∣ b) (hsmall : 2 * d < b) (hfit : s + 4 * d ≤ P + 2) :
    ∃ h, 0 < h ∧ h < 4 * d ∧ Even h ∧ d ∣ N - h ∧ CofactorDrop P N s b h := by
  obtain ⟨k, hk⟩ := hb.2.1
  let a := k % d
  have ha : a < d := Nat.mod_lt k (by omega)
  have he : Even (2 * a) := ⟨a, by omega⟩
  have hdiv : d ∣ N - 2 * a := by
    have hka : a + d * (k / d) = k := Nat.mod_add_div k d
    refine ⟨2 * (k / d), ?_⟩
    rw [mul_left_comm d 2]
    omega
  rcases two_shifts_force_drop hf hp hb hj hN hbo hs hcut hd hdb hsmall he
      (by omega) hdiv with hw | hw
  · refine ⟨2 * a, ?_, by omega, he, hdiv, hw⟩
    obtain ⟨i, r, m, hi, _, hn, _⟩ := hw
    by_contra hz
    have heq : i + 2 * a = i := by omega
    rw [heq] at hn
    exact hn hi.1
  · refine ⟨2 * a + 2 * d, by omega, by omega, ⟨a + d, by omega⟩, ?_, hw⟩
    rw [← Nat.sub_sub]
    exact Nat.dvd_sub hdiv (dvd_mul_left d 2)

#print axioms shifted_drop_or_index
#print axioms two_shifts_force_drop
#print axioms interior_cofactor_drop

end WilliamsonMurII
