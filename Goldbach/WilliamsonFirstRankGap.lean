import Goldbach.WilliamsonFirstHeight
import Goldbach.WilliamsonCofactorDrop

/-! # A pointwise exclusion at the first failing rank

A smaller prime rank strictly below the previous owner's index needs a
strictly larger odd cofactor. If p divides N, this rules out an explicit
interval of heights at every narrow preceding prime gap. -/

namespace WilliamsonMurII

theorem first_rank_cofactor_jump {P p N j b s : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (_hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : Index p s) (hsj : s < j) :
    (b + 2) * s + 3 ≤ N := by
  have hpP := hp.2.1
  have hsp := hs.2.2
  have hp3 := hp.1.2.1
  have hbound := (first_failure_previous_conditions hf hp hb).2.1
  obtain ⟨i, r, hi, hr, hsr, hrP, m, hm⟩ :=
    first_failure_rank_chain hf hb hs.1 hs.2.1 (by omega) (by omega)
  have hrp := hp.2.2 r hr hrP
  have hi3 := hi.2.1
  have his := hi.2.2
  have hie : Index P i := ⟨hi.1, hi3, by omega⟩
  have hmo : m % 2 = 1 := by
    have ho := compl_odd hb hie
    rw [hm, Nat.mul_mod] at ho
    by_contra hn
    have hz : m % 2 = 0 := by omega
    rw [hz, mul_zero, Nat.zero_mod] at ho
    omega
  rw [mul_comm r m] at hm
  have hbm : b < m := by
    by_contra hn
    have := Nat.mul_le_mul (show m ≤ b by omega) hrp
    omega
  have := Nat.mul_le_mul (show b + 2 ≤ m by omega) hsr
  omega

/-- A direct exclusion. No assumptions on prime distribution or on the number
of deficits enter. The previous prime p cannot divide the bad height. -/
theorem previous_not_dvd_of_narrow_gap {P p N s : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hs : Index p s) (hsp : s < p)
    (hgap : (N + p) * (p - s) < p * (p + 3)) :
    ¬ p ∣ N := by
  intro hd
  obtain ⟨b, j, hj, _, hbo, hN⟩ :=
    previous_rank_odd_data (first_failure_previous_conditions hf hp hb) hb
  have hjp := hj.2.2
  have hj3 := hj.2.1
  have hpj : p ∣ j := by
    have h := Nat.dvd_sub hd (dvd_mul_left p b)
    rwa [show N - b * p = j by omega] at h
  have hjeq : j = p := le_antisymm hjp (Nat.le_of_dvd (by omega) hpj)
  subst j
  have hjump := first_rank_cofactor_jump hf hp hb hj hN hbo hs hsp
  have hlow : p + 3 ≤ (b + 2) * (p - s) := by
    rw [Nat.mul_sub_left_distrib]
    rw [add_mul] at hjump
    rw [add_mul, add_mul]
    omega
  have hmul := Nat.mul_le_mul_left p hlow
  rw [← mul_assoc, show p * (b + 2) = N + p by rw [hN]; ring] at hmul
  exact (not_lt_of_ge hmul) hgap

/-- The predecessor p cannot witness success at s when p divides N.
The prime immediately below p is therefore forced to have the precise
positive least residue as its owner, with no exceptional zero residue. -/
theorem second_owner_of_dvd {P p N s : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hs : PreviousPrime s p) (hd : p ∣ N) :
    Index s (1 + (N - 1) % s) := by
  have hsp := hs.2.1
  have hpP := hp.2.1
  have hs3 := hs.1.2.1
  have hPN := hb.1
  obtain ⟨i, r, hi, hr, hsr, hrP, hri⟩ :=
    first_failure_rank_chain hf hb hs.1.1 hs3 (by omega) (by omega)
  have hi3 := hi.2.1
  have his := hi.2.2
  have hrp := hp.2.2 r hr hrP
  have hlt : r < p := by
    by_contra hn
    have he : r = p := by omega
    rw [he] at hri
    have hpi := Nat.dvd_sub hd hri
    rw [Nat.sub_sub_self (by omega : i ≤ N)] at hpi
    have := Nat.le_of_dvd (show 0 < i by omega) hpi
    omega
  have hrs := hs.2.2 r hr hlt
  have he : r = s := by omega
  rw [he] at hri
  obtain ⟨m, hm⟩ := hri
  have heq : N - 1 = i - 1 + s * m := by omega
  rw [heq, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (by omega : i - 1 < s),
    show 1 + (i - 1) = i by omega]
  exact hi

/-- The whole top interval of possible owners is excluded. The index j is
not assumed equal to p. -/
theorem first_owner_le_of_gap {P p N j b s : ℕ}
    (hf : FirstFailure P) (hp : PreviousPrime p P) (hb : BadFamily P N)
    (hj : Index p j) (hN : N = j + b * p) (hbo : b % 2 = 1)
    (hs : Index p s) (hgap : (N + 2 * p) * (p - s) < p * (p + 3)) :
    j ≤ s := by
  by_contra hn
  have hjp := hj.2.2
  have hjump := first_rank_cofactor_jump hf hp hb hj hN hbo hs (by omega)
  have hlow : p + 3 ≤ (b + 2) * (p - s) := by
    rw [Nat.mul_sub_left_distrib]
    rw [add_mul] at hjump
    rw [add_mul, add_mul]
    omega
  have hmul := Nat.mul_le_mul_left p hlow
  rw [← mul_assoc] at hmul
  have hbase : p * (b + 2) ≤ N + 2 * p := by
    rw [mul_add, mul_comm p b, mul_comm p 2]
    omega
  exact (not_lt_of_ge (le_trans hmul (Nat.mul_le_mul_right (p - s) hbase))) hgap

/-- An integer-only sufficient condition, suitable for a table of prime gaps. -/
theorem scaled_gap_test {P p N s : ℕ} (hp : PreviousPrime p P)
    (hclose : 99 * P ≤ 100 * p) (hhigh : 100 * P ≤ N)
    (hwidth : 20 * N * (p - s) ≤ 19 * P * P) :
    (N + 2 * p) * (p - s) < p * (p + 3) := by
  have hlt := hp.2.1
  have hp3 := hp.1.2.1
  have h1 : 100 * (N + 2 * p) ≤ 102 * N := by omega
  have h2 := Nat.mul_le_mul_right (p - s) h1
  have h3 := Nat.mul_le_mul hclose hclose
  have h4 : 0 < p := by omega
  nlinarith only [h2, h3, hwidth, h4, Nat.zero_le (P * P)]

#print axioms first_owner_le_of_gap
#print axioms scaled_gap_test
#print axioms second_owner_of_dvd

#print axioms first_rank_cofactor_jump
#print axioms previous_not_dvd_of_narrow_gap

end WilliamsonMurII
