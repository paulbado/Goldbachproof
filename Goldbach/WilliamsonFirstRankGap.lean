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

#print axioms first_rank_cofactor_jump
#print axioms previous_not_dvd_of_narrow_gap

end WilliamsonMurII
