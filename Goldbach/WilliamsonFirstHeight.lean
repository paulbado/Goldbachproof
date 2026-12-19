import Goldbach.WilliamsonSmallRanks
import Goldbach.WilliamsonDual

/-! # First rank and first height

A witness can be selected first by rank and then by height at that rank.
The resulting reduction admits restrictions coming from both minimalities.
It does not assert that either wall is closed. -/

namespace WilliamsonMurII

/-- The least bad height at a fixed rank. -/
def FirstHeight (P N : ℕ) : Prop :=
  BadFamily P N ∧ ∀ M, M < N → ¬ BadFamily P M

/-- Any bad family at a prime rank at least five yields a first failing rank
and a least bad height there. The height bound comes from the deficit budget.
The new height is only required to decrease if the rank stays the same. -/
theorem exists_first_failure_height {R H : ℕ} (hR : Nat.Prime R) (h5 : 5 ≤ R)
    (hb : BadFamily R H) :
    ∃ P p N, 5 ≤ P ∧ P ≤ R ∧ (P = R → N ≤ H) ∧ FirstFailure P ∧
      PreviousRankConditions p P N ∧ FirstHeight P N ∧ N ≤ P + deficitBudget P 1 := by
  classical
  have hex : ∃ S, Nat.Prime S ∧ 5 ≤ S ∧ ∃ M, BadFamily S M :=
    ⟨R, hR, h5, H, hb⟩
  let P := Nat.find hex
  have hPR : P ≤ R := Nat.find_min' hex ⟨hR, h5, H, hb⟩
  have hspec : Nat.Prime P ∧ 5 ≤ P ∧ ∃ M, BadFamily P M := Nat.find_spec hex
  obtain ⟨hP, hP5, hsome⟩ := hspec
  have hf : FirstFailure P := by
    refine ⟨hP, hsome, fun q hq hq3 hqP M hM hb' => ?_⟩
    rcases Nat.lt_or_ge q 5 with h | h
    · have : q = 3 ∨ q = 4 := by omega
      rcases this with rfl | rfl
      · exact no_badFamily_three hM hb'
      · exact absurd hq (by norm_num)
    · exact Nat.find_min hex hqP ⟨hq, h, M, hb'⟩
  let N := Nat.find hsome
  have hfirst : FirstHeight P N :=
    ⟨Nat.find_spec hsome, fun _ hlt => Nat.find_min hsome hlt⟩
  have hsame : P = R → N ≤ H := by
    intro heq
    exact Nat.find_min' hsome (show BadFamily P H by rw [heq]; exact hb)
  set p := Nat.findGreatest Nat.Prime (P - 1)
  have hp3 : 3 ≤ p := Nat.le_findGreatest (by omega) Nat.prime_three
  have hpp : Nat.Prime p := Nat.findGreatest_spec (m := 3) (by omega) Nat.prime_three
  have hpP : p < P := by have := Nat.findGreatest_le (P := Nat.Prime) (P - 1); omega
  have hprev : PreviousPrime p P :=
    ⟨⟨hpp, hp3, le_of_lt hpP⟩, hpP, fun q hq hqP => Nat.le_findGreatest (by omega) hq⟩
  exact ⟨P, p, N, hP5, hPR, hsame, hf, first_failure_previous_conditions hf hprev hfirst.1,
    hfirst, badFamily_height_le_budget hP (by omega) hfirst.1⟩

/-- Each positive even shift in the indicated range exposes a row with a prime
factor at least P. Its translated index must be composite or beyond the cutoff.
The translation also retains the exact common height and the positive cofactor. -/
theorem firstHeight_shift {P N h : ℕ} (hP : 3 ≤ P) (hf : FirstHeight P N)
    (hh : 0 < h) (he : Even h) (hsize : 2 * P + h ≤ N) :
    ∃ j r m, Index P j ∧ Nat.Prime r ∧ P ≤ r ∧ 0 < m ∧
      j + h + m * r = N ∧ (¬ Nat.Prime (j + h) ∨ P < j + h) := by
  have hMe : Even (N - h) := by
    obtain ⟨a, ha⟩ := hf.1.2.1
    obtain ⟨b, hb⟩ := he
    exact ⟨a - b, by omega⟩
  obtain ⟨j, r, m, hj, hr, hPr, heq⟩ :=
    (not_badFamily_iff_rep hP (show 2 * P ≤ N - h by omega) hMe).1 (hf.2 (N - h) (by omega))
  have hj3 := hj.2.1
  have hjP := hj.2.2
  have hpos : 0 < m := by
    by_contra hzero
    have : m = 0 := by omega
    rw [this, zero_mul] at heq
    omega
  refine ⟨j, r, m, hj, hr, hPr, hpos, by omega, ?_⟩
  by_cases ht : Nat.Prime (j + h)
  · right
    by_contra hle
    have hidx : Index P (j + h) := ⟨ht, by omega, by omega⟩
    have hd : r ∣ N - (j + h) := ⟨m, by rw [mul_comm r m]; omega⟩
    exact (not_lt_of_ge hPr) ((hf.1.2.2 _ hidx).2 r hr hd)
  · exact Or.inl ht

/-- A first-height obstruction after the same small-rank and Wall I hypotheses
as in goldbach_of_walls_prev. Additional filters may be proved on this witness. -/
theorem firstHeight_obstruction {P₀ R H : ℕ} (hI : WallIAt P₀)
    (hsmall : ∀ P p N, Nat.Prime P → 5 ≤ P → P < P₀ →
      PreviousRankConditions p P N → N ≤ P + deficitBudget P 1 → ¬ BadFamily P N)
    (hR : Nat.Prime R) (h5 : 5 ≤ R) (hb : BadFamily R H) :
    ∃ P p N, P₀ ≤ P ∧ 5 ≤ P ∧ P ≤ R ∧ (P = R → N ≤ H) ∧ FirstFailure P ∧
      PreviousRankConditions p P N ∧ FirstHeight P N ∧ MultipleDeficits P N ∧
      N ≤ P + deficitBudget P 1 := by
  obtain ⟨P, p, N, hP5, hPR, hsame, hf, hprc, hfirst, hbound⟩ :=
    exists_first_failure_height hR h5 hb
  have hP₀ : P₀ ≤ P := le_of_not_gt fun hlt =>
    hsmall P p N hf.1 hP5 hlt hprc hbound hfirst.1
  have hII : MultipleDeficits P N := by
    by_contra hn
    exact hI P p N hP₀ hP5 hf.1 hprc hfirst.1 hn
  exact ⟨P, p, N, hP₀, hP5, hPR, hsame, hf, hprc, hfirst, hII, hbound⟩

/-- For the final reduction it suffices to exclude multiple deficits at a first
rank and its least bad height. This does not prove the stronger WallIIAt P₀. -/
theorem goldbach_of_firstHeight (P₀ : ℕ) (hI : WallIAt P₀)
    (hII : ∀ P p N, P₀ ≤ P → 5 ≤ P → FirstFailure P → PreviousRankConditions p P N →
      FirstHeight P N → MultipleDeficits P N → False)
    (hsmall : ∀ P p N, Nat.Prime P → 5 ≤ P → P < P₀ →
      PreviousRankConditions p P N → N ≤ P + deficitBudget P 1 → ¬ BadFamily P N) :
    ∀ H, 8 ≤ H → Even H → GoldbachAt H := by
  refine goldbach_of_walls_prev P₀ hI ?_ hsmall
  intro R _ H _ h5 hR _ hb _
  obtain ⟨P, p, N, hP₀, hP5, -, -, hf, hprc, hfirst, hdef, -⟩ :=
    firstHeight_obstruction hI hsmall hR h5 hb
  exact hII P p N hP₀ hP5 hf hprc hfirst hdef

#print axioms exists_first_failure_height
#print axioms firstHeight_shift
#print axioms firstHeight_obstruction
#print axioms goldbach_of_firstHeight

end WilliamsonMurII
