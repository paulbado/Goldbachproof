import Goldbach.M23ReciprocalWedge

open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23TerminalDensity

noncomputable def lowCount (n : ℕ) (d x : ℝ) : ℕ := by
  classical
  exact ((Finset.range n).filter fun (j : ℕ) => ((j : ℝ)+1)*d ≤ x).card

noncomputable def terminalCount (n : ℕ) (d x : ℝ) : ℕ := by
  classical
  exact ((Finset.range n).filter fun (j : ℕ) => x < ((j : ℝ)+1)*d).card

/-- Number of grid points not exceeding a nonnegative deficit, multiplied by step. -/
theorem lowCount_bound (n : ℕ) (d x : ℝ) (hd : 0 ≤ d) (hx : 0 ≤ x) :
    d*(lowCount n d x : ℝ) ≤ min ((n : ℝ)*d) x := by
  classical
  have hwid (k : ℕ) : d*(lowCount k d x : ℝ) ≤ (k : ℝ)*d := by
    have hcard : lowCount k d x ≤ k := by
      unfold lowCount
      simpa only [Finset.card_range] using Finset.card_filter_le (Finset.range k)
        (fun j : ℕ => ((j : ℝ)+1)*d ≤ x)
    have hreal : (lowCount k d x : ℝ) ≤ (k : ℝ) := by
      exact_mod_cast hcard
    calc
      d*(lowCount k d x : ℝ) ≤ d*(k : ℝ) := mul_le_mul_of_nonneg_left hreal hd
      _ = (k : ℝ)*d := mul_comm _ _
  refine le_min (hwid n) ?_
  induction n with
  | zero =>
    simpa [lowCount] using hx
  | succ n ih =>
    by_cases hh : ((n : ℝ)+1)*d ≤ x
    · calc
        d*(lowCount (n+1) d x : ℝ) ≤ ((n+1 : ℕ) : ℝ)*d := hwid (n+1)
        _ ≤ x := by simpa [Nat.cast_add] using hh
    · have heq : lowCount (n+1) d x = lowCount n d x := by
        unfold lowCount
        apply congrArg Finset.card
        ext j
        simp only [Finset.mem_filter, Finset.mem_range]
        constructor
        · intro ⟨hj, hjp⟩
          have hne : j ≠ n := by
            intro he
            subst j
            exact hh hjp
          exact ⟨by omega, hjp⟩
        · intro ⟨hj, hjp⟩
          exact ⟨by omega, hjp⟩
      simpa [heq] using ih

/-- Exact grid layer-cake lower bound; endpoint ties belong to lowCount. -/
theorem layercake_lower (n : ℕ) (d x : ℝ) (hd : 0 ≤ d) (hx : 0 ≤ x) :
    (n : ℝ)*d - d*(terminalCount n d x : ℝ) ≤ min ((n : ℝ)*d) x := by
  classical
  have hsum : lowCount n d x + terminalCount n d x = n := by
    unfold lowCount terminalCount
    simpa only [not_le, Finset.card_range] using
      (Finset.card_filter_add_card_filter_not (s:=Finset.range n)
        (fun j : ℕ => ((j : ℝ)+1)*d ≤ x))
  have heq : (lowCount n d x : ℝ) + (terminalCount n d x : ℝ) = (n : ℝ) := by
    exact_mod_cast hsum
  calc
    (n : ℝ)*d - d*(terminalCount n d x : ℝ) = d*(lowCount n d x : ℝ) := by
      rw [← heq]
      ring
    _ ≤ min ((n : ℝ)*d) x := lowCount_bound n d x hd hx

/-- Algebra of the high-center density transfer, separate from analytic hypotheses. -/
theorem density_of_budget (m h s K D B lo : ℝ)
    (hc : m ≤ h+s) (hpos : 0 < K-1+D)
    (hlo : (K-1+D)*s-B*m ≤ lo) (hup : lo ≤ m/2) :
    (1-(1/2+B)/(K-1+D))*m ≤ h := by
  have hs : s ≤ (1/2+B)*m/(K-1+D) := by
    apply (le_div_iff₀ hpos).2
    nlinarith [hlo, hup]
  calc
    (1-(1/2+B)/(K-1+D))*m = m-(1/2+B)*m/(K-1+D) := by ring
    _ ≤ h := by linarith

theorem charge_constant :
    (1:ℚ) - (1/2+(500/29)*((3/200)^2/(2*(1-3/200))*(129/128)))/
      (5/3-1+3/200) = 39418513/149543488 := by norm_num

theorem weight_constant :
    (1524/10000 : ℚ) < 4*(39418513/149543488 : ℚ)^3/(6932/10000 : ℚ)^2 := by norm_num

theorem localized_constant_a :
    (1/10^7 : ℚ) < 4*(25/10000 : ℚ)^3/(6932/10000 : ℚ)^2 := by norm_num

theorem localized_constant_b :
    (1/10^10 : ℚ) < 4*(27/100000 : ℚ)^3/(6932/10000 : ℚ)^2 := by norm_num

#print axioms lowCount_bound
#print axioms layercake_lower
#print axioms density_of_budget
#print axioms charge_constant
#print axioms weight_constant
#print axioms localized_constant_a
#print axioms localized_constant_b

end Goldbach.M23TerminalDensity
