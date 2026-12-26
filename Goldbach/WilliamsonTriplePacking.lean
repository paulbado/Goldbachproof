import Mathlib

namespace WilliamsonTriplePacking

/-- A constructive certificate of the two final loads. -/
inductive Pack (h : ℝ) : ℝ → ℝ → List ℝ → Prop where
  | done {a b} : a ≤ h → b ≤ h → Pack h a b []
  | left {a b w xs} : Pack h (a+w) b xs → Pack h a b (w :: xs)
  | right {a b w xs} : Pack h a (b+w) xs → Pack h a b (w :: xs)

theorem tail_pack {K h : ℝ} (xs : List ℝ)
    (hw : ∀ w ∈ xs, 0 ≤ w ∧ w ≤ 2*h-K)
    (a b : ℝ) (ha : a ≤ h) (hb : b ≤ h) (hs : a+b+xs.sum ≤ K) :
    Pack h a b xs := by
  induction xs generalizing a b with
  | nil => exact Pack.done ha hb
  | cons w xs ih =>
    have hw' := hw w (by simp)
    have ht : ∀ z ∈ xs, 0 ≤ z ∧ z ≤ 2*h-K :=
      fun z hz => hw z (List.mem_cons_of_mem w hz)
    have hn : 0 ≤ xs.sum := List.sum_nonneg (fun z hz => (ht z hz).1)
    rw [List.sum_cons] at hs
    rcases le_total a b with hle | hle
    · exact Pack.left (ih ht (a+w) b (by linarith [hw'.2]) hb (by linarith))
    · exact Pack.right (ih ht a (b+w) ha (by linarith [hw'.2]) (by linarith))

/-- Put the largest and fourth largest together, with zero padding allowed. -/
theorem fourth_pack {K h a b c d : ℝ} (xs : List ℝ)
    (hw : ∀ w ∈ xs, 0 ≤ w ∧ w ≤ 2*h-K)
    (hbc : b+c ≤ h) (hres : K-h ≤ b+c)
    (hs : a+b+c+d+xs.sum ≤ K) :
    Pack h (a+d) (b+c) xs := by
  have hn : 0 ≤ xs.sum := List.sum_nonneg (fun z hz => (hw z hz).1)
  exact tail_pack xs hw _ _ (by linarith) hbc (by linarith)

theorem cutoff {K : ℝ} (hk : 5/3 ≤ K) :
    let h : ℝ := 999999/1000000
    let t := K-4/3+1/100000
    K < 5*t ∧ K-h < 2*t := by
  dsimp
  constructor <;> linarith

/-- The largest of five atoms plus the whole remainder bounds any parent
with at most one of these atoms. -/
theorem five_atoms {K a b c d e x V : ℝ}
    (hk : a+b+c+d+e+x = K) (hbc : c ≤ b) (hbd : d ≤ b) (hbe : e ≤ b)
    (hs : a+b+x < V) : a+x < (4*V-K)/3 := by
  linarith

/-- Put the residual next to the most unequal pair in the mixed mean. -/
theorem four_atoms {K h a b c r x : ℝ}
    (hk : a+b+c+r+x = K) (hh : K < 2*h)
    (ha : h < a+r) (hb : r ≤ b) (hc : r ≤ c) : x+r < a := by
  linarith

theorem mixed_pair (a r x H : ℝ) (hg : x+r ≤ a) :
    min a (H-a) + min r (H-r) + x ≤ H := by
  linarith [min_le_right a (H-a), min_le_left r (H-r)]

#print axioms tail_pack
#print axioms fourth_pack
#print axioms cutoff
#print axioms five_atoms
#print axioms four_atoms
#print axioms mixed_pair
end WilliamsonTriplePacking
