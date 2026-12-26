import Mathlib

namespace WilliamsonPacking

/-- Start with two distinguished items in opposite boxes. Zero padding is allowed. -/
inductive Split : List ℝ → ℝ → ℝ → Prop where
  | start (x y : ℝ) : Split [x,y] x y
  | putLeft {xs : List ℝ} {a b : ℝ} (w : ℝ) : Split xs a b → Split (w :: xs) (w+a) b
  | putRight {xs : List ℝ} {a b : ℝ} (w : ℝ) : Split xs a b → Split (w :: xs) a (w+b)

theorem mass {xs : List ℝ} {a b : ℝ} (p : Split xs a b) : xs.sum = a + b := by
  induction p with
  | start x y => simp
  | putLeft w _ ih => rw [List.sum_cons, ih]; ring
  | putRight w _ ih => rw [List.sum_cons, ih]; ring

theorem fill {xs : List ℝ} {a b h g : ℝ} (p : Split xs a b)
    (ha : a ≤ h) (hb : b ≤ h) (ys : List ℝ)
    (bounded : ∀ w ∈ ys, 0 ≤ w ∧ w ≤ g)
    (budget : ys.sum + xs.sum ≤ 2*h - g) :
    ∃ u v, Split (ys ++ xs) u v ∧ u ≤ h ∧ v ≤ h := by
  induction ys with
  | nil => exact ⟨a, b, p, ha, hb⟩
  | cons w ws ih =>
    have hw := bounded w (by simp)
    rw [List.sum_cons] at budget
    obtain ⟨u,v,hp,hu,hv⟩ := ih
      (fun z hz => bounded z (List.mem_cons_of_mem w hz)) (by linarith [hw.1])
    have he := mass hp
    rw [List.sum_append] at he
    rcases le_total u v with huv | hvu
    · exact ⟨w+u, v, Split.putLeft w hp, by linarith [hw.2], hv⟩
    · exact ⟨u, w+v, Split.putRight w hp, hu, by linarith [hw.2]⟩

/-- Pack the intermediate factors, then the small factors. -/
theorem two_stages (x y h g : ℝ) (mid small : List ℝ)
    (hx : x ≤ h) (hy : y ≤ h)
    (hm : ∀ w ∈ mid, 0 ≤ w ∧ w ≤ h/2)
    (hs : ∀ w ∈ small, 0 ≤ w ∧ w ≤ g)
    (first : mid.sum + (x+y) ≤ 3*h/2)
    (second : small.sum + (mid.sum + (x+y)) ≤ 2*h-g) :
    ∃ u v, Split (small ++ (mid ++ [x,y])) u v ∧ u ≤ h ∧ v ≤ h := by
  obtain ⟨a,b,p,ha,hb⟩ := fill (Split.start x y) hx hy mid hm
    (by simp only [List.sum_cons, List.sum_nil, add_zero]; linarith)
  exact fill p ha hb small hs (by simpa only [List.sum_append, List.sum_cons,
    List.sum_nil, add_zero] using second)

theorem pair_cap (x y z h : ℝ) (hx : h/2 < x) (hy : h/2 < y)
    (hz : h/2 < z) (bound : x+y+z ≤ 3*h/2) : False := by linarith

#print axioms mass
#print axioms fill
#print axioms two_stages
#print axioms pair_cap
end WilliamsonPacking
