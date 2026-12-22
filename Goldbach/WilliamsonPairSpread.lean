import Mathlib

/-!
Finite part of the asymmetric pair estimate. In a nonempty row each base
except the maximum contributes its coordinate to the selected pairs.
The analytic bound on the mass of a cell is an explicit hypothesis.
-/

namespace WilliamsonPairSpread

open Finset

theorem row_charge {α : Type*} [DecidableEq α] (s : Finset α)
    (t : α → ℝ) (a : α) (ha : a ∈ s) (ht : t a ≤ 1) :
    ∑ i ∈ s, t i ≤ 1 + ∑ i ∈ s.erase a, t i := by
  rw [← Finset.add_sum_erase s t ha]
  linarith

theorem packing {α β : Type*} (rows : Finset α) (cells : Finset β)
    (y charge : α → ℝ) (mass : β → ℝ) (escape cap : ℝ)
    (hr : ∀ i ∈ rows, y i ≤ 1 + charge i)
    (hs : ∑ i ∈ rows, charge i ≤ escape + ∑ c ∈ cells, mass c)
    (hc : ∀ c ∈ cells, mass c ≤ cap) :
    ∑ i ∈ rows, y i ≤ (rows.card : ℝ) + escape + (cells.card : ℝ) * cap := by
  have hy := Finset.sum_le_sum hr
  have hm := Finset.sum_le_sum hc
  rw [Finset.sum_add_distrib] at hy
  simp only [Finset.sum_const, nsmul_eq_mul, mul_one] at hy hm
  linarith

/-- Endpoint conversion after normalization. The variable area is
    the number of selected cells times (log 2 / log P)^2. -/
theorem endpoint (total baseline escape area loss : ℝ)
    (hs : 7 / 6 - loss ≤ total)
    (hb : baseline ≤ 1 + loss)
    (hp : total ≤ baseline + escape + 288 * area + loss) :
    1 ≤ 1728 * area + 6 * escape + 18 * loss := by
  linarith

#print axioms row_charge
#print axioms packing
#print axioms endpoint

/-- The three-base estimate only needs a lower bound for each weight. -/
theorem three_charge (x y z k s f g : ℝ) (hx : 1/2 < x) (hy : 1/2 < y)
    (hk : x + y + z ≤ k) (hs : s ≤ k) (hf : k-s ≤ f) (hg : k-s ≤ g) :
    x + y + z ≤ s + x*f + y*g := by
  have hxy : 0 ≤ x+y-1 := by linarith
  have hx' : 0 ≤ x := by linarith
  have hy' : 0 ≤ y := by linarith
  nlinarith [mul_nonneg hxy (sub_nonneg.mpr hs),
    mul_nonneg hx' (sub_nonneg.mpr hf), mul_nonneg hy' (sub_nonneg.mpr hg)]

/-- Rational certificate for Section 8, with an explicit error allowance. -/
theorem clipped_endpoint (area loss : ℝ)
    (hp : 487877 / 2822700 ≤ 228 * area + loss +
      (29232 / 125 - 228)^3 / 6 * (1 / (64 * (345 + 64)) + 1 / (44 * (1900 + 44)))) :
    228 * (3 / 4000) + 17 / 100000 ≤ 228 * area + loss := by
  norm_num at hp ⊢
  linarith

#print axioms three_charge
#print axioms clipped_endpoint

end WilliamsonPairSpread
