import Mathlib

/-! # A row majorant for the original weighted sum of prime pairs

The inputs x,y,z are base-P logarithms of large factors and B,C,D
are the amounts charged for selected smaller factors on the same row.
The proof uses the budget for each factor separately. It makes no claim
about the distribution of the primes or the number of exceptional heights.
-/

namespace WilliamsonMurII.PairCharge

noncomputable section

def rate : ℝ := 2671 / 2000

def single (K t : ℝ) : ℝ := max 0 (1 - rate * (K - t))

def pair (K x y : ℝ) : ℝ :=
  max (1 / 3) (1 - rate * (K - x - y) - single K x - single K y)

def base (K t : ℝ) : ℝ :=
  max (1 / 6) (1 / 2 + rate * (t - K / 2) - single K t)

def pivot (K : ℝ) : ℝ := K / 2 - 1 / (3 * rate)

def lowSlope (K t : ℝ) : ℝ := max 0 (1 / 3 - base K t) / t

def highSlope (K t : ℝ) : ℝ := 1 / (6 * min t (pivot K))

def charge (K : ℝ) (d : ℝ → ℝ) (t B : ℝ) : ℝ :=
  base K t + d t * (K - 2 * t - B)

/-- The same three constraints suffice for both choices of slope. -/
def Allowed (K : ℝ) (d : ℝ → ℝ) (t : ℝ) : Prop :=
  0 ≤ d t ∧ d t * t ≤ base K t ∧ 1 / 3 ≤ base K t + d t * t

private theorem base_mono {K x y : ℝ} (h : x ≤ y) : base K x ≤ base K y := by
  apply max_le_max le_rfl
  unfold single rate
  rcases le_total 0 (1 - 2671 / 2000 * (K - y)) with hy | hy
  · rw [max_eq_right hy]
    linarith [le_max_right (0 : ℝ) (1 - 2671 / 2000 * (K - x))]
  · rw [max_eq_left hy]
    linarith [le_max_left (0 : ℝ) (1 - 2671 / 2000 * (K - x))]

theorem low_allowed (K t : ℝ) (ht : 0 < t) : Allowed K (lowSlope K) t := by
  have h : (1 : ℝ) / 6 ≤ base K t := le_max_left _ _
  have he : lowSlope K t * t = max 0 (1 / 3 - base K t) :=
    div_mul_cancel₀ _ ht.ne'
  refine ⟨div_nonneg (le_max_left _ _) ht.le, ?_, ?_⟩
  · rw [he]
    exact max_le (by linarith) (by linarith)
  · rw [he]
    linarith [le_max_right (0 : ℝ) (1 / 3 - base K t)]

theorem low_anti (K x y : ℝ) (hx : 0 < x) (hxy : x ≤ y) :
    lowSlope K y ≤ lowSlope K x := by
  unfold lowSlope
  rw [div_le_div_iff₀ (hx.trans_le hxy) hx]
  have hm : max 0 (1 / 3 - base K y) ≤ max 0 (1 / 3 - base K x) :=
    max_le_max le_rfl (sub_le_sub_left (base_mono hxy) _)
  exact mul_le_mul hm hxy hx.le (le_max_left _ _)

private theorem pivot_lower {K : ℝ} (hK : 5 / 3 ≤ K) : 1 / 2 < pivot K := by
  unfold pivot rate
  linarith

theorem high_allowed (K t : ℝ) (hK : 5 / 3 ≤ K) (ht : 0 < t) (hu : t ≤ 1) :
    Allowed K (highSlope K) t := by
  have hp := pivot_lower hK
  have h : (1 : ℝ) / 6 ≤ base K t := le_max_left _ _
  have hd : 0 < 6 * min t (pivot K) := by
    have hp' : 0 < pivot K := by linarith
    positivity
  refine ⟨div_nonneg (by norm_num) hd.le, ?_⟩
  rcases le_total t (pivot K) with htp | htp
  · have he : highSlope K t * t = 1 / 6 := by
      unfold highSlope
      rw [min_eq_left htp]
      field_simp
    rw [he]
    constructor <;> linarith
  · have he : highSlope K t * pivot K = 1 / 6 := by
      unfold highSlope
      rw [min_eq_right htp]
      have : 0 < pivot K := by linarith
      field_simp
    have hd' : 0 ≤ highSlope K t := div_nonneg (by norm_num) hd.le
    have hs : highSlope K t ≤ 1 / 3 := by
      unfold highSlope
      rw [min_eq_right htp]
      apply (div_le_iff₀ (by linarith : 0 < 6 * pivot K)).2
      linarith
    constructor
    · have hb : 1 / 2 + rate * (t - K / 2) - single K t ≤ base K t :=
        le_max_right _ _
      have hh := mul_le_mul_of_nonneg_right hs (sub_nonneg.mpr htp)
      unfold single at hb
      rcases le_total 0 (1 - rate * (K - t)) with hw | hw
      · rw [max_eq_right hw] at hb
        have h1 := mul_le_mul_of_nonneg_right hs ht.le
        unfold rate at hb
        linarith
      · rw [max_eq_left hw] at hb
        unfold pivot rate at hh he htp
        unfold rate at hb
        linarith
    · linarith [mul_le_mul_of_nonneg_left htp hd']

theorem high_anti (K x y : ℝ) (hK : 5 / 3 ≤ K) (hx : 0 < x) (hxy : x ≤ y) :
    highSlope K y ≤ highSlope K x := by
  have hp : 0 < pivot K := by linarith [pivot_lower hK]
  exact one_div_le_one_div_of_le (by positivity : 0 < 6 * min x (pivot K))
    (mul_le_mul_of_nonneg_left (min_le_min hxy le_rfl) (by norm_num))

theorem single_majorant {K x B : ℝ} {d : ℝ → ℝ} (hx : Allowed K d x)
    (hb : B ≤ K - x) : 0 ≤ charge K d x B := by
  unfold charge
  linarith [hx.2.1, mul_le_mul_of_nonneg_left hb hx.1]

theorem pair_majorant {K x y B C : ℝ} {d : ℝ → ℝ}
    (hx : Allowed K d x) (hy : Allowed K d y)
    (hxy : x ≤ y) (hd : d y ≤ d x)
    (hb : B ≤ K - x - y) (hc : C ≤ K - x - y) :
    pair K x y ≤ charge K d x B + charge K d y C := by
  have h : base K x + base K y ≤ charge K d x B + charge K d y C := by
    unfold charge
    linarith [mul_le_mul_of_nonneg_left hb hx.1, mul_le_mul_of_nonneg_left hc hy.1,
      mul_nonneg (sub_nonneg.mpr hd) (sub_nonneg.mpr hxy)]
  apply le_trans _ h
  apply max_le
  · have h1 : (1 : ℝ) / 6 ≤ base K x := le_max_left _ _
    have h2 : (1 : ℝ) / 6 ≤ base K y := le_max_left _ _
    linarith
  · have h1 : 1 / 2 + rate * (x - K / 2) - single K x ≤ base K x := le_max_right _ _
    have h2 : 1 / 2 + rate * (y - K / 2) - single K y ≤ base K y := le_max_right _ _
    linarith

private theorem pair_floor {K x y : ℝ} (h : 1 / 2 ≤ K - x - y) :
    pair K x y = 1 / 3 := by
  have hx : 0 ≤ single K x := le_max_left _ _
  have hy : 0 ≤ single K y := le_max_left _ _
  unfold pair rate
  exact max_eq_left (by linarith)

theorem triple_majorant {K x y z B C D : ℝ} {d : ℝ → ℝ}
    (hx : Allowed K d x) (hy : Allowed K d y) (hz : Allowed K d z)
    (hl : 1 / 2 ≤ x) (hxy : x ≤ y) (hyz : y ≤ z)
    (h1 : d y ≤ d x) (h2 : d z ≤ d y) (ht : x + y + z ≤ K)
    (hb : B ≤ K - x - y - z) (hc : C ≤ K - x - y - z) (he : D ≤ K - x - y - z) :
    pair K x y + pair K x z + pair K y z ≤
      charge K d x B + charge K d y C + charge K d z D := by
  rw [pair_floor (by linarith : 1 / 2 ≤ K - x - y),
      pair_floor (by linarith : 1 / 2 ≤ K - x - z),
      pair_floor (by linarith : 1 / 2 ≤ K - y - z)]
  unfold charge
  linarith [hx.2.2, hy.2.2, hz.2.2,
    mul_le_mul_of_nonneg_left hb hx.1, mul_le_mul_of_nonneg_left hc hy.1,
    mul_le_mul_of_nonneg_left he hz.1,
    mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr hxy),
    mul_nonneg (sub_nonneg.mpr h2) (sub_nonneg.mpr hyz),
    mul_nonneg (sub_nonneg.mpr (h2.trans h1)) (sub_nonneg.mpr (hxy.trans hyz))]

/-- With a top prime of size t at least .948 in the critical range,
the partner's majorant only needs a specific residual charge. -/
theorem top_partner {K v t B : ℝ} {d : ℝ → ℝ}
    (hK : K ≤ 1.68) (ht : 0.948 ≤ t) (hv : 1 / 2 ≤ v)
    (hs : t + v ≤ K) (hb : B ≤ K - v - t) (hd : 0 ≤ d v) :
    pair K v t = rate * v ∧
    pair K v t ≤ charge K d v B + (rate * v - base K v - d v * (t - v)) := by
  have h1 : single K v = 0 := by
    unfold single rate
    exact max_eq_left (by linarith)
  have h2 : single K t = 1 - rate * (K - t) := by
    unfold single rate
    exact max_eq_right (by linarith)
  have he : pair K v t = rate * v := by
    unfold pair
    rw [h1, h2]
    unfold rate
    rw [max_eq_right (by linarith : (1 : ℝ) / 3 ≤
      1 - 2671 / 2000 * (K - v - t) - 0 - (1 - 2671 / 2000 * (K - t)))]
    ring
  refine ⟨he, ?_⟩
  rw [he]
  unfold charge
  linarith [mul_le_mul_of_nonneg_left hb hd]

#print axioms top_partner
#print axioms low_allowed
#print axioms low_anti
#print axioms high_allowed
#print axioms high_anti
#print axioms single_majorant
#print axioms pair_majorant
#print axioms triple_majorant

end
end WilliamsonMurII.PairCharge
