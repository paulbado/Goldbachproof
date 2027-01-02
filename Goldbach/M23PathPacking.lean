import Goldbach.M23RoughCollision
open scoped BigOperators

namespace Goldbach.M23PathPacking
open Goldbach.M23RoughCollision

/-- Two actual integer edges i -> q -> s determine a linear expression
in the two cofactors. No distribution hypothesis. -/
theorem path_expansion (N i q s a b : ℤ)
    (h1 : a*q+i=N) (h2 : b*s+q=N) :
    i = N*(1-a)+(a*b)*s := by
  have hq : q=N-b*s := by nlinarith only [h2]
  calc
    i = N-a*q := by nlinarith only [h1]
    _ = N*(1-a)+(a*b)*s := by rw [hq]; ring

/-- A two-step cofactor pair occurs at most once in an interval of
length P when its product exceeds P. -/
theorem cofactor_pair_unique (N P i j q r s t a b : ℤ)
    (ha : 0 < a) (hb : 0 < b)
    (hi0 : 0 ≤ i) (hiP : i ≤ P) (hj0 : 0 ≤ j) (hjP : j ≤ P)
    (hspan : P < a*b)
    (h1 : a*q+i=N) (h2 : b*s+q=N)
    (h3 : a*r+j=N) (h4 : b*t+r=N) :
    i=j ∧ q=r ∧ s=t := by
  have hi := path_expansion N i q s a b h1 h2
  have hj := path_expansion N j r t a b h3 h4
  have he : (a*b)*t+i=(a*b)*s+j := by nlinarith only [hi,hj]
  have hs : s=t := terminal_interval_unique (a*b) 1 ((a*b)*s+j) P s t j i
    (mul_pos ha hb) (by norm_num) hj0 hjP hi0 hiP (by simpa using hspan)
    rfl he (one_dvd _)
  subst t
  have hqr : q=r := by nlinarith only [h2,h4]
  subst r
  exact ⟨by nlinarith only [h1,h3],rfl,rfl⟩

/-- At fixed terminal label s, first cofactors cannot be repeated
when a*s>P. This is a cross-root, not just a per-row injection. -/
theorem first_cofactor_sink_unique (N P i j q r s a b c : ℤ)
    (ha : 0 < a) (hs : 0 < s)
    (hi0 : 0 ≤ i) (hiP : i ≤ P) (hj0 : 0 ≤ j) (hjP : j ≤ P)
    (hspan : P < a*s)
    (h1 : a*q+i=N) (h2 : b*s+q=N)
    (h3 : a*r+j=N) (h4 : c*s+r=N) :
    i=j ∧ q=r := by
  have hv : s ∣ q-r := by
    refine ⟨c-b, ?_⟩
    nlinarith only [h2,h4]
  have hqr := terminal_interval_unique a s N P q r i j ha hs hi0 hiP hj0 hjP
    hspan h1 h3 hv
  subst r
  exact ⟨by nlinarith only [h1,h3],rfl⟩

/-- Fixed sink and fixed cofactor product determine the entire path
as soon as P<N; no coprimality assumption. -/
theorem cofactor_product_sink_unique (N P i j q r s a b c d : ℤ)
    (hN : 0 < N) (ha : 0 < a)
    (hi0 : 0 ≤ i) (hiP : i ≤ P) (hj0 : 0 ≤ j) (hjP : j ≤ P)
    (hspan : P < N) (hprod : a*b=c*d)
    (h1 : a*q+i=N) (h2 : b*s+q=N)
    (h3 : c*r+j=N) (h4 : d*s+r=N) :
    a=c ∧ b=d ∧ i=j ∧ q=r := by
  have hi := path_expansion N i q s a b h1 h2
  have hj := path_expansion N j r s c d h3 h4
  have hia : N*a+i=N+(a*b)*s := by nlinarith only [hi]
  have hjc : N*c+j=N+(a*b)*s := by rw [hprod]; nlinarith only [hj]
  have hac := terminal_interval_unique N 1 (N+(a*b)*s) P a c i j
    hN (by norm_num) hi0 hiP hj0 hjP (by simpa using hspan)
    hia hjc (one_dvd _)
  subst c
  have hbd : b=d := mul_left_cancel₀ (ne_of_gt ha) hprod
  subst d
  have hqr : q=r := by nlinarith only [h2,h4]
  subst r
  exact ⟨rfl,rfl,by nlinarith only [h1,h3],rfl⟩

/-- Arithmetic two-case optimization of dyadic cross-root sink bounds.
Avoids formal real fractional powers. -/
theorem dyadic_sink_cube (z x y : ℝ) (hz : 0 ≤ z)
    (h1 : z ≤ 4*x) (h2 : z^2*x ≤ 4*y^2) :
    z^3 ≤ 16*y^2 := by
  have h := mul_le_mul_of_nonneg_left h1 (sq_nonneg z)
  nlinarith only [h,h2]

/-- Paths retained with the cofactors, which are determined by the labels. -/
structure Path where
  i : ℤ
  q : ℤ
  s : ℤ
  a : ℤ
  b : ℤ
  deriving DecidableEq

def Admissible (N P : ℤ) (x : Path) : Prop :=
  0 < x.a ∧ 0 < x.b ∧ 0 ≤ x.i ∧ x.i ≤ P ∧
  P < x.a*x.b ∧ x.a*x.q+x.i=N ∧ x.b*x.s+x.q=N

/-- Finite actual-path packing bound for arbitrary cofactor sets.
In particular this does not require independence of the two cofactors. -/
theorem cofactor_rectangle_card (N P : ℤ) (F : Finset Path) (A B : Finset ℤ)
    (hF : ∀ x ∈ F, Admissible N P x)
    (hAB : ∀ x ∈ F, x.a ∈ A ∧ x.b ∈ B) :
    F.card ≤ A.card * B.card := by
  classical
  calc
    F.card ≤ (A.product B).card := by
      apply Finset.card_le_card_of_injOn (fun x : Path => (x.a,x.b))
      · intro x hx
        exact Finset.mem_product.mpr (hAB x hx)
      · intro x hx y hy he
        rcases x with ⟨i,q,s,a,b⟩
        rcases y with ⟨j,r,t,c,d⟩
        change (a,b)=(c,d) at he
        have hac : a=c := congrArg Prod.fst he
        have hbd : b=d := congrArg Prod.snd he
        subst c
        subst d
        obtain ⟨ha,hb,hi0,hiP,hspan,h1,h2⟩ := hF _ hx
        obtain ⟨_,_,hj0,hjP,_,h3,h4⟩ := hF _ hy
        obtain ⟨hij,hqr,hst⟩ := cofactor_pair_unique N P i j q r s t a b
          ha hb hi0 hiP hj0 hjP hspan h1 h2 h3 h4
        subst j
        subst r
        subst t
        rfl
    _ = A.card * B.card := by simp

end Goldbach.M23PathPacking

#print axioms Goldbach.M23PathPacking.path_expansion
#print axioms Goldbach.M23PathPacking.cofactor_pair_unique
#print axioms Goldbach.M23PathPacking.first_cofactor_sink_unique
#print axioms Goldbach.M23PathPacking.cofactor_product_sink_unique
#print axioms Goldbach.M23PathPacking.dyadic_sink_cube
#print axioms Goldbach.M23PathPacking.cofactor_rectangle_card
