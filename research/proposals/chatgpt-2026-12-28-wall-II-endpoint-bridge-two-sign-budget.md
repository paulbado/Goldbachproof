# Wall II: endpoint cancellation and asymmetric two-sign dyadic budgets

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `05f995c39dac14a5bbe9c08c65ed7ae3ebd7ce46`.
- **Task ID:** issue #1 / Wall II / primo-radius 3p+3. Use actual cancellation of the complete reciprocal prefix at K+ to couple the signs of low dyadic totals and the narrow strip; do not replace the one-sided statistic by an absolute maximum on every subinterval.
- **Status:** proposed unconditional necessary deficit inequalities with exact algebraic envelope and explicit conditional sufficient budgets; pending independent audit. No pointwise upper bounds for the remaining arithmetic statistics, no effectivity, no Lean verification.
- **Assumptions:** only the already derived [Reciprocal cutoffs (RC)](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md) (1),(2),(9), including the classical maximal Bombieri–Vinogradov theorem as stated in [Sedunova, Theorem 1.1](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3), classical Möbius PNT and Mertens estimates. No RH, EH, signed dispersion assumption or prime-pair model. The optional fixed-composite scalar improvement inherits the [dyadic-head note (DH)](chatgpt-2026-12-28-wall-II-dyadic-head-composite-deficit.md), (1). The new envelope itself is elementary and independent of those analytic inputs.
- **Dependencies:** RC (1),(2),(9), its definitions and cutoff range. Unlike the preceding central-moment route, this argument does not require BK/CT/CL or a bound on C_res. The envelope uses the full signed prefix at K+, not the absolute-prefix alternative RC (5).

## Statement

Use RC notation: N even, L=log N, ell=log L, w,c,a_i,n=N-i, marked charges x_d, singular scale M=cNS(N), G weighted prime-pair sum, rho=1-A_1/(cN). Let r be the least prime not dividing N, beta=beta_r as in RC. Choose the fixed logarithmic loss B_0 so that RC (1),(2) hold with F>=5; K- and K+ are its dyadic cutoffs. Write

    J=log_2 K+, m=log_2 K-, s=J-m,
    P(t)=sum_{d<=t} x_d, p_j=P(2^j), z=p_J,
    d_j=max_{2^j<=u<=2^(j+1)} [P(u)-p_j],
    e_j=max(0,p_j-p_(j+1)).

Thus d_j is the old positive prefix maximum but e_j only sees the **negative part of the full block total**. No negative bound on arbitrary prefixes or subintervals is imposed. Put

    D=max_{0<=j<J} d_j, E=max_{0<=j<J} e_j,
    A=max_{0<=j<m} d_j, H=max_{0<=j<m} e_j,
    W=sum_{m<=j<J} e_j, V=sum_{m<=j<J} d_j,
    W'=W+|z|.

The new exact upper bound for T(K+)=sum_{d<=K+}x_d log(K+/d) is

    T(K+)/log 2 <= J D + J|z| + (J^2/2) D E/(D+E),                (1)

with the fraction zero when D+E=0. More finely,

    T(K+)/log 2 <=
        m A + (m^2/2)A - ((m A-W')_+)^2/[2(A+H)]
        + s W' + V.                                               (2)

Again take the fraction zero at A+H=0. In (2), the strip enters only by the two aggregates W,V, and **V is not multiplied by s**. The absence of a second strip-width factor follows from the cancellation at the endpoint; it does not follow from one-sided prefix bounds alone.

For an empty source window, uniformly in all even N sufficiently large, including unbounded r,

    max(D,E) >= (16 log 2-o(1)) beta M/L^2.                          (3)

Under a bounded normalized positive budget D<=C U, where

    U=8 log 2 beta M/L^2,

the sharper necessary condition is

    (D/U)(E/U)/[(D/U)+(E/U)] >= 1-o(1).                             (4)

In particular if D/U<=1+eta for fixed eta>0, E/U must be at least (1+eta)/eta-o(1) (where the o may depend on eta). At eta=.1, an empty window requires E/U>=11-o(1), even though the allowed positive maximum is only 1.1 U.

For the separated-range test, let

    a=A/U, h=H/U, w0=W/(mU), b=log(2) V/(beta M).

Whenever a,h,w0,b are bounded along an empty-window sequence,

    1 <= a - ((a-w0)_+)^2/(a+h) + b + o(1).                         (5)

The zero-denominator convention remains in force. One explicit sufficient set of conditions excluding an empty window for all sufficiently large even N is

    A,H <= (7/4) U,
    W <= mU/20,
    V <= beta M/(20 log 2).                                        (6)

Indeed the right-hand side of (5) is then at most 341/350+o(1), strictly below one. This **allows the low positive prefix maximum to be 75% larger than the old one-sided ceiling** in RC, at the cost of a negative complete-block bound and two strip aggregates. For example the last condition follows from D_strip<=beta M/(20 s log 2), a scale beta M/ell rather than beta M/ell². The extra negative strip condition is essential.

Conversely if A,H<=U and V<=beta M/(20 log 2), an empty window requires

    W >= (1-1/sqrt(10)-o(1)) m U
      = (2.7350889...-o(1)) beta M/L.                               (7)

The two signs must then exhibit a substantial negative complete-block mass in the narrow reciprocal strip. None of these new criteria asserts the arithmetic upper bounds (6) or rules out an isolated exceptional height unconditionally.

## Proof or derivation

### 1. Exact discrete bridge envelope

For arbitrary real charges x_d with x_1=0, no arithmetic assumption, Abel integration gives

    T(K+) = integral_1^K+ P(t) dt/t.

Let B_j=p_(j+1)-p_j. By definition -e_j<=B_j<=d_j and p_0=0. Summing forward and backward yields simultaneously

    p_j <= sum_{i<j} d_i,
    p_j = z-sum_{i>=j} B_i <= z+sum_{i>=j} e_i.

For t within block j, P(t)<=p_j+d_j. Therefore

    T(K+)/log 2 <= sum_j d_j
                    + sum_j min(sum_{i<j} d_i, z+sum_{i>=j} e_i).   (8)

This is a useful exact nonuniform bound by itself. In particular, the negative variable e_j is not the negative part of an arbitrary prefix; only full-block totals enter the backward constraint. A large negative interior excursion cannot increase T and does not invalidate the bound.

For constant caps D,E replace z by |z|. Then p_j<=min(jD,(J-j)E)+|z|. The function g(t)=min(tD,(J-t)E) is a concave tent with zero endpoints. The trapezoidal sum at integer nodes is <= its integral, which is exactly J² D E/[2(D+E)] by splitting at t=J E/(D+E). The sum over j=0..J-1 equals this trapezoidal sum (endpoints zero). This proves (1), including D=0 or E=0. No asymptotic or rounding factor is lost.

### 2. Two ranges, with negative strip mass rather than an absolute strip maximum

For j<m the two envelope lines are j A and (m-j)H+W', because the total remaining negative mass from the strip is W. For j>=m we have the simpler bound p_j<=W' regardless of cumulative positive prefixes from the strip, since the endpoint is z and the future negative mass is <=W. Thus

    T(K+)/log 2 <= m A + sum_{j=0}^{m-1} min(jA,(m-j)H+W')
                        + s W' + V.

The key is the last two terms, not a triangular sum of s D_strip. The low concave envelope has g(0)=0, g(m)=min(mA,W')>=0, so its left sum through m-1 is bounded by its trapezoidal sum and then its integral. If W'>=mA the integral is m² A/2. If W'<mA, the intersection with the descending line is (mH+W')/(A+H), and the removed triangle has area ((mA-W')^2)/(2(A+H)). This proves (2) in all cases. When A+H=0 the integral is zero, consistent with the convention.

### 3. Transfer to the arithmetic charges

RC (1),(2), at the chosen K+, give on an empty window

    T(K+)/M = rho + O(L^-F),
    z = O_w,F(N L^-F).

The first-prime cap RC (9) says

    rho >= beta - (r-1) S(N) A/M - O_w(L^-7).

Uniformly r<=2L, S(N)<<ell and beta>=1/r; hence the error not involving A is o(beta). These are exactly the RC quantifier ranges. In particular r is below the low cutoff for sufficiently large N. We also have

    J = L/(2 log 2)+O_B0(ell),
    m = L/(2 log 2)+O_B0(ell),
    s = O_B0(ell),    M >>_w N.

Use (1) and A<=D to obtain, on any empty window,

    beta <= [(L²/(8 log 2))+O_B0(L ell)] (D E/(D+E))/M
                 + O_B0(L ell D/M) + o(beta).                     (9)

Here J|z|/M = O(L^(1-F))=o(beta). Since D E/(D+E)<=max(D,E)/2, solve (9) for max(D,E) to obtain (3) with no assumption of bounded normalized D. For D<=C U the lower-order D term is o(beta) and division by beta gives (4), also allowing unbounded E/U. With d=D/U<=1+eta, e=E/U, we have de/(d+e)>=1-delta_N for delta_N->0. The function is increasing in d, so (1+eta)e/(1+eta+e)>=1-delta_N, which yields e>=(1+eta)(1-delta_N)/(eta+delta_N). This proves the stated lower bound. It would be incorrect to replace e_j by a full negative-prefix maximum and then claim that the latter has been bounded; the theorem requires negative totals only.

For (5), use (2) and the same scalar bound. With a bounded the scalar penalty O(L ell A/M)=o(beta). Since m U = (4+o(1))beta M/L, we have |z|/(mU)=o(1), and m² U log2/(2 beta M)=1+o(1). The terms m A log2/(beta M) and s W' log2/(beta M) are o(1) if a,w0 are bounded. The normalized area is the continuous function

    f(a,h,w0)=a-((a-w0)_+)²/(a+h),

extended by zero at a+h=0. Its continuity at zero follows from 0<=f<=a. The o(1) from W' replacing W is uniform on bounded normalized arguments. This proves (5). The function f is nondecreasing in a,h,w0, as is evident also from the integral of min(t a,(1-t)h+w0) on 0<=t<=1 (twice that integral equals f). Hence under (6),

    f(7/4,7/4,1/20)+1/20
      = 7/4 -(17/10)^2/(7/2)+1/20 = 341/350.

The slack is 9/350. To derive (7), either W/(mU)>1, in which case (7) is automatic, or the bounded normalized hypotheses for (5) hold and monotonicity yields

    1 <= 1 - (1-w0)^2/2 + 1/20 + o(1).

Thus w0>=1-1/sqrt(10)-o(1). Replacing mU by (4+o(1))beta M/L gives (7).

On any eligible fixed-composite subfamily of DH, all results above hold with beta_d(N) in place of beta_r. Indeed DH (1) with the full-window low statistic A gives the scalar bound with coefficient phi(d)S(N) instead of (r-1)S(N) and error o(1); for fixed d, beta_d>=1-phi(d)/d>0, so this is o(beta_d). Only those subfamilies are asserted; no uniformity in growing d.

### 4. Sharpness at the level of abstract block statistics

The harmonic coefficient in (1) cannot be improved by a fixed factor from D,E,z alone, without additional arithmetic information. For arbitrary fixed positive D,E and growing J set abstract dyadic endpoint values p_j=min(jD,(J-j)E), so p_0=p_J=0 and the increments are in [-E,D]. On every block with j>=1 put charge +D at integer 2^j+1 and the remaining charge B_j-D at 2^(j+1). These positions are distinct. The partial maximum is exactly D and negative complete-block total is <=E (both caps attained for large J). For j=0 use its single charge B_0 at d=2. Then

    T/log2 = sum_{j>=1}(p_j+D) - D/log2 sum_{j>=1} log(1+2^(-j)).

The log sum is O(1); the missing j=0 costs O(D). The discrete tent sum differs from its integral by O(D+E) (the trapezoid is exact except on the single interval containing the corner). Thus the leading term is J² D E/[2(D+E)] with an O(JD+D+E) remainder. This is only an abstract realizability argument for charges, not a construction of arithmetic x_d from primes. It pinpoints why a one-sided prefix bound without information on negative complete blocks cannot exploit the endpoint cancellation: a large compensating negative jump may occur near the end. The two-range sufficient bound (2) is not asserted to be optimal.

## First unsupported estimate / gaps

Need actual deterministic upper bounds for H (negative completed low dyads), W (negative completed strip mass) and V (sum of positive within-strip prefix maxima), in conjunction with A. The endpoint cancellation alone does NOT bound W at scale beta M/L or imply any of these estimates at an isolated height. No pointwise control has been derived from a mean square. The new coefficient is sharp for unrestricted abstract charge sequences, so further arithmetic structure is necessary. The prior RC analytic identities still require independent audit and have no effective starting height here.

## Quantitative gain (or quantified obstruction)

The necessary symmetric deficit floor doubles from 8 log 2 to 16 log 2 times beta M/L², even though the negative statistic controls only completed dyads. Near the old one-sided floor the negative block maximum must be much larger than the positive maximum; e.g. 1.1 U versus at least 11 U. More importantly, simultaneous endpoint accounting permits a 1.75 U low positive budget and a positive strip scale beta M/ell (instead of beta M/ell²), conditional on the separately stated negative strip mass bound. The exact new sufficient constants have margin 9/350. This targets an actual signed strip statistic rather than the signed composite-moment route, and it quantifies what must go wrong at an exceptional window.

## Finite checks

1350 random integer charge arrays (J=2..10, arbitrary signs, endpoint z between -5 and 5) checked by exact rational discrete envelopes/areas; Abel inequality checked numerically using log1p. Further 10000 exact rational monotonicity tests and direct rational constants, no failures. The sharpness construction at J=32,128,512 checked numerically with limiting normalized coefficients .5580985859,.5153499116,.5038890570 approaching .5. These tests are algebraic, not a numerical search for Goldbach counterexamples. No local Lean/lake executable. Prior branch build 52303164187 at 05f995c passed; not a formalization of this new result. Issue #1 unchanged (87 comments), PR #3 unchanged, no new PR #138 discussion. Capped API run 52242977483 still failed with zero artifacts; prior reported 900s timeout and guard estimate USD 2.380952, actual consumption unknown. No paid call or rerun.

```python
from fractions import Fraction as F
from random import Random
from math import log,log1p
rng=Random(138)
def area(m,A,E,W):
 if A+E==0:return F(0)
 return F(A*m*m,2)-max(0,m*A-W)**2/F(2*(A+E))
def test(J,m,x):
 p=[0]
 for z in x[1:]:p.append(p[-1]+z)
 # x[d] is d-th charge; x[1]=0, prefix at index u is p[u].
 P=lambda u:p[u]
 dj=[];ej=[];pj=[]
 for j in range(J):
  b=2**j
  pj.append(P(b))
  dj.append(max(P(v)-P(b) for v in range(b,2*b+1)))
  ej.append(max(0,P(b)-P(2*b)))
 delta=P(2**J)
 A=max(dj[:m]);E=max(ej[:m]);W=sum(ej[m:]);V=sum(dj[m:]);s=J-m
 Wp=W+abs(delta)
 for j in range(J):
  assert pj[j]<=min(sum(dj[:j]),delta+sum(ej[j:]))
 for j in range(m):
  assert pj[j]<=min(j*A,(m-j)*E+Wp)
 for j in range(m,J):assert pj[j]<=Wp
 assert sum(min(j*A,(m-j)*E+Wp) for j in range(m))<=area(m,A,E,Wp)
 bound=area(m,A,E,Wp)+m*A+s*Wp+V
 assert sum(pj)+sum(dj)<=bound
 # T integral, with integer-constant partial sums.
 T=sum(P(u)*log1p(1/u) for u in range(1,2**J))
 assert T<=float(bound)*log(2)+1e-8
 D=max(dj);Eall=max(ej)
 if D+Eall:
  assert sum(min(j*D,(J-j)*Eall) for j in range(J))<=F(J*J,2)*F(D*Eall,D+Eall)
  assert T<=(float(F(J*J,2)*F(D*Eall,D+Eall))+J*(D+abs(delta)))*log(2)+1e-8
 return delta
count=0
for J in range(2,11):
 for _ in range(150):
  x=[0,0]+[rng.randrange(-20,21) for v in range(2,2**J+1)]
  x[-1]=-sum(x[:-1])+rng.randint(-5,5)
  test(J,rng.randrange(1,J),x);count+=1
print('random signed arrays',count)
a=e=F(7,4); w=b=F(1,20)
f=lambda a,e,w:a-max(F(0),a-w)**2/(a+e) if a+e else F(0)
assert f(a,e,w)+b==F(341,350)
# Monotonicity of the explicit envelope in all three arguments.
for _ in range(10000):
 a,e,w,A,E,W=[F(rng.randrange(0,101),20) for i in range(6)]
 assert f(a,e,w)<=f(a+A,e+E,w+W)
print('margin',1-F(341,350),'monotonicity checks 10000')
# Sharpness construction: P(2^j)=tent, positive jump D at 2^j+1,
# remainder at 2^(j+1). D=E=1, no terminal discrepancy.
for J in [32,128,512]:
 P=lambda j:min(j,J-j)
 T=0.
 for j in range(1,J):
  b=2**j
  T+=(P(j)+1)*log(2)-log1p(1/b)
 upper=log(2)*(J*J/4+J)
 assert T<=upper+1e-7 and upper-T<2
 print('sharpness J',J,'T/(log2 J^2/2)',T/(log(2)*J*J/2))
```

## Next action

Attack W directly as the negative part of O(log log N) *completed* dyadic strip sums, using reciprocity between complementary divisors and ordinary-density estimates where available; do not assume cancellation from the mere small value of the complete prefix at K+. In parallel seek one-sided lower bounds for each completed low dyad (H), which is a weaker task than controlling every negative prefix. If these remain inaccessible, (7) gives a concrete necessary mass localization for an exceptional window to confront with new arithmetic dispersion estimates.
