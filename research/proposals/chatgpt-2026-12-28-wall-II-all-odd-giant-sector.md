# Wall II: the entire odd-composite giant-factor sector is absolutely negligible for a fixed beta kernel

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `212ec3b9013d551f58b4b0157d9eb7f212c40067`.
- **Task ID:** issue #1, Wall II, primo-radius 3p+3; remove the giant sector for ALL odd factor counts, not just triprimes.
- **Status:** proposed unconditional paper bound, with exact rational certificates; pending independent audit. No closure, no explicit arithmetic starting height or Lean verification.
- **Assumptions:** the standard uniform two-linear-form Selberg upper sieve proved in the preceding note, §4, from [Gyujin Oh, Applications of the Selberg sieve, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf) (explicit weights and remainder), classical Mertens prime sums, and the elementary divisor-sum bound for tau_6. No EH/RH, primality independence, or actual Hardy–Littlewood composite asymptotic.
- **Dependencies:** [Beta factor-count product and giant triprimes](chatgpt-2026-12-28-wall-II-beta-factor-count-product-giant-triprime.md), called FC, §4 (the 128 sieve bound; its proof works for all squarefree odd d coprime to N, not just two prime factors) and §1 (reference only); [Double-flat beta kernels](chatgpt-2026-12-28-wall-II-double-flat-beta-kernels.md), called BK, (1)–(3) for the conditional closing criterion. The new bound below does not require the signed-prefix hypothesis.

## Statement

Retain N even, L=log N, fixed nonnegative C^1 source weight w compactly supported in (.21,.24), c=integral w, a_i=w(i/N)log i for i prime, n=N-i, M=cNS(N). Let f be the a=1 beta-family polynomial with

    f(0)=0, f'(s)=1-(1-s^2)^b,  b=m+1 fixed integer>=2.

Its degree is 2b+1. For squarefree n with k odd distinct factors let

    Score_f(n)=sum_{d|n} mu(d) (L/2) f((log n-2log d)/L).

It vanishes when k>2b+1. Let A_giant be the sum of a_i |Score_f(n)| restricted to all odd k>=3 with q_max>=N^(1/2+delta), where 0<delta<1/2 is fixed. Thus it is an absolute sum across rows, stronger than the absolute value of their summed signed score; primes are not included. Write

    sigma=1/2-delta, B0=1-4delta^2,  (both positive),
    H_r= (2b)^r B0^(b-r)        for 1<=r<=b,
         4^b b^r                for b<r<=2b-1.

Then uniformly over even N tending to infinity with fixed b,delta,w,

    limsup A_giant/M <= U(b,delta,w),
    U= 128 ||w||_infty/[c (1-sigma)^2]
       * sum_{2<=l<=2b, l even} (2sigma)^l H_(l-1)/(l!)^2.          (1)

For each fixed delta>0, U tends to zero exponentially in b (up to a subexponential factor). In particular, one can choose a fixed b sufficiently large to remove the giant sector at any prescribed fixed tolerance and q_max threshold N^(1/2+delta). This is not a limit in which b grows with N; the arithmetic lower reduction BK still requires fixed parameters.

For a concrete weight w given by 30t^2(1-t)^2 on [.211,.239], t=(i/N-.211)/.028, zero elsewhere, c=.028 and ||w||_infty/c=1875/28. Exact rational upper certificates give:

    b      degree      delta     giant q_max threshold     U upper
    256      513       .20       N^.70                      .001564
    512     1025       .18       N^.68                      4e-8
    768     1537       .16       N^.66                      1.101e-7
    1024    2049       .14       N^.64                      .005728
    2048    4097       .12       N^.62                      .000137

For example b=768 controls the entire contribution of ALL odd-composite giant rows q_max>=N^.66 by <.00000012 M, for sufficiently large even N. This extends the previous triprime-only bound to every odd factor count up to 1537, and the higher counts vanish identically. No cancellation assumption enters (1).

## Proof or derivation

### 1. Extract a positive-argument finite difference of arbitrary even order

If a giant q_1>=N^(1/2+delta) divides n<N, it is unique. Put k=l+1 odd, with l even, and t_j=log q_j/L for j=1,...,k. Put u=log n/L and A=t_1-sum_{j>=2}t_j=2t_1-u>=2delta. Then sum_{j>=2}t_j<=sigma and A+2sum_{j>=2}t_j=u<1. Pair each divisor subset containing the giant with its reciprocal, whose complementary subset excludes it. Since k is odd and f is odd, their signed terms coincide. Consequently the full normalized score is exactly

    Score_f(n)/L = sum_{I subset {2,...,k}} (-1)^|I| f(u-2sum_{j in I}t_j)
                 = Delta_(2t_2)...Delta_(2t_k) f(A).                 (2)

The last equality is the ordinary forward difference, by complementing in the l small indices; it has positive overall sign since l is even. In particular it is an l-fold integral of f^(l) over a rectangle, all arguments in [A,u] subset [2delta,1]. This is much more restrictive than the unrestricted full-divisor finite difference, whose arguments cross zero.

Let H(s)=(1-s^2)^b=(1-s)^b(1+s)^b; for l>=2, f^(l)=-H^(l-1). Write r=l-1. Leibniz gives (terms with derivatives of degree>b are zero)

    H^(r)(s) = sum_{a=0}^r binom(r,a)(-1)^a (b)_a (b)_(r-a)
                 (1-s)^(b-a)(1+s)^(b-r+a).

Here (b)_a denotes the falling factorial. If r<=b, factor (1-s^2)^(b-r); the remaining terms in absolute value sum to at most

    b^r sum_{a=0}^r binom(r,a) (1-s)^(r-a)(1+s)^a = (2b)^r.

On [2delta,1] the common factor is bounded by B0^(b-r). If r>b, use only the nonzero terms (a<=b,r-a<=b), each with nonnegative residual degrees totaling 2b-r. The absolute power factor is <=2^(2b-r); the falling factorials <= b^r and sum of binomial coefficients <=2^r. Thus |H^(r)|<=4^b b^r. Equation (2) gives

    |Score_f(n)| <= L * 2^l * prod_{j>=2} t_j * H_(l-1).             (3)

Equation (3) is an exact finite-N rowwise inequality. It includes l>b, where simply extrapolating a negative power of (1-s^2) in the first derivative bound would be invalid. For l>2b the score is zero by degree.

### 2. Uniform two-form sieve and the constrained product of small primes

For each unordered collection of l distinct small primes put d=prod_{j>=2}q_j, so d<=N^sigma. Because every source prime i is coprime to N (4<N/i<5), any actual d is odd and coprime to N. The giant q_1 belongs to [.76X,.79X], X=N/d, and N-dq_1 is prime. FC §4 applies with the same local root pattern: one root modulo a prime dividing Nd, two otherwise; 2 always has one root. Its explicit estimate is

    # {q, N-dq prime in the intervals} <= 128 S(Nd) X/log^2 X       (4)

for sufficiently large X, uniformly in N,d. The proof does not depend on the number of factors of d: with cutoff R=X^1/4 and z=X^1/32, local counts have error <=nu(e), Selberg weights <=3^omega(e), and total error O(R^2 log^10 R)=o(X/log^2 X). The denominator lower bound by half the truncated Euler product follows by Markov as in FC. The interval main term .03X and Mertens product give constant <=61.44+o(1), leaving slack to 128. Thus the same bound applies to all l here, since X>=N^(1-sigma)>=sqrt N. No new sieve theorem is claimed.

The singular-series ratio is exactly

    S(Nd)/S(N)=prod_{q|d} (q-1)/(q-2)

for (d,N)=1, d odd squarefree. Instead of bounding this by a factor exponentially large in l, absorb it into a weighted reciprocal prime measure. Define on [0,1]

    nu_N = (1/L) sum_{3<=q<=N prime}
                    [(q-1)/(q-2)] (log q)/q delta_(log q/L).

By classical Mertens sums, for every fixed t in (0,1],
nu_N([0,t])=t+o(1); the correction factor beyond 1 has total unnormalized mass <=sum_{q>=3}log q/[q(q-2)]<infty. At t=0 the measure has no mass. Hence nu_N converges weakly to Lebesgue measure on [0,1]. For each fixed l, the product measures converge weakly to l-dimensional Lebesgue measure (e.g. approximate continuous functions by finite sums of products). The closed simplex sum t_i<=sigma has boundary of limiting measure zero. Since all weights are nonnegative and unordered distinct collections count l! times among ordered tuples, this proves

    limsup (1/L^l) sum_{q_2<...<q_k, prod q_j<=N^sigma}
                  prod_{j>=2} [(q_j-1)/(q_j-2)] log(q_j)/q_j
       <= sigma^l/(l!)^2.                                          (5)

The second factorial is the simplex volume, not the combinatorial ordering factor. It is essential: ignoring the product constraint removes a full factorial and does not give the exponential result below. Extending to repeated primes and to primes dividing N is legitimate only for this upper bound; we have used (4) for the original eligible pairs of linear forms.

Now multiply (3) by a_i<=||w||_infty L and sum (4) for every collection. Since log X>= (1-sigma)L, the two factors of L cancel the sieve logarithm squared; the remaining log-normalized weights are exactly those in (5). Divide by M=cNS(N) and sum over even l=2,...,2b. This gives (1). The number of summands is finite for fixed b, so the weak-convergence and limsup steps do not assert uniformity for b increasing with N. There is no exceptional set in N.

### 3. Exponential suppression after summing ALL lengths

For l-1<=b the summand in (1) is

    B0^(b+1)/(2b) * (4sigma b/B0)^l/(l!)^2.

For z>=0, sum_{l>=0} z^l/(l!)^2 <= exp(2sqrt z), by keeping just the diagonal terms in (sum_{l>=0} (sqrt z)^l/l!)^2. So the first range is at most

    B0^(b+1)/(2b) * exp(4 sqrt(sigma b/B0)),

exponentially small for every fixed delta>0 as b->infty. For l-1>b the summand is

    (4^b/b) (2sigma b)^l/(l!)^2.

Using l!>=(l/e)^l and l>=b, this range has total at most
(4^b/b)*b*(2sigma e^2/b)^b for sufficiently large b, hence decays faster than exponentially. This handles the full polynomial degree, not just fixed small factor counts. The sum is bounded before choosing b, and then b is held fixed as N tends to infinity. In particular the order of the limits matters; no bound N_0(b) is supplied.

### 4. Conditional closing target for the balanced remainder

Let C_bal denote the ACTUAL signed composite sum from squarefree odd k>=3, q_max<N^.66 at b=768. Its model integral is not used as an arithmetic estimate. BK (3) at r=5 and D_*<=4 log 2 beta_5 M/L^2 gives on an empty source window

    C_f/M >= (1/5)(1/2+h-v/2) - o(1),

since beta_5>=1/5, h=integral_0^1 (1-s^2)^768 ds, v=1/769. Exact rational recurrence gives h=.031963355479... and the lower coefficient .106262632084... . By (1), A_giant/M<1.2e-7 eventually. Therefore

    C_bal/M >= .106262632084... - 1.2e-7 - o(1).                    (6)

A uniform upper bound C_bal/M<=.105 together with the indicated low-prefix inequality would now close this r=5 subfamily. Importantly, no assumption about signed moments of the removed giant sector is needed. The full reference positive signed group budget from FC at b=768 is about .0586735, but this is not an upper bound for C_bal, and individual signs need not agree with their reference. This is a quantified conditional criterion, not a proof of either missing estimate.

## First unsupported estimate / gaps

The remaining signed arithmetic moment on actual rows with ALL prime factors <N^.66 and the two-dimensional low-prefix bound D_* are unproved. BK's classical BV transfer and its threshold still require independent review and are ineffective. The bound (1) is a fixed-parameter limsup; it cannot at present be used with delta tending to zero or b increasing with N. No finite starting height is certified, and larger kernel degrees could complicate the balanced estimate. The result removes a real arithmetic sector, not the entire parity barrier.

## Quantitative gain (or quantified obstruction)

All giant odd-composite rows, not merely triprimes or fixed k small, are now bounded in absolute value. The key extra gain is the factorial from the constrained product of small primes, which beats derivative growth across the entire degree. As one explicit fixed-parameter example, q_max>=N^.66 contributes <1.2e-7 M across ALL odd factor counts for sufficiently large even N. More generally any fixed exponent 1/2+delta admits arbitrarily small giant-sector tolerance by choosing b once, without a signed-prime estimate. The conditional target .105 for the balanced moment at r=5 is precisely separated from the forced lower bound .1062625.

## Finite checks

560 exact rational giant-profile finite-difference checks covering both r<=b and r>b; five exact rational numerical upper certificates with geometric remainders (the term ratios for even l are decreasing in each of the two derivative ranges). In the certificate, using a geometric tail extending beyond its range is legitimate because terms are nonnegative and the ratio bound is taken within that range. The exact rational h and lower bound are verified separately. No local Lean/lake available. The previous CI build for 212ec3b was still in progress at the start of the check; the earlier BK build succeeded. Latest visible bounded API run 52242977483 failed with no artifact (previously reported 900s timeout, guard estimate USD 2.380952; actual usage unknown). No new paid call or rerun.

```python
from fractions import Fraction as F
from math import factorial
def cap(b,delta,cut=100):
 s=F(1,2)-delta;B=1-4*delta**2
 def T(l):
  r=l-1
  H=(2*b)**r*B**(b-r) if r<=b else 4**b*b**r
  return (2*s)**l*H/factorial(l)**2
 last=min(2*b,2*((b+1)//2))
 cut=min(cut,last)
 lo=sum(T(l) for l in range(2,cut+1,2))
 if cut<last:
  l=cut+2
  rat=(4*s*b/B)**2/((l+1)*(l+2))**2
  assert rat<1
  lo+=T(l)/(1-rat)
 l=last+2
 if l<=2*b:
  rat=(2*s*b)**2/((l+1)*(l+2))**2
  assert rat<1
  lo+=T(l)/(1-rat)
 return 128*F(1875,28)/(1-s)**2*lo
for b,d in [(256,F(1,5)),(512,F(18,100)),(768,F(16,100)),(1024,F(14,100)),(2048,F(12,100))]:
 c=cap(b,d); print(b,float(d),float(c))
 if b==256:assert c<F('.001564')
 if b==512:assert c<F('4e-8')
 if b==768:assert c<F('1.101e-7')
 if b==1024:assert c<F('.005728')
 if b==2048:assert c<F('.000137')
from random import Random
from math import comb
rng=Random(138)
rows=0
for b in range(1,8):
 coef={2*j+1:F((-1)**(j+1)*comb(b,j),2*j+1) for j in range(1,b+1)}
 for l in range(2,2*b+1,2):
  for _ in range(20):
   small=[rng.randrange(1,8) for j in range(l)]
   d=rng.randrange(1,10);den=d+2*sum(small)+rng.randrange(0,10)
   A=F(d,den)
   B=1-A*A
   # Signed subset multiplicities for small divisor log sums
   a={0:1}
   for v in small:
    nxt=dict(a)
    for s,c in a.items():nxt[s+v]=nxt.get(s+v,0)-c
    a=nxt
   val=sum(c*sum(co*F(d+2*s,den)**p for p,co in coef.items()) for s,c in a.items())
   # l even, so this is the forward difference.
   r=l-1
   H=(2*b)**r*B**(b-r) if r<=b else 4**b*b**r
   prod=F(1)
   for t in small:prod*=F(2*t,den)
   assert abs(val)<=prod*H
   rows+=1
print('exact log-profile tests:',rows)
b=768
h=F(1)
P=F(1)
for j in range(1,b+1):
 h*=F(2*j,2*j+1)
 P*=1+F(1,j*j)
assert F('.10626263208')<(F(1,2)+h-F(1,2*(b+1)))/5<F('.10626263209')
assert F('.05867349')<h*P/2<F('.05867350')
```

## Next action

Work on the balanced signed moment after all giant rows have been removed, with two complementary tasks: (i) localize the remaining rows with one or more very small logarithmic factors, retaining the constrained product factorial; (ii) seek joint cancellation / upper bounds for interior odd-factor profiles below the square-root-type cutoff. Simultaneously continue the low-prefix problem; neither the exact reference nor the giant-sector bound implies that estimate. Do not let the kernel degree vary with the height without proving uniformity of the scalar transfer.
