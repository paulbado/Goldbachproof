# Wall II: central-divisor localization and a uniform bound for the nonresonant triprime core

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `05533c0eb174feeee43c7898cb9e5b42836c540e`.
- **Task ID:** issue #1, Wall II, primo-radius 3p+3. Reduce the actual balanced moment by exploiting the divisor involution and quantitative localization near the square root.
- **Status:** proposed unconditional uniform asymptotic arithmetic bounds with exact rational constant checks; pending independent audit. No effective starting height or Lean verification. No closed Goldbach case is claimed.
- **Assumptions:** classical Mertens prime sums, elementary harmonic divisor sums, Selberg upper-bound sieve with weights and remainder as in [FC §4](chatgpt-2026-12-28-wall-II-beta-factor-count-product-giant-triprime.md), following [Gyujin Oh, Applications of the Selberg sieve, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf). No RH, EH or pair-distribution assumption.
- **Dependencies:** [Compact balanced tail](chatgpt-2026-12-28-wall-II-compact-balanced-tail.md) (CT), §§2–4 and bounds (1)–(3); [Double-flat beta kernels](chatgpt-2026-12-28-wall-II-double-flat-beta-kernels.md) (BK) for the conditional closing test only.

## Statement

Use CT's exact weight w, c=.028, ||w||/c=1875/28, N even, L=log N, prime i in the source window, a_i=w(i/N)log i, n=N-i, M=c N S(N); beta kernel b=768, J(s)=integral_0^s (1-v^2)^b dv, f(s)=s-J(s), h=J(1). Thus h<.032 (the exact product for h is given below). For squarefree n=q_1...q_k, t_j=log q_j/L, u=sum t_j, and

    Phi(n)=Score_f(n)/L=(1/2)sum_{I subset [k]} (-1)^|I| f(u-2 sum_{j in I}t_j).
    gap(n)=min_{d|n} |log(n/d^2)|/L.

Fix eps=1/4. Call n resonant if gap(n)<eps, i.e. it has a divisor strictly between sqrt(n)N^(-1/8) and sqrt(n)N^(1/8). Restrict to squarefree odd k=3,5,...,47 as in CT. Define the core T as the sum of a_i L over triprimes satisfying max_j t_j <= (u-eps)/2. These are automatically nonresonant with t_min>=eps and t_max<=3/8, hence lie in CT's compact region.

Let C_res be the actual signed score sum in CT's compact region restricted to resonant n. Then

    C_compact = C_res + 2h T + E,
    limsup_{N even -> infinity} |E|/M < 1.23e-11,                     (1)
    limsup_{N even -> infinity} 2h T/M < .054.                        (2)

In (1), the bound in fact controls the sum of absolute row errors, not merely its signed sum. In particular all nonresonant k>=5, and nonresonant triprimes outside the core, have total absolute score bounded by that error. For r=5, under the same low-prefix D_*<=4 log 2 beta_5 M/L^2 condition of CT, a hypothetical empty window forces

    C_res/M > .05174 eventually.                                     (3)

Consequently a pointwise upper bound C_res/M <= .051, together with the low-prefix condition, would suffice to close that subfamily. The resonant region remains genuinely unbounded at this target, and widening the central strip was a deliberate choice for the explicit core bound.

## Proof or derivation

### 1. Exact sharp-sign reduction by a divisor involution

For any nonresonant profile define

    H0(n)=(1/2)sum_I (-1)^|I| sgn(u-2 sum_{j in I}t_j).

The signs are all well-defined. If any coordinate t_j<eps, pair each I not containing j with I union {j}. The two arguments differ by 2t_j<2eps. Since each has absolute value >=eps, their signs agree. Their signed contributions cancel. For k>=5 we have t_min<=u/k<1/5<eps, so H0=0. For k=3, complementary subsets have opposite argument signs and opposite coefficient signs; thus H0=1-sum_j sgn(u-2t_j). At most one t_j can exceed u/2. This gives H0=-2 precisely for the core, and H0=0 otherwise. In the core t_min>=eps follows by bounding the sum of the other two by u-eps. These statements are exact even when gap=eps. The linear part of f cancels for k>=2.

We prove a uniform pointwise error estimate, with

    B=1-eps^2=15/16, C=ceil(2b/B)=1639,
    A=B^(b+1)/(2 eps (b+1)).

For every nonresonant squarefree odd 3<=k<=47,

    |Phi(n)+h H0(n)| <= 2^(k-1) A prod_j min(1,C t_j).              (4)

If no coordinate has C t_j<1, each term of J(s)-h sgn(s) has absolute value <= integral_eps^1 (1-v²)^b dv <= B^(b+1)/(2 eps(b+1)), by integrating the derivative of (1-v²)^(b+1). The product of min terms is 1 and the triangle inequality proves (4).

Otherwise select the s>=1 coordinates with C t_j<1. In each mixed-difference cube of selected coordinates (with other coordinates fixed), adjacent log-arguments differ by <2/C<2eps. Every vertex lies outside (-eps,eps), hence all vertices have the same sign by connectivity. All intermediate arguments of the integral finite difference lie between extreme vertices, at absolute value >=eps and <=u<1. Also H0=0 by the pairing above. On that range, with r=s-1<=46,

    |J^(s)(x)| <= (2b)^(s-1) (1-x²)^(b-s+1)
                <= (2b)^(s-1) B^(b-s+1).

For the first inequality apply Leibniz to J'=(1-x)^b(1+x)^b, factor out (1-x²)^(b-r), bound the falling factorials by b^r, and sum remaining powers by the binomial theorem. Apply this derivative inside the s mixed differences, multiplying by prod_{selected}(2t_j); apply the trivial factor 2 per other coordinate. Since B^(b-s+1)(2b)^(s-1) <= (B^(b+1)/(2b)) C^s <= A C^s, (4) follows. This proof does not assume the sign of the polynomial score on a whole factor-count layer.

### 2. Sum of the absolute errors

Apply CT (6) to (4), replacing its prefactor h by A. The sieve and Mertens estimates there apply unchanged to any subfamily of the rows, including nonresonant ones. With tilt lambda=1, I<=1+log((C+1)/2)<7.72 and e<2.72, summing over l=k-1=2,4,...,46 gives

    limsup sum_i a_i L |Phi(n)+h H0(n)|/M
       <= 128(1875/28) A * 2.72 * sum_{l even 2..46}(l+1)^2 (15.44)^l/l!
       < 1.23e-11.

All parameters are fixed; no interchange of a growing dimension and N is required. This proves (1).

### 3. A sharper uniform Selberg constant for the core

Here we improve the deliberately loose constant 128 of FC. Put d=q_2 q_3 for sorted factors q_1>q_2>q_3, X=N/d, B0=Nd, so X>=N^(1/3) on actual rows and B0<=X^6. All d are odd and coprime to N. In the variable q=q_1 the two prime forms are q and N-dq, on [.76X,.79X]. The root count nu(p) is 1 for p|B0 and 2 otherwise. Write R=X^(1/2)/(log X)^10. For any subinterval of this interval of length Y, Selberg's sieve gives the upper bound

    Y/G(R) + O(R² log^10 R),
    G(R)=sum_{e<=R, squarefree} prod_{p|e} nu(p)/(p-nu(p)),

by the FC remainder argument, uniformly also for short subintervals. Both prime values exceed R. The error is o(X/log² X); the bound on the weights and the remainder is independent of d and Y. Primes used for the sieve are <=R.

We establish, uniformly over even B0<=X^6,

    G(R) = (1+o(1)) log² R/(2 S(B0)).                               (5)

For the convolution proof let g(e) be the summand of G, supported on squarefree e. Let H be the multiplicative coefficient sequence defined by

    sum_{j>=0} H(p^j) z^j = (1 + nu(p)/(p-nu(p)) z)(1-z/p)^2.

Then g = (tau(n)/n) * H under Dirichlet convolution. At z=1 the local value is (1-1/p)^2/(1-nu(p)/p), so sum H(a)=1/S(B0) by absolutely convergent product for each fixed B0. To justify uniformity, the coefficients H(p), H(p²), H(p³) have magnitudes O(p^-2),O(p^-2),O(p^-3) at p not dividing B0; at p|B0 change only the first to O(p^-1). No higher coefficients. Constants can cover p=2,3. Uniformly, sum_{p|B0} 1/p <= sum_{p<=log² X}1/p + O(1/log X), by sum_{p|B0}log p<=6 log X. The same split gives sum_{p|B0} (log p)^j/p <= a fixed power of log log X for j=1,2: small p by Mertens, large p by (6 log X)^j/(log X)^2. Hence the absolute product and its first two log moments satisfy

    sum_a |H(a)|(1+log² a) << (log log X)^K

for an absolute fixed K, by multiplying the local factors and differentiating their absolute-mass majorants, or by expanding log² a as a sum over same and distinct prime factors. The singular series S(B0)=2 C2 prod_{p>2,p|B0}(p-1)/(p-2) is likewise O((log log X)^K) and bounded below by 2 C2.

The elementary harmonic divisor sum is sum_{m<=y}tau(m)/m=(1/2)log² y+O(log(2y)), y>=1 (expand tau as two divisors and use harmonic sums). Convolution, the absolute log moments, and log² R sum_{a>R}|H(a)|<=sum_a |H(a)|log² a yield

    G(R)= (1/2)log² R sum_a H(a) + O(log(2R)(log log X)^K).

The error is o(log² R/S(B0)) uniformly, proving (5). In particular for each subinterval the sieve main term is <=(8+o(1))S(B0)Y/log² X, since log R/log X->1/2. Unlike a prime-pair asymptotic this is only an upper bound.

The superlevel sets of w(1-q/X) are intervals (w is unimodal) inside [.76X,.79X]. Integrate these interval sieve inequalities over the level from 0 to ||w||; the integral of the lengths of the real intervals is exactly c X. Remainders are uniform in the level and integrate to o(X/log² X), absorbed using c fixed and S(B0) bounded below. Thus

    sum_{q,N-dq prime} w(1-q/X) <= (8+o(1)) c S(Nd) X/log² X.        (6)

This removes the previous factor ||w||/c in the core estimate. No assertion is made that the sieve attains this bound.

### 4. Bounding the actual strongly balanced core

Write t1>=t2>=t3 in sorted order. At actual rows u=1+O(1/L) uniformly. The eligible pairs (t2,t3) therefore approach the closed polygon D defined by t1=1-t2-t3, t1>=t2>=t3, t1<=3/8. In this polygon all coordinates are >=1/4. More precisely the constraints differ by O(1/L) from the limiting inequalities, so one can bound by any fixed enlargement of D before taking N->infty, then let its width tend to zero. All prime pair sums are restricted to an enlargement compactly away from zero, with log X/L=1-t2-t3 bounded below. Use a_i<=w(i/N)L and (6) without the extra core constraints on q once d is fixed. Since S(Nd)/S(N)=prod_{p|d}(p-1)/(p-2), from the same weighted Mertens convergence as CT,

    limsup T/M <= 8 integral_D dt2 dt3/[t2 t3 (1-t2-t3)^2].

The order q_2>q_3 is imposed, so there is no missing factor 2; one may extend the upper bound to the whole closed polygon, whose boundary has zero limiting mass. In coordinates x=t1, y=t2 (Jacobian of absolute value 1), D has

    1/3<=x<=3/8, (1-x)/2<=y<=x, t3=1-x-y.

For fixed x, y(1-x-y) is decreasing on this y interval, hence x² y(1-x-y)>=x³(1-2x)>=1/81, as x³(1-2x) is increasing on [1/3,3/8]. The polygon's area is integral_{1/3}^{3/8}(3x-1)/2 dx=1/768. Therefore

    limsup 2h T/M <=16h*81/768 = .05393816237... < .054,

proving (2). This is an actual arithmetic upper bound, not a signed model/reference integral. It uses the upper sieve on the two prime forms in the varying variable q plus the ordinary one-dimensional Mertens prime measures for q2,q3.

### 5. Consequence for Wall II

CT proves the forced compact lower bound .10574 (strict) under the specified r=5 hypothesis and empty window; its underlying lower constant .106262632084... minus .000515 is .105747632084... . By (1)–(2),

    C_res/M >= .106262632084... - .000515 - .054 - 1.23e-11 - o(1)
             > .05174 eventually.

One can now attack the divisor-resonant configurations only: they admit a factorization n=d e with both factors in the log band around N^(1/2) (exactly sqrt(n)N^(±1/8)), where grouping by the two complementary factors is natural. The nonresonant sector cannot consume more than .054 M plus vanishing/asymptotically tiny errors. This is a reduction of the target, not a proof of the required positive lower or negative signed cancellation in the resonant sector.

## First unsupported estimate / gaps

No pointwise bound C_res/M<=.051 is known here. The signed-prefix bound D_*<=4 log 2 beta_5 M/L² remains independent and unproved. The new core sieve is asymptotically uniform but ineffective as stated for a numerical height; the BK transfer additionally inherits ineffective BV. The choice eps=1/4 leaves a broad resonant band, and no assertion is made that individual resonant contributions are small. The proof of the uniform asymptotic (5), the prior upper sieve and the conditional transfer should be independently audited. The argument gives no isolated-height Goldbach conclusion for r=5, still less for all r.

## Quantitative gain (or quantified obstruction)

The actual compact moment is localized to rows admitting a divisor within a factor N^(1/8) of sqrt(n), except a triprime core which has total upper contribution <.054 M. Every other nonresonant profile contributes in absolute aggregate <1.23e-11 M. The improved sieve constant and weighted integration are important: the earlier deliberately loose bound 128(||w||/c) could not give this core estimate. This is a new geometric/sieve reduction, not a proof of signed dispersion.

## Finite checks

Exact rational certificates for (1)–(2) and 5782 nonresonant rational log-profile tests (4512 small-coordinate cases and 1046 core triprimes) at smaller polynomial degrees, no failures. These test the algebra and constants, not arithmetic cancellation at all heights. No local Lean/lake. The prior branch build 52297002419 on 05533c0 passed; it does not formalize this result. Latest bounded API run 52242977483 remains failed (900s timeout, no usable artifact, guard estimate USD 2.380952; actual spend unknown); no paid rerun or call was made.

```python
from fractions import Fraction as F
from math import factorial,comb,ceil
from random import Random
b=768; eps=F(1,4); B=1-eps*eps
C=ceil(2*b/B); A=B**(b+1)/(2*eps*(b+1))
assert C==1639 and 1/F(C)<eps and A>=B**(b+1)/(2*b)
I=F('7.72')
assert sum((I-1)**j/factorial(j) for j in range(70))>F(C+1,2)
assert sum(F(1,factorial(j)) for j in range(30))+F(1,factorial(30))*F(31,30)<F('2.72')
cap=128*F(1875,28)*A*F('2.72')*sum((l+1)**2*(2*I)**l/factorial(l) for l in range(2,48,2))
assert cap<F('1.23e-11')
h=F(1)
for j in range(1,769):h*=F(2*j,2*j+1)
assert 16*h*F(81,768)<F('.054')
print('cap',float(cap),'core bound',float(16*h*F(81,768)))
rng=Random(138); count=0; selected=0; triples=0
for b in [3,5,7,9,11]:
 C=ceil(2*b/B); A=B**(b+1)*max(F(1,2*b),1/(2*eps*(b+1)))
 h=sum(F((-1)**j*comb(b,j),2*j+1) for j in range(b+1))
 def J(x):return sum(F((-1)**j*comb(b,j),2*j+1)*x**(2*j+1) for j in range(b+1))
 for k in range(3,min(b+1,9)+1,2):
  for rep in range(600):
   if rep%3==0: P=[rng.randint(980,1020) for _ in range(3)]+[rng.randint(1,5) for _ in range(k-3)]
   elif rep%3==1:P=[rng.randint(1,10) for _ in range(k-1)]+[rng.randint(80,120)]
   else:P=[rng.randint(1,80) for _ in range(k)]
   den=sum(P)+rng.randrange(0,3); u=F(sum(P),den)
   D={0:1}
   for p in P:
    E=dict(D)
    for x,c in D.items():E[x+p]=E.get(x+p,0)-c
    D=E
   # D can aggregate equal log subset sums; test all attainable vertices,
   # even if their signed multiplicity is zero.
   Z=[(u-F(2*x,den),c) for x,c in D.items()]
   if any(abs(z)<eps for z,c in Z):continue
   S=F(1,2)*sum(c*(1 if z>0 else -1) for z,c in Z)
   core=k==3 and F(max(P),den)<=(u-eps)/2
   assert S==(-2 if core else 0)
   sc=-F(1,2)*sum(c*J(z) for z,c in Z)
   bound=2**(k-1)*A
   for p in P:bound*=min(1,F(C*p,den))
   assert abs(sc+h*S)<=bound
   count+=1
   selected+=min(P)*C<den
   triples+=core
print('exact nonresonant profiles',count,'small-coordinate cases',selected,'core triples',triples)
```

## Next action

Exploit the divisor/complement factorization in C_res without dropping the signed weights; seek a uniform dispersion or a sharper inequality on the central band. Investigate the low signed prefixes independently. In particular a pointwise upper bound on the separate nonnegative core and resonant pieces must use actual arithmetic estimates, not simply the simplex reference identities of FC.
