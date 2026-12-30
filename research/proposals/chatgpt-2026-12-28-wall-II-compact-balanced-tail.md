# Wall II: absolute high-omega tail and compact log-profile reduction of the remaining balanced moment

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `8850724238ecc0a0058d9777d745d730cb309a27`.
- **Task ID:** issue #1, Wall II, primo-radius 3p+3; directly bound actual balanced composite rows, starting with their high-factor-count and microscopic-log tails.
- **Status:** proposed unconditional (fixed-parameter, uniform-as-N->infty) arithmetic tail estimates, with exact rational certificates and independent algebra checks below; pending independent audit. The remaining compact moment and signed-prefix estimate are NOT established. No effective starting height or Lean verification.
- **Assumptions:** classical Mertens prime sums; ordinary Cauchy derivative estimate for a polynomial; the uniform Selberg upper sieve in [Beta factor-count product and giant triprimes](chatgpt-2026-12-28-wall-II-beta-factor-count-product-giant-triprime.md) (FC), §4, using [Gyujin Oh, Applications of the Selberg sieve, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf). Its error and local factors are rechecked below for d above sqrt(N). No EH/RH or signed prime distribution assumption.
- **Dependencies:** FC §4; [All odd giant sector](chatgpt-2026-12-28-wall-II-all-odd-giant-sector.md) (AG), for the independent giant-sector bound; [Double-flat beta kernels](chatgpt-2026-12-28-wall-II-double-flat-beta-kernels.md) (BK), (1)–(3), only for the conditional closing test. This note does not use the reference moment as an upper bound.

## Statement

Retain the notation N even, L=log N, n=N-i, i prime in the weighted source window, a_i=w(i/N)log i, c=integral w, M=c N S(N). Use the same beta kernel as AG's explicit choice:

    b=768, f'(s)=1-(1-s^2)^b, f(0)=0, degree 1537,
    h=integral_0^1 (1-s^2)^b ds=.031963355479... ,
    w=30 t^2(1-t)^2 on [.211,.239], t=(i/N-.211)/.028;
    w=0 outside, c=.028, ||w||_infty/c=1875/28.

For squarefree n let Score_f(n)=sum_{d|n} mu(d)(L/2)f((log n-2log d)/L). Only odd k=omega(n)<=1537 have nonzero scores. Define A_tail(K) as the actual sum of a_i |Score_f(n)| over squarefree odd k>=K (so K>=3). The following new proposed absolute arithmetic bound holds:

    limsup_{N even -> infinity} A_tail(49)/M < .0004,
    limsup_{N even -> infinity} A_tail(51)/M < .000018.             (1)

In particular this is an estimate on actual rows, without assuming any cancellation across k or replacing a signed moment by its simplex reference. All factors in the sum may lie below N^.66; the proof covers balanced rows as well as giants.

Let A_tiny be the actual corresponding absolute sum restricted to 3<=k<=47 odd and q_min<=N^eta, eta=10^(-17). Then

    limsup A_tiny/M < .000114.                                      (2)

The extremely small eta is a deliberate fixed cutoff to keep a certified budget, NOT a practical finite-height threshold. Together with AG's A_giant/M<1.2e-7 eventually for q_max>=N^.66, (1)–(2) reduce the signed composite C_f to

    C_compact = sum of a_i Score_f(n) on squarefree n,
                  k=3,5,...,47, all factors q satisfying
                  N^(10^(-17)) < q < N^.66.

The total absolute discarded cost is <.000515 M for all sufficiently large even N (from .0004+.000114+1.2e-7 <.000515). If r=5 and the low-prefix hypothesis D_*<=4 log 2 beta_5 M/L^2 holds, then by BK, an empty source window forces

    C_compact/M >= .106262632084... - .000515 - o(1)
                > .10574 eventually.                              (3)

Thus the two genuine remaining estimates are the low-prefix inequality and C_compact/M<=.105 (or any fixed number below .10574). This would handle the r=5 subfamily. Neither of these is asserted by (1) or (2).

## Proof or derivation

### 1. Mixed finite differences with a selectable derivative subset

On [-1,1] let J(s)=integral_0^s (1-v^2)^b dv, so f(s)=s-J(s), J odd and ||J||_infty=h. The linear term cancels exactly for squarefree k>=2. Set t_j=log q_j/L and u=sum t_j=log n/L<1. The full normalized score is 1/2 times the k-fold signed difference of -J at arguments u-2sum_{j in I}t_j in [-1,1].

Suppose for 0<=s<=k the derivative bounds ||J^(s)||_infty <= h C^s hold, for some C>=1. Apply the integral finite difference only in those coordinates with C t_j<1, and the trivial sup-norm difference (factor 2 per coordinate) in the others. All intermediate integral arguments remain in [-u,u]. This gives the exact pointwise majorant

    |Score_f(n)|/L <= 2^(k-1) h prod_{j=1}^k min(1,C t_j).          (4)

This mixed bound prevents paying a factor of C for every prime factor, unlike using the highest derivative on every coordinate; small factors still carry enough log weight to integrate at zero.

To verify the derivative bounds, write H(s)=(1-s^2)^b and J'=H. For all orders, with r=s-1>=0, Leibniz as in AG gives ||H^(r)||_infty <= (2b)^r when r<=b, and <=4^b b^r when r>b, because for the first range one factors (1-s^2)^(b-r) and sums remaining binomial powers to 2^r (valid on [-1,1]); for the second range the residual degree is 2b-r. Thus ||H^(r)|| <= (4b)^r always (higher derivatives vanish). At b=768, h*3072>1 and C=3072 works for every k<=1537.

For moderate k one can substantially sharpen C using a complex-variable bound. For real s in [-1,1] and complex z=a+iy, |z|<=R<=1/3, write x=s+a. Then

    |1-(s+z)^2|^2 = (1+y^2)^2 + x^4 - 2(1-y^2)x^2
                    <= (1+y^2)^2 <= (1+R^2)^2,

because x^2<=(1+R)^2<=2(1-R^2)<=2(1-y^2). So |H(s+z)|<=exp(b R^2). For r>=1 choose R=sqrt(r/(2b))<=1/3 whenever r<=2b/9. Cauchy's derivative estimate yields

    ||H^(r)||_infty <= r! (2 e b/r)^(r/2) <= (2 e b r)^(r/2).

For k<=100 this applies to every 1<=r<=k-1. Since 2e<6, any integer C with C^2>=6b(k-1), hC>=1 bounds J derivatives as required (r=0 is ||H||=1). The following convenient choices are all valid:

    maximum k         20   40   48   60   80   100   degree 1537
    C                304  430  471  526  608  680   3072

The last column uses the global derivative estimate, not the small-circle estimate. This is fixed b, so no interchange of large N and growing derivatives.

### 2. Sieve the largest factor even in the balanced case

For squarefree n=q_1...q_k with q_1 the unique largest factor, let l=k-1 and d=q_2...q_k. Since q_1>=n^(1/k), we have d<=n^(1-1/k)<=N^(1-1/k) and X=N/d>=N^(1/k). For an actual row d is odd and coprime to N (4<N/i<5). The only remaining prime constraints are q_1 prime in [.76X,.79X] and N-dq_1 prime. The Selberg bound (FC §4) is

    # {q,N-dq both prime in these intervals} <=128 S(Nd) X/log^2 X. (5)

Although formerly used for d<=sqrt(N), the proof of (5) applies to this larger modulus: it uses no progression theorem or assumption on d/X. In the variable q the local polynomial q(N-dq) has one root modulo p|Nd and two otherwise; CRT gives remainder <=nu(e), independent of d. Both prime values on this interval are >X^1/4 for sufficiently large X, even if d>X. The explicit Selberg weights at R=X^1/4 have total error O(R^2 log^10 R); the denominator from primes <=X^1/32 and Mertens gives interval main coefficient <=61.44+o(1), hence 128. Thus there is an absolute X_0 and the proof applies simultaneously to our finitely many k<=1537 for N sufficiently large that N^(1/1537)>=X_0. The interval for q may be extended as in (5), dropping the requirement that it actually be largest. The size constraint on d is preserved to justify log X>=L/k. This is an upper sieve, not a count of prime pairs at lower density.

Since a_i<=||w||_infty L and (4) has scale L, the L^2 cancels log^2 X at cost at most k^2. Drop the largest factor in its product of min terms. S(Nd)/S(N)=prod_{q|d}(q-1)/(q-2), as d odd squarefree coprime to N. Therefore the normalized kth absolute sum is at most

    128 (||w||_infty/c) h k^2 2^(k-1)
      * sum_{unordered distinct small primes, prod q_j<=N}
                  prod [ (q_j-1)/(q_j-2) * min(1,C log(q_j)/L)/q_j ].

The weaker product cutoff <=N is sufficient in this last upper bound; it is applied only after extracting the uniform k^2. This avoids treating moduli d>N^(1-1/k) as eligible to (5). If q_min<=N^eta, one of these small factors is <=N^eta.

### 3. Tilted logarithmic simplex mass and tail formula

Recall from AG the weak convergence on [0,1] of positive measures

    nu_N=(1/L) sum_{3<=q<=N prime} [(q-1)/(q-2)] (log q)/q delta_(log q/L)

to ordinary Lebesgue measure, by Mertens log-weight sums; the extra correction sum log q/[q(q-2)] converges. For fixed C define g_C(t)=min(1,Ct)/t for t>0, g_C(0)=C. This is continuous and bounded on [0,1]. Thus the small-factor weight measure g_C nu_N converges to g_C(t)dt. The product constraint corresponds to sum small t_j<=1. For lambda>0, multiplying the product by e^(lambda(1-sum t_j))>=1 on that simplex gives an upper bound with no constraint. Divide by l! for unordered distinct factors, after extending to repeats on the upper side. The resulting limiting mass is bounded by

    e^lambda I(C,lambda)^l/l!,
    I(C,lambda)=integral_0^1 e^(-lambda t) g_C(t) dt
               <= integral_0^1 g_C(t)/(1+lambda t) dt
               = (C/lambda)log(1+lambda/C) + log((C+lambda)/(1+lambda))
               <= 1+log((C+lambda)/(1+lambda)).

This uses e^x>=1+x and log(1+x)<=x. On the weak-convergence step all degrees, C, lambda and thresholds are fixed; there is no N-dependent number of terms. The small-factor event with at least one t_j<=eta is bounded by a union over the l coordinates, whose tilted small mass is <=C eta. This again passes to the limit by weak convergence since eta is fixed and the limiting measures have no atoms.

Put scale=128(||w||_infty/c)h. We have proved the following **actual arithmetic** bounds for each odd k=l+1>=3:

    limsup A_k/M <= scale e^lambda k^2 (2 I)^l/l!,
    limsup A_k(t_min<=eta)/M
       <= scale e^lambda k^2 2^l l C eta I^(l-1)/l!.              (6)

They apply to balanced rows as well as all others. The estimates are upper bounds on absolute weighted row scores. They do not rely on the formula for signed references R_k. The high-k saving here is the unordered-factor factorial plus the mixed derivative saturation; using only the full high-order derivative bound loses it.

### 4. Certificates for the actual tail and tiny strip

Use lambda=8, e^8<3000, h<.032. The rational upper bounds for I from above are respectively

    k<=60: C=526, I<5.09;
    k<=80: C=608, I<5.23;
    k<=100: C=680, I<5.34;
    all other k<=1537: C=3072, I<6.84.

These inequalities follow by lower Taylor sums for exp(A-1) compared to (C+8)/9; the exact code below verifies them. Sum the first bound in (6) over even l>=48 (k>=49). For l>=100, extend to infinity, with t(l)=(l+1)^2 (13.68)^l/l!: the ratio t(l+2)/t(l) decreases and <1 at l=100, so the geometric tail estimate is t(100)/(1-t(102)/t(100)). For the finite ranges use x=2I equal to 10.18,10.46,10.68. The resulting scale*3000 times sum is <.000392640. Starting from l=50 instead is <.000017925. This proves (1), allowing modest slack for the limsup.

For 3<=k<=47 use lambda=2, e^2<7.4 and the choices (C,I)=(304,5.63) if k<=20, (430,5.98) if 20<k<=40, (471,6.07) otherwise. The second bound in (6), summed over even l=2..46, yields <1.134794e13 eta. At eta=10^(-17) the cost is <.000113480, proving (2). The cutoff is very conservative; no more useful finite-height claim is implied by it.

Finally AG gives the absolute giant bound <1.2e-7 M for sufficiently large N. Absolute costs can be added even for overlapping sets. Thus the discarded cost is eventually <.000515M. Under the same fixed-m low-prefix condition as BK, the forced empty-window lower bound is beta_5(1/2+h-v/2)-o(1) with v=1/(b+1), beta_5>=1/5. Subtract the discarded cost; this gives (3) and the conditional criterion.

## First unsupported estimate / gaps

The interior signed weighted composite moment over 23 odd counts 3,5,...,47 is still not uniformly bounded above by .105 M. The two-dimensional low signed-prefix hypothesis D_*<=4 log 2 beta_5 M/L^2 is also unproved. The present estimates address actual tails, not these two principal remaining inequalities. In particular neither the tiny-factor cutoff nor the high-k cutoff establishes any substantial upper bound for the absolute contribution of low-count interior profiles. The fixed eta is minuscule and the starting height unspecified; no finite computation constitutes a proof of Goldbach. The sieve and BK transfer also need independent audit; BK contains ineffective BV. This is a conditional fixed-r criterion, not an isolated-height Wall II closure or a proof for all r.

## Quantitative gain (or quantified obstruction)

A new mixed finite-difference/sieve estimate controls the actual high-factor-count tail in absolute value, including rows with all factors below N^.66. For the degree-1537 kernel it replaces the 768 possible odd composite factor counts with just 23 (3 through 47), at loss <.0004 M; the microscopic-log strip costs <.000114 M, and AG already removed the giant strip at loss <1.2e-7 M. The remaining compact moment must be <.105 M to close the r=5 criterion if the low-prefix inequality is supplied. The conditional margin after all three discarded sectors exceeds .00074 M. This is not a new proof of those remaining bounds.

## Finite checks

Exact rational certificates for all log/exp inequalities, kernel derivative constants, the two high-count caps and microscopic-log cap. 1701 exact rational complex-modulus checks of the Cauchy circle inequality and 500 exact mixed finite-difference log-profile checks, including tiny log fractions; no failures. No local Lean/lake executable available. The preceding AG branch CI run 52294275414 passed (not a formalization of this analytic proof). Latest bounded API run 52242977483 remains failed with no artifact (previously 900s timeout and guard estimate USD 2.380952; actual spend unknown); no new paid call or rerun.

```python
from fractions import Fraction as F
from math import factorial,comb
from random import Random
# Exact certificates for log and exp bounds.
def exp_lower(t,n=50):return sum(t**j/factorial(j) for j in range(n+1))
def exp_upper(t,n=50):
 a=exp_lower(t,n);r=t/(n+2)
 assert r<1
 return a+t**(n+1)/factorial(n+1)/(1-r)
assert exp_upper(F(8))<3000
assert exp_upper(F(2))<F('7.4')
# I<=1+ln((C+lam)/(1+lam)) < A
for C,lam,A in [(526,8,F('5.09')),(608,8,F('5.23')),(680,8,F('5.34')),(3072,8,F('6.84')),
                (304,2,F('5.63')),(430,2,F('5.98')),(471,2,F('6.07'))]:
 assert exp_lower(A-1)>F(C+lam,1+lam)
for C,k in [(304,20),(430,40),(471,48),(526,60),(608,80),(680,100)]:
 assert C*C>=6*768*(k-1)
h=F(1)
for j in range(1,769):h*=F(2*j,2*j+1)
assert F('.03')<h<F('.032')
scale=128*F(1875,28)*F('.032')
def t(l,x):return (l+1)**2*x**l/factorial(l)
def tail(k0):
 s=sum(t(l,F('10.18')) for l in range(k0-1,60,2))
 s+=sum(t(l,F('10.46')) for l in range(60,80,2))
 s+=sum(t(l,F('10.68')) for l in range(80,100,2))
 y=F('13.68')
 s+=t(100,y)/(1-t(102,y)/t(100,y))
 return scale*3000*s
assert tail(49)<F('.0004')
assert tail(51)<F('.000018')
s=F(0)
for l in range(2,48,2):
 k=l+1
 C,A=(304,F('5.63')) if k<=20 else (430,F('5.98')) if k<=40 else (471,F('6.07'))
 s+=(l+1)**2*2**l*l*C*A**(l-1)/factorial(l)
tiny=scale*F('7.4')*s/F(10**17)
assert tiny<F('.000114')
print('k>=49 cap',float(tail(49)),'k>=51 cap',float(tail(51)),'tiny strip cap',float(tiny))
# Cauchy circle modulus bound on rational grid
n=0
for s in [F(j,10) for j in range(-10,11)]:
 for a in [F(j,15) for j in range(-5,6)]:
  for y in [F(j,15) for j in range(-5,6)]:
   if a*a+y*y>F(1,9):continue
   u=s+a
   norm2=(1-u*u+y*y)**2+(2*u*y)**2
   assert norm2<=(1+y*y)**2
   n+=1
print('Cauchy modulus checks',n)
# Check mixed finite-difference majorant in exact rational arithmetic
rng=Random(138); count=0
for b in range(1,8):
 coeff={2*j+1:F((-1)**(j+1)*comb(b,j),2*j+1) for j in range(1,b+1)}
 h=F(1)
 for j in range(1,b+1):h*=F(2*j,2*j+1)
 C=4*b
 for k in range(3,min(2*b+1,11)+1,2):
  for _ in range(20):
   P=[rng.randint(20,100) if rng.random()<.6 else rng.randint(1,3) for i in range(k)]
   den=sum(P)+rng.randrange(0,50); u=F(sum(P),den)
   a={0:1}
   for p in P:
    nxt=dict(a)
    for x,c in a.items():nxt[x+p]=nxt.get(x+p,0)-c
    a=nxt
   score=F(1,2)*sum(c*sum(co*(u-F(2*x,den))**j for j,co in coeff.items()) for x,c in a.items())
   cap=2**(k-1)*h;nontrivial=0
   for p in P:cap*=min(1,F(C*p,den))
   assert abs(score)<=cap
   count+=1
print('mixed difference tests',count)
```

## Next action

The remaining task is no longer a high-factor-count tail: it is a compact small-dimensional signed prime-factor moment (23 fixed factor counts). For this compact region one can partition the simplex into boxes away from the zero-factor boundary and try to obtain conditional or pointwise counts for the signed differences, with explicit constants for the remaining .105 budget. In parallel attack the low-prefix correlation directly. A separate upper sieve for each positive shape alone is not a proof of the signed upper bound; it must be tested numerically/theoretically against the reference-majorant obstruction from FC.
