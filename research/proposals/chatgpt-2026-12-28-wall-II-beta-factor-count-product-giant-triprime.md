# Wall II: exact factor-count reference product and an unconditional giant-triprime upper bound

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `63c563bf1a0d35f516cc435ce0fc219317a23908`.
- **Task ID:** issue #1 / Wall II, primo-radius 3p+3, signed composite estimate for the double-flat kernels.
- **Status:** exact algebraic reference identity and quantified reference-majorant obstruction, checked by exact rational arithmetic; proposed unconditional arithmetic bound for the giant triprime sector, pending independent audit. The balanced composite and low signed-prefix estimates remain open. No effective starting height or Lean verification.
- **Assumptions:** for the arithmetic sector only: standard Selberg upper-bound sieve in the form of [Gyujin Oh, Applications of the Selberg sieve, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf), including its displayed weights and remainder; classical Mertens estimates for primes and the elementary divisor sum for tau_6. The exact reference computation needs just finite differences, Dirichlet simplex monomial integration and polynomial interpolation. For its optional infinite-product limit, Euler's sine product [DLMF 4.22.1](https://dlmf.nist.gov/4.22.E1). The closing criterion inherits only the classical analytic inputs of the previous double-flat note, not RH/EH or an asymptotic for the actual composite rows.
- **Dependencies:** [Double-flat beta kernels](chatgpt-2026-12-28-wall-II-double-flat-beta-kernels.md), called BK, equations (1)–(4) and §4 (the monomial reference); [reciprocal cutoffs](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md), first-prime cap. The new arithmetic giant-sector bound is independent of the unproved estimates (2) and (4) of BK.

## Statement

Retain BK's notation N even, L=log N, w, c=integral w, a_i=w(i/N)log i for i prime, n=N-i, M=cNS(N), r first prime missing from N, beta_r, D_*. In the beta family put a=1 and m>=1 fixed, so that the polynomial f satisfies

    f'(s)=1-(1-s^2)^(m+1), f(0)=0,
    h=1-f(1)=integral_0^1 (1-s^2)^(m+1) ds,
    v=1/(m+2).

For each odd k let C_{f,k} be the actual term of C_f from squarefree n with exactly k factors (k>=3); C_{f,k}=0 for k>2m+3. Define the **reference** R_k by the BK §4 unordered logarithmic simplex integral of the full normalized divisor score Phi_{f,k}, at x/L=1. It is not a bound or actual asymptotic for C_{f,k}/M.

Then the exact factor-count reference generating polynomial is

    sum_{k odd>=3} R_k y^k = h y [1 - product_{j=1}^{m+1}(1-y^2/j^2)].             (1)

In particular, with e_j elementary symmetric polynomials of 1,1/2^2,...,1/(m+1)^2,

    R_{2j+1}=(-1)^(j-1) h e_j, j=1,...,m+1.
    P_m = sum_{R_k>0} R_k = (h/2) product_{j=1}^{m+1}(1+1/j^2),
    Q_m = -sum_{R_k<0} R_k = P_m-h.                                               (2)

P_m is a LOWER bound for the total integral of the positive parts of the pointwise scores, not an upper bound; Q_m is a corresponding lower bound for their negative parts. Both are exactly computable without integration. At m=63 the triprime reference alone is >.17945 and P_63>.19931, whereas the forced lower bound of BK at r=5 and D_*<=4 log 2 beta_5 M/L^2 is >.12048844 before vanishing errors. Thus the BK target .115 cannot be justified by an upper majorant obtained simply by deleting all negative factor-count contributions, even if that majorant were evaluated exactly at the simplex-reference level. The true arithmetic moment is not assumed to equal its reference; this is a quantified limitation of that reference-majorant method, not a Goldbach counterexample.

Second, write C_{f,3}^{giant}(delta) for the actual triprime contribution restricted to q_max>=N^(1/2+delta), with 0<delta<1/2. For all sufficiently large even N,

    0 <= C_{f,3}^{giant}(delta)/M
         <= 5500 (||w||_infty/c) (m+1) (1-4 delta^2)^m.                         (3)

The constant and asymptotic threshold in (3) can be taken independent of m and delta (w fixed); no signed distribution or prime-pair conjecture is used. In particular at m=255, delta=.16, w=30t^2(1-t)^2 on the interval [.211,.239] with t=(i/N-.211)/.028, and zero outside, the right side is <.000103. This w is nonnegative C^1 compactly supported in (.21,.24). The previous double-flat transfer itself still has an ineffective fixed-m threshold, not uniform in m.

## Proof or derivation

### 1. Algebraic product formula

Set b=m+1 and F(z,y)=exp(2y atanh z)=((1+z)/(1-z))^y, as formal power series in z with polynomial coefficients in y. The BK monomial reference identity for an odd monomial s^p gives at each odd k<=p

    R_{p,k}=(2^(k-1) p/k!) [z^p](atanh z)^k.

This follows from k finite differences and integrating the resulting monomials on the (k-1)-simplex: if exponents sum to p-k then the simplex integral is prod(e_i!)/(p-1)!, while averaging independent uniforms on [-1,1] retains even e_i and multiplies by prod(1/(e_i+1)). Summing with y^k and noting that [z^p] of the exponential agrees with its odd part at odd p, we obtain

    sum_{k odd} R_{p,k} y^k = (p/2)[z^p]F(z,y).

For f(s)=sum c_p s^p the complete reference polynomial (including primes) is therefore sum (p c_p/2)[z^p]F. Since f'(s)=1-(1-s^2)^b, it equals

    y - E_b(y),   E_b(y)=(1/2)sum_{j=0}^b (-1)^j binom(b,j)[z^(2j+1)]F(z,y).

E_b is odd and has degree at most 2b+1. For an integer d in [1,b],

    F(z,d)=(-1+2/(1-z))^d.

For every n>=1 its nth coefficient is a polynomial in n of degree at most d-1: explicitly sum_{l=1}^d binom(d,l)(-1)^(d-l)2^l binom(n+l-1,l-1). The j-sum defining E_b(d) is a bth finite difference of a polynomial of degree <b, hence zero. Oddness gives roots -d and zero as well. The derivative at y=0 is

    E_b'(0)=sum_{j=0}^b (-1)^j binom(b,j)/(2j+1)
           = integral_0^1 (1-s^2)^b ds = h>0.

The roots and this nonzero derivative determine the entire polynomial:

    E_b(y)=h y product_{j=1}^b(1-y^2/j^2).

The prime reference is y f(1)=y(1-h), so subtracting it proves (1). Expanding the finite product gives the alternating sign formula. Since the product at y=1 is zero, sum R_k=h. Since sum |R_k|=h(product(1+1/j^2)-1), (2) follows. All these are exact finite-dimensional identities with no convergence or analytic-prime hypothesis.

At fixed j and as m tends to infinity the reference coefficients divided by h tend to the coefficients of y-sin(pi y)/pi, by Euler's sine product (locally uniform convergence of the products, or coefficientwise convergence using sum 1/j^2<infty). Thus asymptotically P_m/h tends to sinh(pi)/(2pi), approximately 1.838; the ratio Q_m/h tends to about .838. This does not exchange m and N in any arithmetic estimate.

### 2. Numerical reference budget and pointwise sign obstruction

Exact rational recurrence h_0=2/3, h_m=h_{m-1}(2m+2)/(2m+3) and elementary-symmetric recursion give the following rounded values:

    m                         63                    255
    h                         .110134513020         .055308211077
    R_3                       .179456534772         .090762734297
    R_5                      -.086605472978        -.044541751253
    R_7                       .019644142606         .010375800907
    R_9                      -.002564761756        -.001405400316
    sum_{k>=11}|R_k|          .000229458169         .000132281283
    P_m                       .199317441650         .101263089566
    Q_m                       .089182928630         .045954878489
    BK forced lower at r=5    .120488441065         .110672537157

In particular the m=63 upper target .115 requires at least .08431 of negative signed reference cancellation against the positive signed groups if evaluated at the reference. Discarding negative reference groups cannot suffice. Pointwise sign is also NOT determined by the factor count. At m=63, the 5-factor normalized log-profile (1,1,1,1,1)/5 has exact rational score <-.62, whereas (33,12,11,10,9)/75 has exact rational score >.164. This refutes a pointwise claim that C_{f,5} may always be dropped because R_5 is negative. Both profiles are interior simplex points; score is polynomial and hence has the same sign on open neighborhoods. Arithmetic rows are not inferred from these profiles.

On the other hand the m=255 choice has positive signed reference budget <.101264, below the conditional forced lower .11067253. It opens a factor-count route with slack, but still requires actual estimates including positive parts within nominally negative groups. In particular its tiny reference tail for k>=11 is NOT an arithmetic tail estimate.

### 3. Exact finite-difference localization of triprimes with a giant factor

Let n=q_1 q_2 q_3 squarefree, q_1 the largest, and t_j=log(q_j)/L, u=t_1+t_2+t_3=log(n)/L<1. Since f is odd, the actual full divisor sum equals L times

    Phi=f(u)-f(u-2t_1)-f(u-2t_2)-f(u-2t_3).

If q_1>=N^(1/2+delta), put A=2t_1-u>=2delta>0. Then u=A+2t_2+2t_3 and the exact finite difference is

    Phi=f(A+2t_2+2t_3)+f(A)-f(A+2t_2)-f(A+2t_3)
       = integral_0^(2t_2) integral_0^(2t_3) f''(A+s+t) dt ds.

For a=1, f''(z)=2(m+1)z(1-z^2)^m>=0 on [0,1]. All integration arguments lie in [A,u] subset [2delta,1]; therefore

    0 <= Phi <= 8(m+1)t_2 t_3 (1-4delta^2)^m.                         (4)

No sign or cancellation assumption enters this part. The product t_2 t_3 is important: without it the sum over the small factors would pay divergent reciprocal-prime masses.

### 4. Uniform arithmetic majorant for the two remaining prime forms

Put d=q_2 q_3 (unordered, distinct), X=N/d. Then d<=sqrt(N), X>=sqrt(N). It suffices to upper bound the primes q in [.76X,.79X] such that N-dq is prime in [.21N,.24N]. All source primes i are coprime to N since 4<N/i<5; thus (d,N)=1 and d odd. The polynomial q(N-dq) has exactly nu(l)=1 zero class modulo a prime l|Nd, and 2 otherwise. In particular nu(2)=1. For squarefree e the count on the interval has main term Y nu(e)/e and absolute remainder <=nu(e), where Y=.03X; this follows directly by CRT and the integer count in an interval.

Here is a uniform, deliberately loose constant from Selberg's sieve. Set R=X^(1/4), z=R^(1/8)=X^(1/32). Use primes <=R and the cutoff R. In the notation of the stated Theorem 1.1 take f_sieve(e)=e/nu(e) and f_1 the convolution with mu. Then the usual denominator is

    G(R)=sum_{e<=R, e squarefree} prod_{l|e} nu(l)/(l-nu(l)).

The explicit weights of the theorem satisfy |lambda_e|<=prod_{l|e} (1-nu(l)/l)^(-1)<=3^omega(e), since the ratio of the restricted G sum in the numerator to G(R) is <=1. Consequently the remainder bound is

    sum_{d1,d2<=R} 3^omega(d1) 3^omega(d2) nu(lcm(d1,d2))
    <= (sum_{e<=R} 6^omega(e))^2 << R^2 (log R)^10 = o(X/log^2 X),

using 6^omega(e)<=tau_6(e) and its elementary sum O(R log^5 R). The bound is independent of d,N. Both prime values are >R for sufficiently large X, so they are counted by the sifted set.

Restrict the denominator to squarefree products of primes <=z. Under the product probability in which each such prime l is independently included with probability nu(l)/l, the expected log product is <=2 sum_{l<=z} log(l)/l=(2+o(1))log z. By Markov, at least half of its total weight lies at products <=R (since log z=log R/8). Thus

    G(R) >= (1/2) product_{l<=z}(1-nu(l)/l)^(-1).

The inverse of the latter product is bounded by

    product_{l<=z}(1-nu(l)/l)
       <= (1+o(1)) e^(-2gamma) S(Nd)/(log z)^2
       <= (1+o(1)) S(Nd)/(log z)^2.

Indeed its local factor divided by (1-1/l)^2 is the truncated Goldbach singular factor for Nd; the factors at omitted primes l|Nd exceed 1 in the full singular series, while the other omitted factors have product 1+O(sum_{l>z}1/l^2) after inversion. Hence the inequality is uniform, including when Nd varies with X. Mertens' product supplies the displayed asymptotic. Here S(Nd)=2 C_2 prod_{odd l|Nd}(l-1)/(l-2), bounded below by 2 C_2>0.

With log z=(log X)/32, the main sieve term is <=(61.44+o(1)) S(Nd) X/log^2 X, since Y=.03X. The negligible remainder and harmless endpoint choices are absorbed with ample slack. We have proved for all sufficiently large X, uniformly in these d,N,

    # {q, N-dq both prime in the intervals}
       <= 128 S(Nd) X/log^2 X.                                     (5)

No distribution in arithmetic progressions is used here; the sieve runs over the single variable q. The threshold for (5) is absolute, not specified numerically.

### 5. Sum of the giant triprime rows

Multiplying (4) by L and the source weight a_i<=||w||_infty L cancels the two L denominators in t_2 t_3. Sum (5) over unordered pairs of distinct small primes, dropping the lower cutoff on q and requiring only d<=sqrt(N). We have log X>=L/2 and S(Nd)/S(N)<=8/3 because d contains at most two distinct odd primes, with the maximum ratio from 3 and 5. Hence

    C_{f,3}^{giant}
      <= 8(m+1)||w||_infty (1-4delta^2)^m
         * 512 * (8/3) S(N)N/L^2
         * sum_{q_2<q_3<=sqrt N} log(q_2)log(q_3)/(q_2 q_3).

The final sum is <= (1/2)(sum_{q<=sqrt N}log q/q)^2 <= L^2/2 for sufficiently large N by Mertens. Divide by M=cNS(N): 8*512*(8/3)/2 <5500, proving (3). In the uniformity claim, all thresholds in the sieve and Mertens comparisons depend only on N (X>=sqrt N), not on m or delta; the kernel bound (4) is exact for all m>=1.

For the specified weight c=.028, ||w||_infty=15/8, so ||w||_infty/c=1875/28. With delta=4/25 and m=255, exact rational arithmetic bounds

    5500*(1875/28)*256*(1-4*(4/25)^2)^255 < .000103.

This is a new actual uniform sector estimate, unlike a comparison to a simplex reference, albeit with an unspecified starting height.

## First unsupported estimate / gaps

At m=255 write C_{3,bal}=C_{f,3}-C_{f,3}^{giant}(.16). A concrete sufficient set of remaining **pointwise** inequalities, on r=5 and for all sufficiently large N, is

    D_* <= 4 log 2 beta_5 M/L^2,
    C_{3,bal}/M <= .092,
    C_{f,7}/M <= .011,
    sum_{k odd>=5, k!=7} C_{f,k}/M <= .006.

Together with (3) these yield C_f/M<.109103, contradicting the forced lower >.11067253-o(1) from BK on an empty window. None of these four displayed estimates has been proved here. This is one possible quantitative allocation, not a necessary condition, and it does not cover growing r. It would be wrong to infer the third or fourth from the reference values or from the negative reference signs. The new estimate removes only the giant triprime sector, not the balanced sector or the higher odd-factor tail. In particular no isolation of N by averaging is claimed. The fixed-degree BK transfer, and any quantitative threshold for the final criterion, remain subject to the prior audit and ineffective BV.

## Quantitative gain (or quantified obstruction)

- Exact factor-count generating product: all signed reference coefficients and their cancellation are now transparent. At m=63 the naive reference nonnegative majorant costs at least .199317, not .110135; even the triprime reference exceeds the target .115. The sign counterexample for five factors rules out deleting that group pointwise. At m=255 the positive *signed group* budget is .101263, permitting a looser conditional allocation.
- Unconditional paper bound (3) for actual giant triprimes, exponentially small in the chosen kernel parameter. With fixed m=255, q_max>=N^.66 costs <.000103 M for the specified window, with no parity distribution input. The remaining triprime estimate must concentrate on q_max<N^.66; the arithmetic upper bound is uniform over even N for sufficiently large N.

## Finite checks

91 exact factor-count reference identities for m=0..12 via independent monomial coefficient integration, integer-root identities, exact positive and negative five-factor profiles, exact rational budget for m=63 and m=255, and 500 exact rational giant-sector finite-difference tests (including log(n)/L<1). These concern identities and the pointwise kernel bounds, not the analytic sieve's numerical starting height. No Lean/lake executable locally. Previous research-head CI run 52283342090 passed; this is not a formalization of the analytic note. The latest visible bounded API run 52242977483 remains failed with no artifact (previously reported 900s timeout; pre-call conservative estimate USD 2.380952; actual spend unknown). No paid call or rerun.

```python
from fractions import Fraction as F
from math import factorial,comb
from itertools import product
from random import Random
def h_of(m):
 h=F(1)
 for j in range(1,m+2): h*=F(2*j,2*j+1)
 return h
def e_of(M):
 e=[F(1)]+[F(0)]*M
 for j in range(1,M+1):
  for i in range(j,0,-1):e[i]+=e[i-1]/j**2
 return e
def ref(p,k):
 m=(p-k)//2
 b=[F(1)]+[F(0)]*m
 for _ in range(k):
  b=[sum(b[i-j]/(2*j+1) for j in range(i+1)) for i in range(m+1)]
 return F(2**(k-1)*p,factorial(k))*b[m]
def coeff(m):
 M=m+1
 return {2*j+1:F((-1)**(j+1)*comb(M,j),2*j+1) for j in range(1,M+1)}
def score(m,weights):
 x=[F(q,sum(weights)) for q in weights]
 fs=coeff(m)
 return sum((-1)**sum(bits)*sum(c*(1-2*sum(b*t for b,t in zip(bits,x)))**p for p,c in fs.items())/2 for bits in product((0,1),repeat=len(x)))
n=0
for m in range(0,13):
 h=h_of(m); e=e_of(m+1);fs=coeff(m)
 for j in range(1,m+2):
  k=2*j+1
  want=h*(-1)**(j-1)*e[j]
  got=sum(c*ref(p,k) for p,c in fs.items() if p>=k)
  assert got==want
  n+=1
 for u in range(-m-1,m+2):
  # product form agrees with reference polynomial at all integer roots
  val=sum(h*(-1)**(j-1)*e[j]*u**(2*j+1) for j in range(1,m+2))
  assert val==h*u
print('exact factor-count identity tests',n)
assert score(63,[1]*5)<F('-.62')
assert score(63,[33,12,11,10,9])>F('.164')
print('5-factor shapes',float(score(63,[1]*5)),float(score(63,[33,12,11,10,9])))
for m in [63,255]:
 h=h_of(m); e=e_of(m+1);v=F(1,m+2)
 pos=h*sum(e[1::2]); neg=h*sum(e[2::2])
 lo=(F(1,2)+h-v/2)/5
 assert pos-neg==h
 print('m',m,'h',float(h),'R3',float(h*e[1]),'R5',float(-h*e[2]),'R7',float(h*e[3]),'R9',float(-h*e[4]),'P',float(pos),'minus',float(neg),'tail>=11',float(h*sum(e[5:])),'lower',float(lo))
 if m==63:
  assert pos>F('.19931') and neg>F('.08918') and h*e[1]>F('.17945')
 else:
  assert pos<F('.101264') and lo>F('.11067253')
ratio=F(1875,28)
cap=5500*ratio*256*(1-4*F(16,100)**2)**255
assert cap<F('.000103')
print('giant cap',float(cap))
# independent exact finite difference checks and giant majorant, k=3
rng=Random(138)
for _ in range(500):
 m=rng.randrange(1,10); d=rng.randrange(1,50); b=rng.randrange(1,50); c=rng.randrange(1,50)
 # Relative log profile in [0,1], giant d+b+c, x/L can be less than 1
 L=d+2*b+2*c+rng.randrange(0,30)
 a=F(d,L); B=F(b,L); C=F(c,L);u=a+2*B+2*C
 fs=coeff(m);f=lambda s:sum(co*s**p for p,co in fs.items())
 sc=f(u)+f(a)-f(a+2*B)-f(a+2*C)
 assert 0<=sc<=8*(m+1)*B*C*(1-a*a)**m
print('giant finite-difference tests',500)
```

## Next action

Attack the balanced triprime window q_max<N^.66 with its exact nonnegative convex finite difference and the low prefixes simultaneously. A second candidate is the higher odd-factor giant sector: on q_max>N^(1/2+delta) the full score is a finite difference of order k-1 in positive arguments, suggesting a similar derivative-localization bound at each fixed k; that bound must be made quantitative before using it, and uniformity up to degree 513 cannot be assumed. Do not replace the remaining signed arithmetic sums by the now-exact reference.
