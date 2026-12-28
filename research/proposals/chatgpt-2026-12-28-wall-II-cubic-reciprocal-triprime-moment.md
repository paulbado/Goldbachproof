# Wall II: a cubic reciprocal moment removes the critical strip at the uniform deficit scale

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `5e5b86581871b27078191dfaf3a37918b2e159b2`.
- **Task ID:** issue #1, Wall II, primo-radius 3p+3; replace the critical-strip signed estimate by an odd-composite moment and low-range signed prefixes.
- **Status:** proposed unconditional paper identity and necessary inequalities, pending independent audit. No upper bound on the new moment or on the low-range signed prefixes; no effective starting height or Lean verification.
- **Assumptions:** classical maximal Bombieri–Vinogradov (Sedunova, [Theorem 1.1, p. 636](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3)); classical PNT and Mobius zero-free-region error; Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), Theorem 2 (Brun–Titchmarsh). Only standard finite-difference and partial-summation identities besides these inputs. No Maynard large-modulus estimate, RH, EH or parity model assumed.
- **Dependencies:** [Reciprocal cutoffs](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md) (RC), especially §§2–5, [strip coverage](chatgpt-2026-12-28-wall-II-reciprocal-strip-coverage.md) (SC), §1, and [large-prime reciprocal sector](chatgpt-2026-12-28-wall-II-large-prime-reciprocal-sector.md) (LP), §1. Unlike [the absolute-majorant obstruction](chatgpt-2026-12-28-wall-II-rough-cell-majorant-obstruction.md), the new cutoff vanishes to order three at the reciprocal midpoint, so it does not require sharpening that majorant. It changes the observable and introduces a genuine triprime moment.

## Statement

Use RC notation: even N, L=log N, ell=log L, w nonnegative nonzero C^1 compactly supported in (.21,.24), c=integral w, a_i=w(i/N) log i for i prime, n=N-i, x=log n, S=S(N), M=cNS and K the greatest power of two <=sqrt(N)/L^B with B sufficiently large and fixed. Write r for the least prime missing from N, and beta_r and rho as in RC:

    A_1=sum_i a_i mu(n), rho=1-A_1/(cN),
    beta_r=1-(1-1/r) product_{q not dividing Nr}(1-1/(q(q-1))).

Here G denotes the usual prime-pair sum. Define the positive cubic scores

    G3 = sum_{n prime} a_i (log n)^3/L^2,
    H3 = (24/L^2) sum_{n=q1 q2 q3 squarefree} a_i log q1 log q2 log q3,

where each unordered factorization is counted once. Thus G3>0 iff G>0. For t in the source window and integer d, set

    A_d(t)=sum_{i<=t, d|n} a_i mu(n),
    x_d(t)=1_{(d,N)=1} mu(d)(A_d(t)-A_1(t)/phi(d)).
    D_* = max_{dyadic b<K} max_{b<=u<=2b} max_{.21N<=t<=.24N}
                             sum_{b<d<=u} x_d(t).

The empty prefix gives zero. D_* dominates the old D_low, but is a potentially stronger test because it also maximizes over source prefixes.

Uniformly for all sufficiently large even N,

    (G3+H3)/M >= 3rho
          - (L^2/(16 log 2)+O_B(L ell)) D_*/M
          - O_w,B((|rho| ell+1/r)/L + ell^5/L^2).                       (1)

In particular this gives a necessary triprime test at the same uniform scale even for growing r. Suppose along any sequence of empty windows, with fixed 0<eta<8 log 2,

    D_* <= (8 log 2-eta) beta_r M/L^2.

Then

    H3/M >= (5/2+eta/(16 log 2)-o(1)) beta_r.                            (2)

If in addition rho=1-o(1), the stronger consequence is

    H3/M >= 3 - (1/2-eta/(16 log 2)) beta_r - o(1)
          >= 5/2+eta/(16 log 2)-o(1).                                  (3)

For reference, the unordered Hardy–Littlewood volume for H3/M is exactly 2 (calculation below; NOT an asymptotic for the true prime-conditioned rows). Hence in subfamilies where rho tends to one, a failure with the displayed prefix bound forces a weighted triprime excess of at least 25 percent over its reference. Unlike the preceding two-length test this isolates a single factor count, and uses no unknown large reciprocal-strip sum. The hypotheses on D_* and rho, and a suitable actual upper bound for H3, are unproved.

## Proof or derivation

### 1. A polynomial with exact reciprocal oddness

For each n in the window use the polynomial

    F_x(t) = (4/L^2)(x/2-t)^3,   x=log n.

It is antisymmetric under t -> x-t. If n is squarefree with k prime factors, its complete signed divisor sum is a k-fold finite difference of a polynomial of degree three:

    sum_{d|n} mu(d) F_x(log d)
       = x^3/L^2                        if k=1,
         24 product_{q|n} log q/L^2      if k=3,
         0                              otherwise.                    (4)

For even k, reciprocity with mu(n)=+1 cancels it. For k>3 the finite difference vanishes, and for k=3 only the leading coefficient -4/L^2 contributes, with (-1)^3 3! times the product of the increments. In particular all nonzero complete scores are positive.

For all n multiply the ordinary sum by mu(n)^2. In the part d>=n/K use the reciprocal divisor e=n/d; for squarefree n, mu(d)=mu(n)mu(e) and F_x(log d)=-F_x(log e). Thus for n>1,

    mu(n)^2 sum_{d|n} mu(d) F_x(log d)
     = (mu(n)^2-mu(n)) sum_{d|n,d<=K} mu(d) F_x(log d)
       + mu(n)^2 sum_{d|n,K<d<n/K} mu(d) F_x(log d).                    (5)

The formula includes both endpoints (which are disjoint for large N); nonsquarefree rows contribute zero on both sides. In the strip |x/2-log d| <= B ell+O(1), so |F_x(log d)| <<_B ell^3/L^2. For every eligible d in this strip, d<=N/K and the reduced progression count by Brun–Titchmarsh is sum_{i=N mod d} a_i <<_w N/phi(d), since log(N/d)~L/2. All source i are coprime to N as 4<N/i<5. The sum of 1/phi(d) over K<d<N/K is O_B(ell^2), by d/phi(d)<<ell and the O(ell) harmonic length. Thus the entire last term of (5), summed against a_i, costs

    O_w,B(M ell^5/L^2) = o(M/L).                                        (6)

This uses an absolute count, but for the NEW cubic kernel, not the old linear kernel whose positive majorant was shown too large. The reciprocal identity (4) changes the target to G3+H3.

### 2. The two small-modulus scalar polynomials

For d squarefree coprime to N define p_d as in SC,

    p_d= (1/d) product_{q not dividing Nd}(1-1/(q(q-1))).

For real x in the source range put

    P(x)=sum_{d<=K,(d,N)=1} mu(d) p_d F_x(log d),
    Q(x)=sum_{d<=K,(d,N)=1} mu(d) F_x(log d)/phi(d),

with p_d used only on squarefree support. The ordinary term of (5) is

    integral w(t/N) P(log(N-t)) dt + O_w,B(M/L^5).                      (7)

Indeed expand mu(n)^2 by square divisors h truncated at L^80 as in SC §1. The discarded absolute fourth-divisor-moment bound and arithmetic density tail are unchanged, as F_x(log d)=O(L), and as a function of the source t its weighted supremum and total variation are O_w(L). The modulus lcm(h^2,d)<=L^160 K stays inside the maximal BV range on choosing B large. For fixed h each modulus has at most tau(h) preimages in squarefree d. The resulting density is p_d, by SC §1. This step uses no estimate for d>K.

Define the absolutely convergent correction factors H_P(s), H_Q(s) near s=0 by factoring the two relevant series as H(s)/zeta(1+s). For P this includes the constant p0(N) of LP. In both cases H(0)=S. At q|N the local factor is (1-q^(-1-s))^(-1). At q not dividing N the P and Q numerators are respectively 1-c_q q^(-1-s) and 1-q^(-s)/(q-1), both divided by 1-q^(-1-s), where c_q=(1-1/(q(q-1)))^(-1). This is exactly the factorization of LP §1 and RC §3.

Write a_P=H_P'(0)/S-gamma, a_Q=H_Q'(0)/S-gamma, gamma Euler's constant. The coefficient logarithmic moments through order three, truncated at d<=K, agree with their infinite values to O_A(L^(-A)) for every fixed A. For completeness, the convolution moment argument of LP §1 applies to log^j d for j<=3 by expanding log(h k)^j; truncate h at sqrt(K), use the Mobius PNT for sum mu(k) log^j(k)/k and partial summation below that threshold; above it pay O(L^4) times the absolute H coefficient moment at 1/ell (and its logarithmic factors, absorbed by using 1/(2ell)). The same uniform ell^O(1) shifted coefficient estimate proved there for P and in RC §3 for Q applies. The moments of order 0,1,2 are respectively 0,-S,2S a_P (or 2S a_Q), from the Taylor series 1/zeta(1+s)=s-gamma s^2+O(s^3). The third is O(S ell^2): the log derivatives of H through order two are O(ell), O(ell^2). To check the latter bounds, at q not dividing N the local differentiated corrections are O((log q)^j/q^2), while at q|N they are O((log q)^j/q), j=1,2. Split the latter sum at L^2, use Mertens/partial summation below it, and above use sum_{q|N} log q<=L and the maximum of (log q)^(j-1)/q. This is uniform in N.

Expanding the cubic therefore gives

    P(x)/S = 3 x^2/L^2 + 12 x a_P/L^2 + O(ell^2/L^2),
    Q(x)/S = 3 x^2/L^2 + 12 x a_Q/L^2 + O(ell^2/L^2).                   (8)

A useful cancellation is exact in the correction coefficients. At q|N log derivatives coincide; at q not dividing N their difference is

    log q [c_q/(q-c_q) - 1/(q-2)] = -log q/[q(q-2)].

Consequently

    a_P-a_Q = -Delta_N,   Delta_N=sum_{q not dividing N} log q/[q(q-2)]
                    << 1/r.                                           (9)

The last bound uses Chebyshev and partial summation from r onwards (r>=3). This saves the apparent O(1/L) error even for r of order L.

### 3. Center and retain the source-prefix dependence

By definition of x_d, the marked term of (5) is exactly

    sum_i a_i mu(n) Q(log n) + T3,
    T3=sum_{dyadic b<K} sum_{b<d<=2b} integral F_log(N-t)(log d) d x_d(t).

The term d=1 has centered charge zero. Put v(t)=log(1-t/N), so x=L+v(t). By (8), expansion in bounded v, and the ordinary prime number theorem for sum a_i and sum a_i v(i),

    [integral w(t/N) P(log(N-t))dt - sum_i a_i mu(n)Q(log n)]/M
       = 3rho + (12/L)(a_Q rho-Delta_N)
                + (6/L)(1/(cN)) sum_i a_i(1-mu(n))v(i)
                + O_w(ell^2/L^2).                                     (10)

The sum involving v is O_w(|rho|+L^(-A)) for every fixed A, **because 1-mu(n)>=0** and v is bounded. Since a_Q=O(ell), (9) shows that the displayed baseline is 3rho+O((|rho| ell+1/r)/L+ell^2/L^2), not merely 3rho+O(ell/L). Thus it is uniform relative to beta_r even when r grows, provided rho is at least of order beta_r. No presumed scalar cancellation is used.

### 4. Two-dimensional partial summation and the improved coefficient

For t in [.21N,.24N] and d in [b,2b], 2b<=K, the weight W(t,d)=F_log(N-t)(log d) is nonnegative, decreasing in each coordinate, and has nonnegative mixed derivative. Explicitly, with y=log(N-t)/2-log d>0, as a function of (t,log d) it is 4y^3/L^2, with first derivatives nonpositive and mixed derivative 12y/(L^2(N-t))>=0.

The two-dimensional Stieltjes partial summation bound for a signed measure with all origin-based rectangle-prefix masses <=D_* is therefore <=D_* W(.21N,b) on this dyad. One can verify it by writing the weight as the sum of its value at the upper corner, the two negative first derivatives integrated up to the upper edges, and the mixed derivative integrated over the upper-right rectangle. These four measures are nonnegative and their total mass is the weight at the lower corner. This argument only uses upper prefix bounds, not absolute bounds. Applying to T3 and comparing the dyadic sum to its monotone integral gives

    T3 <= D_* sum_{b<K} F_log(.79N)(log b)
       <= D_* (L^2/(16 log 2)+O_B(L ell)).                             (11)

Indeed the leading integral is (1/log 2) integral_0^(L/2) (L/2)(1-2t/L)^3 dt = L^2/(16 log 2). Moving the upper bound by O_B(ell) and the center by O(1) costs at most O_B(L ell), also covering the endpoint step. Source-prefix control in D_* matters: the old full-window D_low alone would not justify this partial summation.

Combine (4)–(11) to prove (1). Since D_low<=D_*, the first-prime cap of RC applies with D_*; under the hypothesis of (2),

    rho >= beta_r - (r-1) D_* /(cN) - O(L^(-7))
         >= (1-o(1)) beta_r,

using r<=2L and S<<ell. The baseline error in (1) is then o(rho)+o(beta_r) because beta_r>=1/r. The D_* term is at most (1/2-eta/(16 log 2)+o(1)) beta_r. This yields (2); with rho=1-o(1) it yields (3). The statement holds on the source window for N=3p+3; a prime witness there has i<p and n above the next prime after p by Bertrand. No assertion is made about empty windows or other bands.

### 5. Reference and conditional use

In the standard unordered three-prime logarithmic simplex reference the measure is dt1 dt2/(3! t1 t2 t3), t_i>0, sum t_i=1. Multiplying by the normalized cubic factor 24 t1 t2 t3 gives a constant 4 on a simplex of area 1/2. The reference H3/M is thus 2. This is only an integral, not an upper bound for actual prime-conditioned rows. The proposed lower test (3) is useful if independent data/theory supplies the scalar and low signed prefixes. For instance the hypotheses rho>=.9, D_*<=4 log 2 M/L^2 and H3<=2.4 M would eventually imply G3/M>=.05-o(1)>0, by (1). None of those simultaneous uniform hypotheses is supplied here.

## First unsupported estimate / gaps

The missing analytic input is a joint pointwise bound on H3, rho and D_* that contradicts (1) at a prescribed height. D_* is stronger than the previous D_low (it uses source-prefix maxima); the old signed-strip theorem does not imply it. In particular no conclusion for all r follows from the reference volume alone. This transfer changes the observable and bypasses the old positive-majorant obstruction only at the expense of the new triprime moment. Constants in BV and threshold are asymptotic. No numerical starting height is certified.

## Quantitative gain (or quantified obstruction)

The critical strip contributes O(M ell^5/L^2), i.e. o(M/L), without any signed large-modulus bound. The cost is the positive three-prime term; unlike the prior smoothed-linear observable this is an exact finite-degree polynomial identity, not an attempt to sharpen its absolute majorant. The low dyadic coefficient is L^2/(16 log 2), half the old linear coefficient. The cancellation (9) makes the arithmetic error uniform at the growing-first-missing-prime scale. This gives a new deterministic isolated-height triprime inequality to test, including when all prior reciprocal-sector methods are blocked.

## Finite checks

Exact rational arithmetic checks the identities in (4)–(5) on 2800 artificial squarefree log-profiles, the local correction identity on 997 integer labels (hence including primes), and the two-dimensional signed-prefix inequality on 1000 arbitrary charge matrices. These are polynomial diagnostics, not primality asymptotics. Lean/lake were unavailable locally. Latest visible bounded API run 52242977483 remains failed with no usage artifact (previous 900s timeout and pre-call guard estimate USD 2.380952, actual usage unknown). No new paid call or rerun was made.


```python
from fractions import Fraction as F
from itertools import product
from random import Random
r=Random(138); rows=0
for k in range(1,8):
 for _ in range(400):
  z=[r.randint(1,30) for i in range(k)]; x=sum(z); L=x+1
  cut=F(r.randint(0,x),2)
  W=lambda t: F(4,L*L)*(F(x,2)-t)**3
  terms=[(sum(t*v for t,v in zip(I,z)),(-1)**sum(I)) for I in product([0,1],repeat=k)]
  full=sum(s*W(t) for t,s in terms)
  want=F(x**3,L**2) if k==1 else F(24*z[0]*z[1]*z[2],L**2) if k==3 else 0
  assert full==want
  low=sum(s*W(t) for t,s in terms if t<=cut)
  strip=sum(s*W(t) for t,s in terms if cut<t<x-cut)
  # cut=x/2 is allowed: center terms have zero weight.
  assert full==(1-(-1)**k)*low+strip
  rows+=1
for q in range(3,1000):
 c=F(q*(q-1),q*(q-1)-1)
 assert c/(q-c)-F(1,q-2)==-F(1,q*(q-2))
for _ in range(1000):
 # Arbitrary signed charge matrix; both prefix coordinates enter.
 A=[[r.randint(-10,10) for j in range(5)] for i in range(4)]
 D=max([0]+[sum(A[i][j] for i in range(s+1) for j in range(t+1)) for s in range(4) for t in range(5)])
 W=lambda i,j:(20-i-j)**3
 assert sum(A[i][j]*W(i,j) for i in range(4) for j in range(5))<=D*W(0,0)
print('exact rows',rows,'local factors',997,'two-dimensional prefix tests',1000)
```

```text
exact rows 2800 local factors 997 two-dimensional prefix tests 1000
```

## Next action

Seek a genuine upper bound for the weighted triprime moment conditional on the low signed prefixes, or use the higher odd polynomial moments (degree five, seven) to constrain several factor lengths simultaneously. A mere upper bound from independent upper sieves is unlikely to meet the reference 2; it must be tested quantitatively. Keep the full source-prefix requirement visible rather than silently replacing D_* by D_low.
