# Wall II: double-flat beta-polynomial reciprocal kernels and exact odd-composite reference

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `d70ecc86f67f3de5b0a8291237b78dda0636c0fb`.
- **Task ID:** issue #1, Wall II, primo-radius 3p+3; replace the cubic's single triprime moment by a family with independent vanishing orders and a tunable composite reference.
- **Status:** proposed unconditional paper inequalities and exact polynomial reference identity, pending independent audit. The actual signed composite upper bound and the low signed-prefix bound are open. No effective starting height or Lean verification.
- **Assumptions:** classical maximal Bombieri–Vinogradov (Sedunova, [Theorem 1.1, p. 636](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3), verified statement: maximum over endpoint and reduced residue); Montgomery–Vaughan, [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Theorem 2, (1.10), interval Brun–Titchmarsh; classical PNT for primes and the Möbius summatory function with de la Vallée Poussin error, Mertens bounds, and the classical fourth divisor moment. No RH, EH or parity distribution assumption.
- **Dependencies:** [Reciprocal cutoffs](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md) (RC), §§3–5; [strip coverage](chatgpt-2026-12-28-wall-II-reciprocal-strip-coverage.md) (SC), §1 (only the small-modulus squarefree expansion); [large-prime reciprocal sector](chatgpt-2026-12-28-wall-II-large-prime-reciprocal-sector.md) (LP), §1; [cubic reciprocal moment](chatgpt-2026-12-28-wall-II-cubic-reciprocal-triprime-moment.md) (CM), §§1–4. This does not repeat the refuted linear positive-majorant approach: the polynomial is flat at BOTH the reciprocal midpoint and the small-divisor end. Its full divisor sum is a different, generally signed observable.

## Statement

Retain CM notation: N even, L=log N, ell=log L, w fixed nonnegative nonzero C^1 supported compactly in (.21,.24), c=integral w, a_i=w(i/N) log i for i prime, n=N-i, x=log n, M=cNS(N), K the greatest power of two <=sqrt(N)/L^B, with B sufficiently large and fixed. Let r be the first prime not dividing N, and

    beta_r=1-(1-1/r) product_{q not dividing Nr}(1-1/(q(q-1))),
    rho=1-(sum_i a_i mu(n))/(cN),
    A_d(t)=sum_{i<=t, d|n} a_i mu(n),
    x_d(t)=1_{(d,N)=1} mu(d)(A_d(t)-A_1(t)/phi(d)),
    D_* = max_{dyadic b<K} max_{b<=u<=2b} max_{.21N<=t<=.24N}
                            sum_{b<d<=u} x_d(t).

Thus D_* is nonnegative, includes all full-window dyadic prefixes, and controls source prefixes. The bound below is one-sided; no absolute prefix input is imposed.

Fix integers a,m>=1, independent of N. Let g(s) be the probability density on [0,1]

    g(s) = 2 s^(2a-1) (1-s^2)^m / Beta(a,m+1),
    f(s) = integral_0^s (s-u) g(u) du,

where f is extended as its odd polynomial to all real s. Write

    h = E_g[s] = Beta(a+1/2,m+1)/Beta(a,m+1),
    v = E_g[s^2] = a/(a+m+1),
    f'(1)=1,  f(1)=1-h,  integral_0^1 f = (1-2h+v)/2.

The degree is J_f=2(a+m)+1. Define

    F_x(t)= (L/2) f((x-2t)/L),
    G_f=sum_{n prime} a_i L f(x/L),
    C_f=sum_{n squarefree, omega(n) odd>=3} a_i sum_{d|n} mu(d) F_x(log d).

The summation in C_f can be stopped at omega(n)<=J_f, exactly. C_f is **signed**, not the usual nonnegative almost-prime count.

For every fixed a,m and A>=3, choose B sufficiently large (depending on a,m,A). Uniformly over even N tending to infinity, the following paper inequality holds:

    (G_f+C_f)/M >= rho
      - [ L^2/(8 log 2) (1-2h+v) + O_f(L) ] D_*/M
      - O_{w,a,m,A,B}( (ell/L)^(m+1) + ell^(2a+3)/L^(2a) + L^(-A) ).    (1)

Both error terms apart from the signed prefixes are o(1/L)=o(beta_r), since r<=2L and beta_r>=1/r. No assumption on rho is required.

In particular fix 0<epsilon<1. On an empty source window (G_f=0), if

    D_* <= 8 log 2 (1-epsilon) beta_r M/L^2,                          (2)

then

    C_f/M >= beta_r [1-(1-epsilon)(1-2h+v)] - o(beta_r).               (3)

The exact unordered logarithmic simplex reference for C_f/M (defined below; NOT an actual asymptotic) is **h**. This is a new tunable reference: for fixed a and m tending to infinity, h<=sqrt(v) tends to zero, whereas the coefficient in square brackets in (3) is at least epsilon.

Consequently for any fixed R>=3 and 0<epsilon<1, choose fixed a,m so that

    h <= epsilon/(2R)  (e.g. a/(a+m+1) <= epsilon^2/(4R^2)).

For sufficiently large N with r<=R, (2) and the additional estimate

    C_f/M <= h + epsilon/(4R)                                         (4)

exclude an empty window. In contrast to CM's reference excess test, one does **not** need rho=1-o(1), only the first-prime cap already in RC. This corollary is conditional on (2) and (4), not a proof of either. R cannot be allowed to grow with N using the present fixed-degree asymptotic; no uniform-in-a,m implied constants have been established.

## Proof or derivation

### 1. Double flatness and divisor identity

The exact polynomial coefficients are

    f(s) = sum_{j=0}^m c_j s^(2a+2j+1),
    c_j=2a binom(a+m,a) (-1)^j binom(m,j)
                       /[(2a+2j)(2a+2j+1)].

In particular f(0)=f'(0)=0, f(s)=O_f(s^(2a+1)) near zero, and f''=g>=0 on [0,1]. Also f,f'>=0 there. The integral of g is 1 by u=s^2. The kth derivative of f vanishes at 1 for 2<=k<=m+1 because f'' has a zero of multiplicity m at 1. Therefore

    f(s)=f(1)+(s-1)+sum_{j=m+2}^{J_f} b_j(s-1)^j                     (5)

exactly, with coefficients depending only on a,m.

For n squarefree and k=omega(n), complete divisor summation is a k-fold finite difference of a degree-J_f polynomial in log d. It vanishes for k>J_f. For even k it vanishes by reciprocity, since mu(n/d)=mu(n)mu(d)=mu(d), and F_x(x-t)=-F_x(t). For k=1 it equals L f(x/L), strictly positive. Multiplying by mu(n)^2 and splitting by d<=K, d>=n/K, and the intervening strip gives exactly

    mu(n)^2 sum_{d|n} mu(d) F_x(log d)
      = (mu(n)^2-mu(n)) sum_{d|n,d<=K} mu(d) F_x(log d)
        + mu(n)^2 sum_{d|n,K<d<n/K} mu(d) F_x(log d).                 (6)

The endpoint ranges are disjoint for large N. Nonsquarefree rows vanish identically in (6). After multiplying by a_i and summing, the left side is G_f+C_f.

In the strip, |(x-2 log d)/L| <= O_B(ell/L). Thus |F_x(log d)| <<_f,B ell^(2a+1)/L^(2a). Since 4<N/i<5 for the source primes, every i is coprime to N, and any d|n is coprime to N. Apply Brun–Titchmarsh, with interval length .03N and d<=N/K << sqrt(N) L^B, to bound sum_{i=N mod d} a_i <<_w N/phi(d). The sum of 1/phi(d) over K<d<N/K is O_B(ell^2), since d/phi(d)<<ell and the harmonic length is O_B(ell). The total absolute strip error is therefore

    O_{w,f,B}(M ell^(2a+3)/L^(2a)).                                  (7)

This lets the order of vanishing at the midpoint be chosen separately from the order at the small-divisor end.

### 2. Scalar cancellation to arbitrarily high fixed log order

For squarefree d coprime to N write p_d as in SC:

    p_d=(1/d) product_{q not dividing Nd}(1-1/(q(q-1))).

Use the polynomials

    P_f(x)=sum_{d<=K,(d,N)=1} mu(d) p_d F_x(log d),
    Q_f(x)=sum_{d<=K,(d,N)=1} mu(d) F_x(log d)/phi(d).

Only squarefree d contribute. For any fixed A, the ordinary low term of (6) is

    integral w(t/N) P_f(log(N-t)) dt + O_{w,f,A,B}(M/L^A).             (8)

Here are the level and multiplicity checks, so that the generalization of SC does not assume a new distribution theorem. Expand mu(n)^2 by square divisors h0, truncated at L^T for a sufficiently large fixed T. The discarded actual contribution over d<=K is at most O_w,f(L^2 sum_{n<=N, some h0>L^T with h0^2|n} tau(n)^2). The number of these n is O(N/L^T), and the fourth divisor moment is O(N L^15), giving O(N L^(2+(15-T)/2)). The density-tail error is bounded by O(N L^2 sum_{h0>L^T} tau(h0)/phi(h0^2)), as in SC; this is O(N L^(2-T/2)). Retained moduli lcm(d,h0^2) are <=sqrt(N)L^(2T-B); for fixed h0 each modulus has at most tau(h0) preimages. The weights w(t/N)F_log(N-t)(log d) have weighted supremum and total variation O_w,f(L): all arguments in the low range are bounded and the source interval has fixed relative length. Maximal BV with ample fixed log saving gives the required total error on choosing B sufficiently large after T. Proper prime powers cost at most O_w,f(K L^T sqrt(N) L^3), also absorbable. The main density is sum_{(h0,N)=1} mu(h0)/phi(lcm(d,h0^2)): multiplication gives 1/q for q|d and 1-1/(q(q-1)) for q outside Nd, as in SC. Thus (8) uses no modulus above the classical BV level.

For both scalar densities let b_d denote their signed coefficients, including the coprimality indicator. The LP and RC factorizations give

    sum_d b_d d^(-s)=H(s)/zeta(1+s),  H(0)=S(N),

with appropriate H for P_f or Q_f. At primes dividing N both local H factors are (1-q^(-1-s))^(-1). At primes outside N they are respectively

    (1-c_q q^(-1-s))/(1-q^(-1-s)),
    (1-q^(-s)/(q-1))/(1-q^(-1-s)),

where c_q=(1-1/(q(q-1)))^(-1); the P_f factorization includes its constant product p_1. In either case absolute H-coefficient mass at exponent 1/ell is ell^O(1), by splitting primes dividing N at L (RC §3, LP §1); any fixed log powers can be absorbed at exponent 1/(2ell). For each fixed integer j<=J_f,

    sum_{d<=K} b_d (log d)^j =
      (-1)^j (H/zeta(1+ .))^(j)(0) + O_{j,A,B}(L^(-A))              (9)

to arbitrary fixed log precision. Indeed convolve the H series with mu(k)/k, expand log^j(hk), split h at sqrt(K), and apply the Möbius PNT and partial summation to the corresponding log-weighted sums through order j on k<=K/h. The large-h tail is bounded by the shifted H-moment times K^(-1/(4ell)) and a fixed log power. This justifies derivatives of the conditionally convergent sum at zero by the PNT limits, not by formal termwise differentiation on the boundary.

The moment of order zero is zero, that of order one is -S, and the jth is O_j(S ell^(j-1)) for j>=1. For the last assertion, log derivatives of H of order k>=1 are O_k(ell^k): those away from N sum O_k((log q)^k/q^2); at q|N split at L^2, use Chebyshev/partial summation below it to get O_k(ell^k), and above it use sum_{q|N} log q<=L. Derivatives of H itself are consequently O_k(S ell^k); the simple zero of 1/zeta(1+s) saves one derivative.

Now x=L+u with u=log(n/N) bounded. By (5),

    F_x(log d)= (L/2) f(1) + (u-2log d)/2
                   + sum_{j=m+2}^{J_f} (b_j/2) L^(1-j)(u-2log d)^j.

Constant terms have zero scalar moment, and the linear term is exactly S in the infinite-moment evaluation. For every j>=m+2 the logarithmic moment of (u-2log d)^j is O_j(S ell^(j-1)), uniformly in u. Hence (9) gives

    P_f(x)/S = 1+O_f((ell/L)^(m+1)),
    Q_f(x)/S = 1+O_f((ell/L)^(m+1)),                                (10)

uniformly in x. Increase the accuracy in (9) to absorb the factor L. This replaces the cubic's O((|rho| ell+1/r)/L) scalar correction by a direct high-order bound without computing a difference of local logarithmic derivatives. Crucially (5) is an identity, not a Taylor approximation with an uncontrolled divisor range.

The ordinary-minus-centered-marked baseline of (6), by (8), (10), the ordinary PNT bound sum_i a_i=O_w(N), and |mu(n)|<=1, divided by M, is

    rho + O_{w,f,A,B}((ell/L)^(m+1)+L^(-A)).                         (11)

### 3. One-sided low signed-prefix loss

The remaining marked term is

    T_f=sum_{dyadic b<K} sum_{b<d<=2b} integral F_log(N-t)(log d) d x_d(t).

d=1 has zero centered charge. For this range s=(log(N-t)-2log d)/L lies in (0,1). W(t,d)=L f(s)/2 is nonnegative and decreasing in each coordinate (t,log d), with nonnegative mixed derivative f''(s)/[L(N-t)]. Thus the two-dimensional Stieltjes partial summation of CM §4 applies to upper rectangle-prefix charges only: each dyad contribution is <=D_* W(.21N,b). No absolute value on the prefixes is required.

By monotonicity of f we can replace log(.79N) by L in that weight and extend the dyadic summation to all b<=sqrt(N). A monotone integral comparison, with spacing log 2 in log b and endpoint cost O_f(L), gives

    T_f <= D_* [ L^2/(4 log 2) integral_0^1 f(s) ds + O_f(L) ]
         = D_* [ L^2/(8 log 2) (1-2h+v) + O_f(L) ].                 (12)

Combine (6), (7), (11), (12) to obtain (1). Under (2), apply the RC first-prime cap rho>=beta_r-(r-1)D_*/(cN)-O_w(L^(-7)); the penalty is O(beta_r ell/L) since S<<ell and r<=2L. The coefficient errors are o(beta_r), proving (3). Because 1-2h+v=E_g[(1-s)^2] is between 0 and 1, the lower bound in (3) is at least epsilon beta_r-o(beta_r). If r<=R then beta_r>=1/R, and h<=epsilon/(2R) yields the asserted contradiction with (4) at all sufficiently large N (with fixed parameters).

### 4. Exact reference identity for EVERY odd polynomial

This calculation is independent of all number-theoretic estimates. For an odd positive integer p0, let

    Phi_{p0,k}(xi) = (1/2) sum_{I subset [k]} (-1)^|I|
                          (1-2 sum_{i in I} xi_i)^p0,

where xi_i>0 and sum_i xi_i=1. Define its unordered k-prime simplex reference as

    R_{p0,k} = (1/k!) integral_{simplex} Phi_{p0,k}(xi)
                                  dxi_1...dxi_{k-1}/prod_i xi_i.

For k=1 this means the single point xi_1=1. Even k and k>p0 contribute zero. For odd k<=p0, finite differences give

    Phi_{p0,k} = 2^(k-1) p0!/(p0-k)! prod_i xi_i
                       E[(sum_i xi_i U_i)^(p0-k)],

where the U_i are independent uniform variables on [-1,1]. In particular the reference integral converges, since the singular product is canceled exactly. Expand the power with exponents e_i>=0, sum e_i=p0-k. Only even e_i survive; E[U_i^e_i]=1/(e_i+1). The Dirichlet monomial integral is prod_i e_i!/(p0-1)!, including k=1. It follows that

    R_{p0,k} = (2^(k-1) p0/k!) [z^p0] (atanh z)^k.

As formal power series, summing over odd k uses

    (1/2) sinh(2 atanh z) = z/(1-z^2).

Therefore sum_{k odd<=p0} R_{p0,k}=p0, exactly, and R_{p0,1}=1. By linearity, for ANY odd polynomial f, the full simplex reference is f'(1), the prime reference is f(1), and the signed odd-composite reference is f'(1)-f(1). In the beta family this is exactly h. These integrals are defined at x/L=1; they are not claims about actual integer factorizations conditioned on i prime. Fixed-degree finite differences are linear in the coefficients, which may have alternating signs.

A useful measure of the gap when rho=1-o(1) is obtained at the limiting prefix coefficient epsilon=0 (for a bounded beta one can also keep epsilon>0). Even using beta<=1, the forced empty-window composite value is >=2h-v-o(1) when rho tends to one. The ratio to reference h is 2-v/h. For fixed a, as m tends to infinity, v/h tends to zero (from the exact beta recurrence or Stirling), so the ratio tends to 2. More importantly, (3) with epsilon>0 applies **without** that scalar hypothesis: for r bounded, m can be chosen once and for all so that the fixed positive lower bound is separated from the reference.

### 5. Numerical target for a broad 3p+3 subfamily

Choose a=1,m=63, epsilon=1/2, R=5; then J_f=129, v=1/65. The exact beta moment gives

    .11013451301958 < h < .11013451301959,
    (1/5)(1/2+h-v/2) > .120488440.

On N=3p+3 for primes p>=5, r=5 whenever p is not 4 modulo 5 (2,3 divide N and 5 does not). All sufficiently large members of this subfamily with

    D_* <= 4 log 2 beta_5 M/L^2,        C_f/M <= .115

must have a prime pair in the source window, by (3). The margin in the lower bound is >.00548 before the vanishing errors. Note that the reference h is about .11013; the required upper bound is not proved. The other residue of p modulo 5 can have unbounded r, and this fixed-parameter test does not cover it. For a larger fixed R the same construction yields a criterion, not a uniform bound in R. The high degree also makes an actual signed-moment estimate nontrivial; bounding its summands separately by absolute values is not justified by the simplex identity.

## First unsupported estimate / gaps

The first new missing estimate is a genuine pointwise signed composite upper bound of the form (4), in conjunction with (2); the latter remains unproved. In particular the exact integral h cannot be substituted for C_f/M. Neither finite numerical checks nor a distribution for almost all N supplies this estimate at a prescribed N. A promising next test is to bound the signed full finite differences together across odd factor counts, not independently by their absolute weights (which could destroy the alternating polynomial cancellation). The bounded-r criterion eliminates the supplementary rho≈1 assumption, but not the signed-correlation problem. Constants are fixed-parameter and BV remains ineffective; no finite starting height is certified.

## Quantitative gain (or quantified obstruction)

The central-strip error can be reduced to O(M ell^(2a+3)/L^(2a)) with any fixed a, and the arithmetic scalar error to O(M(ell/L)^(m+1)) with any fixed m (plus arbitrary fixed BV log error). The exact simplex computation shows that the composite reference is h, tunable to zero, even though the derivative driving the scalar main term is normalized to 1. This obtains a positive reference separation on every fixed bounded-r subfamily under a strict low-prefix slack; for r=5 one explicit fixed polynomial gives an upper-moment target .115 with a forced lower value >.12048844. It does not assert the new upper estimate, a Goldbach proof, or a Wall II isolated-height closure.

## Finite checks

Exact rational tests: 16 monomial simplex identities through degree 31, 1425 randomly generated reciprocal log-profile identities and parity/degree tests, 1212 grid tests of f,f',f'' nonnegativity. On the exact polynomial coefficients, verify f'(1)=1, f^(j)(1)=0 for 2<=j<=m+1, f(1)=1-h, integral f=(1-2h+v)/2 and the reference sum h. For the explicit example, exact rational intervals (not floating numerical assumptions) can be checked as follows. These are algebraic checks, not a numerical Goldbach or analytic-constant certificate. Lean/lake are unavailable locally. The previous branch build 52274798256 succeeded. API bounded run 52242977483 is still the latest visible bounded run: failed (previous reported 900s timeout), no artifact, pre-call conservative guard USD 2.380952; actual usage unknown. No paid API call or rerun in this cycle.

The sign issue has a precise witness. At a=1,m=63, x/L=1 and five equal log fractions 1/5, the normalized full score is exactly the rational number

    (1/2) sum_{j=0}^5 (-1)^j binom(5,j) f((5-2j)/5) < -0.62.

Thus a positive-measure interpretation for all composite scores is false (even at a balanced shape). An actual finite diagnostic gives a negative five-factor summand at p=100003, N=300012, i=69067, n=230945=5*11*13*17*19; the full unweighted score is about -6.7914. In 32 sampled heights N=3p+3 with r=5 between 306 and 540132, using w=30t^2(1-t)^2 on the rescaled interval, the normalized signed C_f/M exceeds .115 at one height (N=3096, approximately .133546, four prime-pair witnesses); the maximum among the last four, N near 540000, is about .112452. This rules out the naive all-height upper bound .115 starting at N=306, not the asymptotic conditional bound (4). No claim of numerical verification of (2); K with the asymptotic B is not meaningful at these small heights. Numerical singular series uses the convergent twin-prime product truncated at 600000; the stated statistics are approximate.

Reproduce the exact algebra tests and example:

```python
from fractions import Fraction as F
from math import factorial, comb
from itertools import product
from random import Random

def coeff(a,m):
    C=2*a*comb(a+m,a)
    return {2*a+2*j+1:F(C*(-1)**j*comb(m,j),(2*a+2*j)*(2*a+2*j+1)) for j in range(m+1)}
def moments(a,m):
    C=2*a*comb(a+m,a)
    mu=sum(F(C*(-1)**j*comb(m,j),2*a+2*j+1) for j in range(m+1))
    nu=F(a,a+m+1)
    return mu,nu
def evaluate(f,x):
    return sum(c*x**p for p,c in f.items())
def derivative(f,k,x):
    return sum(c*F(factorial(p),factorial(p-k))*x**(p-k) for p,c in f.items() if p>=k)
def ref(p,k):
    # coefficient of (atanh(z)/z)^k, only even exponents
    m=(p-k)//2
    b=[F(1)]+[F(0)]*m
    for _ in range(k):
        b=[sum(b[i-j]/(2*j+1) for j in range(i+1)) for i in range(m+1)]
    return F(2**(k-1)*p,factorial(k))*b[m]
for p in range(1,32,2):
    assert sum(ref(p,k) for k in range(1,p+1,2))==p
    assert ref(p,1)==1
random=Random(138)
rows=0
for a in range(1,4):
 for m in range(1,5):
    f=coeff(a,m); mu,nu=moments(a,m); deg=max(f)
    assert derivative(f,1,F(1))==1
    assert all(derivative(f,k,F(1))==0 for k in range(2,m+2))
    assert evaluate(f,F(1))==1-mu
    assert sum(c/F(p+1) for p,c in f.items())==(1-2*mu+nu)/2
    assert sum(c*(p-1) for p,c in f.items())==mu
    for k in range(1,min(deg+2,8)+1):
      for _ in range(15):
        z=[random.randint(1,20) for j in range(k)]; x=sum(z)
        vals=[(sum(v*t for v,t in zip(z,j)),(-1)**sum(j)) for j in product([0,1],repeat=k)]
        fn=lambda t:evaluate(f,F(x-2*t,x+1))/2
        full=sum(s*fn(t) for t,s in vals)
        cut=F(random.randint(0,x),2)
        low=sum(s*fn(t) for t,s in vals if t<=cut)
        strip=sum(s*fn(t) for t,s in vals if cut<t<x-cut)
        assert full==(1-(-1)**k)*low+strip
        if k%2==0 or k>deg: assert full==0
        if k==1: assert full==evaluate(f,F(x,x+1))
        rows+=1
    # derivative nonnegative on full low range (exact finite checks)
    for i in range(101):
        x=F(i,100)
        assert evaluate(f,x)>=0 and derivative(f,1,x)>=0 and derivative(f,2,x)>=0
print('exact simplex identities:',16,'reciprocal rows:',rows,'kernel grid checks:',12*101)
h,v=moments(1,63)
assert F('0.11013451301958')<h<F('0.11013451301959')
assert (F(1,2)+h-v/2)/5>F('0.120488440')
f=coeff(1,63)
assert sum((-1)**j*comb(5,j)*evaluate(f,F(5-2*j,5))/2 for j in range(6)) < F('-.62')
```

For the finite arithmetic diagnostic one can use stable numerical evaluation instead of alternating high-degree coefficients: f(s)=s-h sign(s) I_{s^2}(1/2,m+2) when a=1, with I the regularized incomplete beta integral. The linear part cancels exactly on composites. The following reproduces the sampling (SciPy/NumPy):

```python
import math
from bisect import bisect_left,bisect_right
from scipy.special import betainc,beta
import numpy as np
from itertools import product
MAX=600_000
spf=list(range(MAX+1))
for q in range(2,math.isqrt(MAX)+1):
 if spf[q]==q:
  for j in range(q*q,MAX+1,q):
   if spf[j]==j: spf[j]=q
pr=[j for j in range(2,MAX+1) if spf[j]==j]
def factors(n):
 out=[]
 while n>1:
  q=spf[n];n//=q;e=1
  while n%q==0:n//=q;e+=1
  out.append((q,e))
 return out
m=63
h=beta(.5,m+2)/2
assert abs(h-0.11013451301958334)<1e-14
C2=math.prod(1-1/(q-1)**2 for q in pr if q>2)
vals=[]
for target in (101,301,1001,3001,10001,30001,100001,180001):
 k=bisect_left(pr,target)
 for p in [p for p in pr[k:k+7] if p%5!=4][:4]:
  N=3*p+3;L=math.log(N)
  S=2*C2*math.prod((q-1)/(q-2) for q,e in factors(N) if q>2)
  c=.03  # w=30t^2(1-t)^2 in rescaled window, integral on [0,1] is 1
  composite=0.; nprime=0; cnt=0; signed_neg=0
  for i in pr[bisect_right(pr,.21*N):bisect_left(pr,.24*N)]:
   t=(i/N-.21)/.03
   ai=30*t*t*(1-t)**2*math.log(i)
   n=N-i; nf=factors(n); k=len(nf)
   if k==1 and nf[0][1]==1: nprime+=1
   if k<3 or k%2==0 or any(e>1 for _,e in nf):continue
   logs=[math.log(q) for q,e in nf]
   x=math.log(n)
   ts=np.array([(x-2*sum(z*l for z,l in zip(bits,logs)))/L for bits in product([0,1],repeat=k)])
   sg=np.array([(-1)**sum(bits) for bits in product([0,1],repeat=k)])
   score=-h*L/2*np.sum(sg*np.sign(ts)*betainc(.5,m+2,ts**2))
   composite+=ai*score
   cnt+=1;signed_neg+=score<0
  vals.append((p,N,composite/(c*N*S),nprime,cnt,signed_neg))
for x in vals: print(*x)
print('heights',len(vals),'above .115',sum(x[2]>.115 for x in vals),'max',max(vals,key=lambda x:x[2]),'min',min(vals,key=lambda x:x[2]))
```

## Next action

Seek a joint upper estimate for the signed beta-family composite moment, starting with a fixed first-missing-prime subfamily. The negative five-factor score suggests exploiting cancellations between odd factor counts and the nesting of logarithmic subset sums; a separate upper sieve for every odd factor count is not an acceptable replacement without a numerical bound on its total signed error. A second independent task is proving (2) for the two-dimensional low prefixes. Do not let m depend on the height until uniform analytic constants and the reference-to-integer transfer have been established.
