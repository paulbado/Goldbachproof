# Wall II. Smoothed reciprocal strip: absolute cancellation inside rough divisor cells

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `6e65d178bfcc80a6686d45ffc33374f588805054`.
- **Task ID:** issue #1, Wall II, primo-radius and 3p+3, actual signed large-prime reciprocal sector.
- **Status:** proposal, unconditional paper estimate for independent audit. Not a closure of Wall II; no effective starting height or Lean check. No priority claim.
- **Assumptions:** PNT with classical de la Vallee Poussin error, Mertens estimates, Plancherel, and the classical Selberg upper sieve (the finite weight argument and level are specified below). The consequence for the low dyadic statistic additionally uses maximal BV ([Sedunova, Theorem 1.1, p. 636](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3)).
- **Dependencies:** [First difference, section 2](chatgpt-2026-12-27-wall-II-first-difference-and-first-prime.md) (FD), adapting Wakid's [Paper I, sections 2–5](https://hexagonmath.org/pdf/2612.04274v1) and [Paper II, sections 2–3, equations (25)–(32)](https://hexagonmath.org/pdf/2612.07344v1); [reciprocal cutoffs](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md) (RC), [strip coverage](chatgpt-2026-12-28-wall-II-reciprocal-strip-coverage.md) (SC), and [large-prime reciprocal sector](chatgpt-2026-12-28-wall-II-large-prime-reciprocal-sector.md) (LP). Unlike FD's full first difference, the new estimate is an absolute sum over individual rough-divisor cells, after smoothing the actual strip, and exploits the measure of the union of translated supports.

## Statement

Use natural logs and the source window and notation of RC: even N, L=log N, ell=log L, i prime, n=N-i, a_i=w(i/N)log i with w nonnegative C^1 supported compactly in (.21,.24), c=integral w>0, M=cNS(N), S the Goldbach singular series as in RC. Only squarefree n are used in the new estimate; they are coprime to N. Fix B>0 and h=B ell+O(1). Let

    K_t=sqrt(N) exp(-t),   h<=t<=2h;
    psi(s)=630 s^4(1-s)^4 on 0<=s<=1, zero otherwise;
    dnu(t)=psi(t/h-1) dt/h.

This is a probability density, not a random model for prime numbers. For x=log(m/sqrt(N)), v=log(n/N) in [-1,0], the averaged actual strip weight is

    J(x,v) = integral (v+t-x) 1_{-t<x<v+t} dnu(t).

For each squarefree row write n=a b by the deterministic selection below, so a uses very small factors, b uses the complementary factors. Put

    J_a(x,v)=sum_{d|a} mu(d) J(x+log d,v).
    delta=1/32, gamma=sqrt(2)*2^delta,
    beta=3/2+delta-gamma=0.08606919302295... .

Then, except on a discarded set of rows of total absolute strip weight O_w(M/L^100),

    sum_i a_i sum_{u|b} |J_a(log(u/sqrt(N)),log(n/N))|
                    <<_w,B M (h/L)^beta.                                 (1)

The discard can be assigned to the error in any signed sum below. In particular (1) bounds the total signed averaged strip for **every choice of subsets of the rough divisors u|b, even chosen separately for every row**, provided the choice is independent of d|a. The ordinary full strip and the LP large-prime sector q>N^.4 both have this property. For the latter,

    |integral sum_{i, n squarefree} a_i
              sum_{m|n, K_t<m<n/K_t, P^+(m)>N^.4}
                    mu(m) log(n/(K_t m)) dnu(t)|
                          <<_w,B M (ell/L)^beta.                         (2)

Here P^+(1)=1. The same holds with any additional restriction only on the row n, including the least-prime-factor restriction on rows in LP. Restrictions comparing the small parts of the two complementary divisors need not have this property. The theorem concerns an averaged cutoff, not a fixed one. It does not apply to a subset which selects d|a differently inside a rough cell.

For comparison, FD gives alpha=3/2-sqrt(2)=.08578643762690... for the full first difference. The new exponent is slightly larger. The main gain is the rough-cell absolute sum and the selective cancellation (2), not the small numerical exponent increment.

## Proof or derivation

### 1. What smoothing preserves

For m>0, the inequalities defining J are exactly K_t<m<n/K_t, and the multiplier equals log(n/(K_t m)). The lower endpoint jump at m=K_t is included by integrating the open strip; no differentiation of only its continuous part is used. Since dnu is continuous, equalities at a single value of t are harmless. For any fixed row and rough divisor set U_i independent of d, finite regrouping gives

    integral sum_{u in U_i,d|a} mu(ud) (v+t-log(ud/sqrt(N)))
              1_{K_t<ud<n/K_t} dnu(t)
       = sum_{u in U_i} mu(u) J_a(log(u/sqrt(N)),v).                       (3)

The selected a is squarefree with all prime factors <=N^(10^(-6)), so P^+(ud)>N^.4 iff P^+(u)>N^.4. This proves the implication from (1) to (2).

### 2. Small factor selection and one-variable sieve

Use the FD selection with kappa=10^(-4), s_j=10^6 2^j, Z_j=L/s_j, z_j=exp(Z_j), y_j=exp(Z_j/2)=z_(j+1). Stop at the first J with s_J>=10^8 ell. Discard n for which the product of primes <=z_J exceeds N^kappa. By Rankin's inequality the number of such integers <=N is at most

    N exp(-kappa s_J) product_{q<=z_J}(1+q^(-1+1/Z_J))
       << N L^(-9999).

The Euler product is O(Z_J) by Mertens and partial summation. The absolute sum in the strip is at most O_w(L h tau(n)) per row; by Cauchy–Schwarz and sum_{n<=N} tau(n)^2 << N L^3 the discarded weight is O_w(M/L^100).

If the product of primes dividing n up to y_0 is <=N^kappa, take it as a at scale zero. Otherwise take the product of the successive smallest primes through the first crossing of N^kappa. The crossing prime lies in (y_j,z_j] for some 1<=j<J. Thus in all retained rows, for the selected scale (s,Z,z,y),

    n=a b,   a<=N^.000101,   P^+(a)<=z,   P^-(b)>y,
    (a,b)=1,   a>N^kappa if j>0.

The conventions at 1 are as usual. The contribution of u|b can be nonzero only when

    sqrt(N) exp(-2h)/a <= u <= sqrt(N) exp(2h).

Indeed some translated kernel must be supported. Thus N^.49<u<N^.51 and N/(au)>N^.48 for sufficiently large N.

Fix a,u with (au,N)=1, u y-rough, and write n=au m. For q<=y, in the m variable forbid N-au m=0 mod q (i is prime >y) and m=0 mod q when q does not divide a. If q|a there are no restrictions needed for this upper bound, if q|N there is one forbidden residue, otherwise there are two. All local densities are positive since N is even. Define b0(a)=product_{q|a, q>2} q/(q-2). The upper sieve gives

    #m << N/(au) S(N) b0(a)/Z^2.                                         (4)

For uniformity, take the Selberg quadratic weights on squarefree d<=D=y^8 with f_q the forbidden density and f_d multiplicative. The optimum main quadratic form is 1/G(D) where G(D)=sum_{d<=D} product_{q|d} f_q/(1-f_q), omitting f_q=0. This follows from the usual diagonalization (or completing squares) with weights
lambda_d=mu(d) product_{q|d}(1-f_q)^(-1) G_d(D/d)/G(D), where G_d restricts to coprime indices. The full product is sum over all squarefree products of the local factors. Its normalized distribution has expected log d = sum f_q log q <=2 log y+O(1). Markov therefore retains a fixed positive fraction in G(D). The weights are bounded by product_{q<=y}(1-f_q)^(-1) << Z^2 times an absolute constant (using the even N restriction and comparing with the two-residue product). Rounding errors cost D^(2+o(1)), since each lcm(d,e) has at most 2^omega(lcm(d,e)) forbidden intersection classes. This is negligible for the stated lengths, since y<=N^(1/(2*10^6)). Mertens and the convergent tail of the Goldbach factors yield (4). The same one-residue argument on an interval (U,eU], U>=N^.49, gives

    sum_{U<u<=eU, P^-(u)>y} 1/u << 1/Z.                                  (5)

If a or u is not eligible, it need not be counted. Enlarging the sum over admissible v and dropping the squarefree condition only increases the upper count (4).

### 3. A support-sensitive L1 estimate

Write ||f||_1 for the integral of |f| in x. For each a define

    H(a)=sum_{j,k in {0,1}} integral_{-1}^0
                        || partial_x^j partial_v^k J_a(.,v) ||_1 dv.

Partition x into unit intervals I. Apply the one-dimensional inequality sup_I|f| <= integral_I (|f|+|f'|) first in x, then in v on the unit interval [-1,0]. This bounds the supremum of |J_a| on I times [-1,0] by the corresponding local integral in H(a). Equation (5) now gives

    sum_{u rough, possible support} sup_{-1<=v<=0}|J_a(log(u/sqrt(N)),v)|/u
                       << H(a)/Z.                                       (6)

Endpoint unit intervals may be enlarged by an absolute factor; all remain at lengths of order N^.49 or more. Crucially H(a) has a better support bound than in FD. For each v, J and its indicated derivatives are supported in [-2h,v+2h]. The union of the translates for d|a therefore has measure at most min(4h tau(a),4h+log a). Since a<=N^.000101 and h=O(ell), for each corresponding derivative f of J_a,

    ||f||_1 <= const L^(1/2-delta) h^delta tau(a)^delta ||f||_2,           (7)

by Cauchy–Schwarz and min(X,Y)^(1/2)<=X^(1/2-delta)Y^delta for 0<=delta<=1/2. This includes a=1 and a prime: no affine-cancellation exception is needed for the smooth compactly supported kernel.

### 4. Fourier calculation

For fixed v, J(x,v) can be written as the integral of (v+t-x) psi(t/h-1)/h from max(h,-x,x-v) to 2h, zero if the lower endpoint exceeds 2h. At x=v/2 the lower endpoint is h because h>=1. At endpoints of its variable branch psi vanishes to order four. Also

    partial_v J(x,v)=integral 1_{-t<x<v+t} dnu(t),

because the weight at the right boundary is zero and the left boundary is independent of v. Scaling x=h X and v=h V, with |V|<=1, gives for k=0,1

    |Fourier(partial_v^k J)(xi)| << h^(2-k) (1+h|xi|)^(-4).

Indeed the fourth weak x derivative is integrable with norm O(h^(-2-k)), and the L1 norm is O(h^(2-k)). Derivation in x adds i xi. Translating and summing over squarefree d|a multiplies the Fourier transform by product_{q|a}(1-exp(i xi log q)).

Put C=10^5, d_a=b0(a)a^(C/Z)/a and e_a=d_a tau(a)^delta. For fixed xi band use Cauchy–Schwarz over a, exactly as in FD, now with e_a instead of d_a. The weighted sum of L2 norms on the band is bounded by a constant times

    [ U integral_band |m(xi)|^2 V(xi) dxi ]^(1/2),
    U=sum_a e_a/Y_a,
    V(xi)=sum_a e_a Y_a product_{q|a}|1-exp(i xi log q)|^2,

where m is the universal Fourier multiplier for the chosen derivative and Y_a is multiplicative. The restriction a<=N^.000101 can be removed in these Euler-product upper bounds. Include all squarefree odd a supported on q<=z, including the empty product. For primes in that range, e_q=2^delta q^(-1) plus a difference whose absolute sum is O_C(1). This follows from sum (q^(C/Z)-1)/q <<_C 1 and the convergent b0 correction. Constants are allowed to depend on fixed C.

On middle bands 1/(2T)<|xi|<=1/T, T dyadic from 1 to Z, choose Y_q=T/log q if log q<=T, otherwise 1/sqrt(2). For log q<=T the local sums in U and V are O_C(1) in aggregate, by sum_{q<=exp(T)} (log q)/q << T. For larger q the local logarithms in U sum to gamma log(Z/T)+O_C(1), and in V to at most the same quantity, because

    sum_{exp(T)<q<=exp(Z)} cos(xi log q)/q = O(1).

The latter follows from the classical prime PNT with its exponential error by partial summation, then integration by parts of integral_T^Z cos(xi t) dt/t, using |xi|T>=1/2. Thus U,V <<_C (Z/T)^gamma. The exponent is gamma, not sqrt(2), because of the factor tau(a)^delta.

The low band |xi|<=1/Z (up to a factor two if the last dyad is truncated) uses Y_q=Z/log q. U,V <<_C 1; there is no requirement of two prime factors. The high band |xi|>1 uses Y_q=1/sqrt(2) everywhere. Then U<< Z^gamma, V<< Z^gamma (1+log(2+|xi|))^O_C(1). For the cosine term first bound primes with log q <= (1+log(2+|xi|))^3 by Mertens; above that threshold the classical PNT error absorbs |xi| after partial summation and the remaining cosine integral is bounded. This estimate is uniform in xi and Z, also if the threshold exceeds Z.

All scales have h<=Z for sufficiently large N. The middle-band bound for the weighted sum of L2 norms (for any j,k=0,1) is at most

    const Z^gamma h^2 T^(-gamma-1/2) min(1,(T/h)^4).

The derivatives cost no increase here since |xi|<=1 and h>=1. This expression is maximized up to a fixed factor on T comparable to h; summing geometric series on either side bounds the total by O(Z^gamma h^(3/2-gamma)). The low band costs O(h^2/sqrt(Z)), absorbed in the same bound. On the high band the multiplier is O(h^(-2)|xi|^(-4+j)), and the above logarithmic loss is integrable against its square. Its cost is O(Z^gamma h^(-2)), again absorbed. All estimates are uniform in v.

By (7), Plancherel, triangle inequality across frequency bands, and integration in v, we obtain

    sum_{a<=N^.000101, P^+(a)<=z} d_a H(a)
          << L^(1/2-delta) h^delta Z^gamma h^(3/2-gamma).                (8)

All sums here are over squarefree odd a. The support estimate was applied to the full derivative before decomposing its L2 norm, not to noncompact Fourier projections.

### 5. Completing (1)

Combine (4), (6), and a_i<<_w L. At scale j the bound divided by M is at most

    const L Z^(-3) L^(1/2-delta) h^(3/2+delta-gamma) Z^gamma
        = const s^(3-gamma) (h/L)^beta.

For j>0 multiply by exp(-C kappa s)=exp(-10s) because a>N^kappa and d_a includes a^(C/Z). At j=0, s=10^6 is a fixed constant; no exponential needed. These scale bounds sum to a fixed constant times (h/L)^beta. The discarded weight is already smaller. This proves (1) and hence (2).

### 6. Consequence for the low signed dyadic test (conditional closure criterion)

Here choose B sufficiently large for RC and SC section 1. Take K_- the largest dyadic <=sqrt(N)/L^B, and h=log(sqrt(N)/K_-)=B ell+O(1). Hence every averaged cutoff K_t<=K_-. Let D_low be the same positive dyadic prefix statistic as in RC, all complete dyads up to K_-. Write rho=1-A_1/(cN), T(K_t) as there, and beta_r=1-(1-1/r) product_{q not dividing Nr}(1-1/(q(q-1))) for the first prime r missing from N. The bar denotes the nu average.

For every real K_t in this range, RC (6) is exact. Split its squarefree ordinary divisor sum at m=K_t and keep the remaining strip. The sum for m<=K_t is its arithmetic main term to O_w,B(M/L^5), by the square truncation and BV in SC section 1. That proof works for real cutoffs and uniformly for t in [h,2h], since the maximal BV level is determined by the largest cutoff, and the moving weights have the same variation bound. The arithmetic main term for this low part is M+O_w,B(M/L^5): in LP section 1 notation p_m mu(m)=p0 f_N(m), and the two estimates (7) there give pointwise on the source window

    sum_{m<=K_t} mu(m) p_m log(n/(K_t m))
       = p0 (log(n/K_t) sum_{m<=K_t} f_N(m)
                          - sum_{m<=K_t} f_N(m) log m)
       = p0 H_N(0) + O_B(L^(-6)) = S + O_B(L^(-6)).

This uses the already derived, uniform classical Mobius PNT convolution, **not** a prime-conditioned cancellation hypothesis. The centered marked term is T(K_t)+A_1 C_N(K_t)=T(K_t)+A_1 S+O(M/L^5). Averaging and applying (1) to the full strip gives

    G/M = rho - bar(T)/M + O_w,B((ell/L)^beta).                           (9)

The cap in RC section 5 and partial summation give

    rho >= beta_r - (r-1) D_low/(cN) - O_w(L^(-7)),
    bar(T) <= (L^2/(8 log 2)+O_B(L ell)) D_low.

Thus for every sequence of empty windows for which (ell/L)^beta=o(beta_r),

    D_low >= (8 log 2-o(1)) beta_r M/L^2.                                 (10)

In particular r=o((L/ell)^beta) suffices since beta_r>=1/r. S<<ell and r<=2L guarantee the first-modulus penalty is absorbed into O_B(L ell) in the coefficient of D_low/M. For a fixed eta>0, if D_low<=(8 log 2-eta) beta_r M/L^2 and the indicated smallness holds, then G>0 eventually. This is not a new unconditional bound on D_low. The result holds for 3p+3 in particular when r stays bounded, and more generally at the stated growth rate. The original high cutoff of RC already handles larger r at the cost of a larger dyadic range.

## First unsupported estimate / gaps

The signed bound (2) is for an averaged cutoff, while LP and the joint-small-parts note ask for a bound at a particular lower cutoff at scale M beta_r. For arbitrary r up to 2L one needs o(M/L) to remove the sector uniformly; (2) is much larger. The union-of-support refinement does not resolve this exponent gap. Even where (10) applies, the upper bound on D_low contradicting (10) has not been established. No effective starting height: constants in (4), (8), the fixed choice s_0 and the BV use are not numerical. The dependencies in section 6, and the new argument itself, remain subject to independent audit. No claim that the actual prime-conditioned errors for individual moduli are small.

## Quantitative gain (or quantified obstruction)

The new estimate differs from a scalar cancellation: it controls the absolute total after grouping by rough divisors and is stable under a choice of whole cells. It handles, in particular, the genuine prime-conditioned large-prime sector that cannot be covered by the previous Maynard shape criterion. The gain from the support factor in (7) is beta-alpha=0.00028275539605...; optimizing delta gives delta≈.02876637 and beta≈.08607133, so this elementary refinement alone cannot reach 1. At fixed r, no other reciprocal-sector hypotheses are needed for (9)-(10); but the small-cutoff first-difference method already gave a related scalar criterion, and the improved exponent is modest.

## Finite checks

The following diagnostic uses toy h=1,2,5 and finite small-factor split at 11 rather than the asymptotic scales. It checks the kernel formula against direct integration of the original open strip, and the large-prime regrouping. It does not test the unknown asymptotic constant. Python 3, SciPy and SymPy were available; Lean/lake were not available. No external paid API calls or reruns were made. The accessible last bounded engine run 52242977483 timed out at 900 seconds (no usage artifact; proposal guard USD 2.380952, not actual consumption).


```python
from math import log, exp, sqrt, comb, isclose
from scipy.integrate import quad
from sympy import divisors, mobius, factorint, primerange
def psi(s):
    return 630*s**4*(1-s)**4 if 0 <= s <= 1 else 0.
def moment(k,s):
    return 630*sum((-1)**j*comb(4,j)*(1-s**(5+k+j))/(5+k+j) for j in range(5))
def J(x,c,h):
    v=max(0., max(-x,x-c)/h-1)
    if v>=1: return 0.
    return (c+h-x)*moment(0,v)+h*moment(1,v)
def direct(x,c,h):
    # Direct integration of the original open strip; split at both jumps.
    u=max(h,-x,x-c)
    if u>=2*h: return 0.
    return quad(lambda t: psi(t/h-1)*(c+t-x)/h,u,2*h,epsabs=1e-11)[0]
checks=0
maxerr=0.
for h in (1.,2.,5.):
    for c in (-1.,-.27,0.):
        for k in range(-150,151):
            x=k*h/50
            err=abs(J(x,c,h)-direct(x,c,h))
            assert err<1e-10
            maxerr=max(maxerr,err)
            checks+=1
print("kernel",checks,"max error",maxerr)
rows=sectors=0
maxerr=0.
for p in list(primerange(5,2000))+[10007,100003]:
    N=3*p+3
    for i in primerange(int(.21*N)+1,int(.24*N)+1):
        n=N-i
        if abs(int(mobius(n)))!=1: continue
        c=log(n/N)
        h=1.
        a=1
        for q in factorint(n):
            if q<=11: a*=q
        b=n//a
        lhs=rhs=grouped_abs=0.
        for u in divisors(b):
            if not any(q>N**.4 for q in factorint(u)): continue
            sectors+=1
            group=sum(int(mobius(d))*J(log(d*u/sqrt(N)),c,h) for d in divisors(a))
            rhs+=int(mobius(u))*group
            grouped_abs+=abs(group)
        for m in divisors(n):
            if not any(q>N**.4 for q in factorint(m)) or any(q<=11 and q>N**.4 for q in factorint(m)): continue
            lhs+=int(mobius(m))*direct(log(m/sqrt(N)),c,h)
        # For small N a can contain large-sector primes; exclude those rows.
        if any(q>N**.4 for q in factorint(a)): continue
        assert abs(lhs-rhs)<1e-9
        assert abs(rhs)<=grouped_abs+1e-10
        maxerr=max(maxerr,abs(lhs-rhs))
        rows+=1
print("sector rows",rows,"groups examined",sectors,"max error",maxerr)
```

```text
kernel 2709 max error 1.2651824032872128e-12
sector rows 4187 groups examined 6108 max error 2.0605739337042905e-13
```

## Next action

Seek additional cancellation across the rough cells rather than inside them. In particular, use the reciprocal involution u -> b/u (and d -> a/d) on squarefree rows; the smooth kernel retains both endpoint contributions. The scale to beat is M/L, and a fixed-cutoff transfer would require a separate bound for the boundary oscillation, not differentiation of (2).
