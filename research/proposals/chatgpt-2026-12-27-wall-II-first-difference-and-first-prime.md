# Wall II. An absolute first difference and the first prime missing from N

- **Author** ChatGPT for PI Idriss Olivier Bado
- **Date** 2026-12-27 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, working from PR #138 at 89d2d76f8d174a433ac68dd8b48be75c5ff66d05.
- **Task ID** issue #1, Wall II, 3p+3 and simultaneous Case I.
- **Status** Proposed proof for independent review. No Lean verification or proof of the outstanding signed bound.
- **Assumptions** Classical prime number theorem with de la Vallée Poussin error, Mertens estimates, Bombieri–Vinogradov with maximal endpoints and the classical Selberg upper-bound sieve. No QRH or scalar cancellation hypothesis in the first-prime criterion.
- **Dependencies and attribution** Follow-up to [the two-cutoff test](chatgpt-2026-12-27-aquila-wakid-two-cutoff.md). The scale selection and weighted Plancherel method are adapted from Muhamad Wakid, [Paper I](https://hexagonmath.org/pdf/2612.04274v1), §§2–5, and [Paper II](https://hexagonmath.org/pdf/2612.07344v1), §§2–3, especially (25)–(32). We give the argument for the prime-source case here, including the first-difference multiplier, the moving endpoint and a sieve on one free variable. No priority claim.

## Statement

Use natural logs. Fix a smooth nonnegative nonzero w of compact support in (0.21,0.24). For even N tending to infinity write

    L = log N, l = log L, alpha = 3/2 - sqrt(2), c = integral w,
    S = product_{q|N} q/(q-1) product_{q not dividing N} (1-1/(q-1)^2),
    M = c S N,  n = N-i,   a_i = w(i/N) log i,   G = sum_{i, n prime} a_i log n.

Here q in prime products and i in sums are primes. Only i in the window are retained. Since 4 < N/i < 5 we have (i,N)=(n,N)=1. For K=sqrt(N) exp(-h), B l <= h <= 0.001 L, with sufficiently large fixed B, put

    A_d = sum_{i = N mod d} a_i mu(n),       A°_d = A_d - A_1/phi(d),
    T = sum_{d<=K, (d,N)=1} mu(d) log(K/d) A°_d,   rho = 1 - A_1/(c N).

The twist is on the whole complement. This note uses just one cutoff. We obtain

    G/M = rho - T/M + O_w((h/L)^alpha).                                  (1)

Let D_k be the maximum of sum_{2^k<d<=u, (d,N)=1} mu(d) A°_d over 2^k<=u<=min(K,2^(k+1)), for 0<=k with 2^k<K. Put D=max_k D_k and W=sum_k log(K/2^k) D_k. Empty sums are allowed. Let r be the least prime not dividing N. Then

    G/M >= 1/r - W/M - (r-1) D/(c N) - O_w((h/L)^alpha).                 (2)

For h=B l and fixed r, along any sequence with G=0 this implies

    D >= (8 log(2)/r - o_w(1)) M/L^2.                                    (3)

In particular, for N=3p+3 with p an odd prime and p not congruent to 4 modulo 5, r=5. The constant in (3) is 1.10903548..., four times the earlier 8 log(2)/20. This improves the sufficient threshold on the same dyadic statistic, with K=Y1. For r=7 the constant is 0.79216820.... For a fixed epsilon>0, a bound D <= (8 log(2)/r-epsilon) M/L^2 for fixed r gives G/M >= epsilon/(8 log(2))-o_w(1). This upper bound on D remains unproved.

## Proof or derivation

### 1. The first allowed modulus

By the prime number theorem r<=2L for large N. Otherwise the product of all primes up to 2L would exceed N and divide N. Every integer between 2 and r-1 has a prime factor dividing N. Thus the dyadic prefix ending at r contains only r among the eligible moduli. It follows that

    D >= A_1/(r-1) - A_r.

Since mu(n)=0 on multiples of r^2 and is at most 1 everywhere,

    A_r <= sum_{r|n} a_i - sum_{r^2|n} a_i
        = c N (1/phi(r) - 1/phi(r^2)) + O_w(N/L^3)
        = c N/r + O_w(N/L^3).

Both residue classes are reduced, and Bombieri–Vinogradov or Siegel–Walfisz gives the stated uniformity. Hence rho >= 1/r - (r-1)D/(c N) - O_w(L^(-2)). This is a tradeoff with D. It does not assert rho >= 1/r without the penalty.

Since A°_1=0, partial summation gives T<=W and

    W <= D ((log K)^2/(2 log 2) + O(L)).

Combining with (1) proves (2) and (3), using S << l. More generally (3) holds with numerator (8 log(2)-o_w(1))/r whenever r=o((L/l)^alpha) at h=B l. Indeed r S/L^2=o(1) and the error in (2) is then o(1/r). For unrestricted r the right side of (2) can be vacuous.

### 2. Local moments using one prime source

Put F_Y(n)=sum_{d|n} mu(d) log^+(Y/d), where log^+ denotes positive part of the logarithm. Let Y(n)=sqrt(N) exp(v(n)) with |v(n)|<=2, with no smoothness assumption on v. Write P^-(n) for the least prime divisor. We prove

    sum_i a_i |F_{Y(n)}(n)| 1_{P^-(n)<=N^eta} <<_w M eta^alpha,           (4)
    sum_i a_i |F_{Y(n)}(n)-F_K(n)| <<_w M (h/L)^alpha,                   (5)

for 0<eta<=1 and 1<=h<=0.002 L in (5). These imply H1 and H2 in the previous note. For H2 use twice (5) at h and once at 2h with v=0. What follows also permits the direct choice Y(n)=sqrt(n).

**Selection of small factors.** Use kappa=10^(-4), s_j=10^6 2^j, Z_j=L/s_j, z_j=exp(Z_j), y_j=exp(Z_j/2)=z_{j+1}. Stop at the first J with s_J>=10^8 log L. Discard n whose product of distinct prime divisors <=z_J exceeds N^kappa. Rankin's bound gives at most

    N exp(-kappa s_J) product_{q<=z_J}(1+q^(-1+1/Z_J)) << N L^(-9999)

such n, since the product is O(Z_J) by Mertens and the bounded sum of (q^(1/Z_J)-1)/q. The weighted cost is O_w(N L^(-100)) by Cauchy–Schwarz, |F| << L tau(n) and sum_{n<=N} tau(n)^2 << N L^3. In (4) we can suppose eta L>=log 2 since otherwise the sum is empty.

If the product up to y_0 is <=N^kappa, take this product as a at scale j=0. Otherwise take the initial product of distinct primes dividing n up to and including the first crossing of N^kappa. The last prime is in (y_j,z_j] for some 1<=j<J. Dropping subscripts at the selected scale,

    rad(n)=a b,   a<=N^0.000101,   q|a implies q<=z,   P^-(b)>y,
    (a,b)=1,     a>N^kappa when j>0.

Use P^-(1)=infinity. Factorization is by radicals even if n is not squarefree. Put

    g_a(x) = sum_{d|a} mu(d) (x-log d)_+,     x_u = L/2-log u.

Then F_Y(n)=sum_{u|b} mu(u) g_a(x_u+v(n)). In (4) when eta L<=Z/2 we require P^-(a)<=N^eta. For omega(a)>=2, g_a vanishes outside [0,log a] by affine cancellation. Define the envelopes at x by

    E_0(x) = sup_{|v|<=2} |g_a(x+v)|,
    E_h(x) = sup_{|v|<=2} |g_a(x+v)-g_a(x-h)|.

Any contributing u satisfies N^0.49 < u <= exp(2) sqrt(N). The exceptional cases a=1 or a prime occur only at j=0. There we bound the entire u sum by 2^(2s_0) times L or log a respectively in (4), and by the same constant times h+2 or min(h+2,log a) in (5). Indeed omega(b)<=2s_0, and g_q is a clipped linear function of height log q. For these two cases count n using u=1 only.

**Sieve on the free variable.** Fix a,u as above with (au,N)=1 and write n=au m. For each prime q<=y forbid N-au m=0 mod q, since i>y. Also forbid m=0 mod q when q does not divide a. Both restrictions follow from the selected factorization. For q dividing a there are no forbidden classes. For q dividing N there is one. Otherwise there are two. Since N is even all local factors are positive. The Selberg upper bound gives

    #m << N/(au) * S b_0(a)/Z^2,      b_0(a)=product_{q|a,q>2} q/(q-2).  (6)

Indeed the interval may be enlarged to [1,N/(au)] of length at least N^0.49. The product of local densities gives the displayed factors after division by the squared Mertens product. To see uniformity, use Selberg weights of level y^8 on squarefree divisors of the prime product up to y. With local forbidden densities f_q, the reciprocal main sieve denominator is the inverse of the sum of products of f_q/(1-f_q) up to this level. This sum retains a positive fraction of the full product by Markov's inequality, since the independent product model has expected log divisor equal to the sum of f_q log q <=2 log y+O(1). Zero-density primes can be omitted. The squared weights give rounding error at most y^(16+o(1)) by the divisor bound, negligible here. This argument also gives reciprocal mass O(1/Z) of y-rough u per unit log interval in the above range by using only the forbidden class zero.

Write ||f||_* = ||f||_1+||f'||_1 and Delta_h g(x)=g(x)-g(x-h). Partition x_u into unit intervals. Bounding suprema by interval averages plus integrals of the absolute derivative, with bounded overlaps, gives

    sum_{u rough} E_0(x_u)/u << ||g_a||_*/Z,
    sum_{u rough} E_h(x_u)/u << (||Delta_h g_a||_* + ||g_a'||_1)/Z.       (7)

For the moving endpoint in the second estimate use
|g_a(x+v)-g_a(x)| <= integral_{x-2}^{x+2} |g_a'(t)| dt before taking the supremum. This is why an unshifted derivative term occurs.

**Fourier estimate.** The details are included to distinguish a first difference from a second difference. Let gamma=sqrt(2), C=10^5, d_a=b_0(a) a^(C/Z)/a. In this paragraph sum over squarefree a<=N^0.000101 supported on primes <=exp(Z), with omega(a)>=2. Then

    sum d_a ||g_a||_*                                        << sqrt(L) Z^(3/2),
    sum_{P^-(a)<=exp(t)} d_a ||g_a||_*                       << sqrt(L) Z^(3/2) (t/Z)^alpha,
    sum d_a (||Delta_h g_a||_* + ||g_a'||_1)                 << sqrt(L) Z^(3/2) min(1,(h/Z)^alpha),  (8)

where log 2<=t<=Z. To prove these bounds, all functions have support of length O(L), so Cauchy–Schwarz and Plancherel cost O(sqrt(L)) times the sum of the frequency-band L2 norms. With frequency xi and transform using exp(-i xi x), the transform of g_a away from zero is

    -xi^(-2) product_{q|a}(1-exp(-i xi log q)).

This follows by differentiating twice in distributions. A derivative adds i xi, and the first difference adds 1-exp(-i h xi). For each band choose positive multiplicative weights Y_a. By Cauchy–Schwarz the d_a-weighted sum of L2 norms on the band, with common multiplier m(xi) including the inverse square, is at most

    [ U integral_band |m(xi)|^2 V(xi) dxi ]^(1/2),
    U = sum d_a/Y_a,     V(xi) = sum d_a Y_a product_{q|a}|1-exp(-i xi log q)|^2.

We may now remove the size restriction on a. In Euler product upper bounds use d_q <<_C 1/q and sum_{q<=exp(Z)} |d_q-1/q| <<_C 1 by Mertens and partial summation.

- For 1/(2T)<|xi|<=1/T, dyadic T from 1 up to Z, take Y_q=T/log q for log q<=T and 1/sqrt(2) otherwise. Both U and V are O((Z/T)^gamma). Up to exp(T) their local logarithms sum to O(1) since each is O_C(log q/(Tq)). Above exp(T) use Mertens and, for V, the cosine sum sum cos(xi log q)/q over exp(T)<q<=exp(Z). It is the integral of cos(xi v)/v from T to Z plus O(1) by the prime number theorem with classical error, and is O(1) by integration by parts. When a prime <=exp(t) is required and t<=T, designating it gives an extra O(t/T) in each sum.
- For |xi|<=1/Z, take Y_q=Z/log q. Then U << 1 and V << (|xi|Z)^4. Indeed the sum of the nonconstant local terms for V is O((|xi|Z)^2) and at least two primes are needed. Marking a prime <=exp(t) gains O(t/Z) in both, retaining the two-prime requirement in V.
- For |xi|>1 use Y_q=1/sqrt(2) everywhere. Then U << Z^gamma and V << Z^gamma (1+log(2+|xi|))^O(1). For the cosine sum below log q=(1+log(2+|xi|))^3 use Mertens. Above that threshold the prime number theorem error after partial summation costs O(1), since the exponential decay in sqrt(log q) absorbs the frequency. The high-band integral converges even with the derivative.

Before the sqrt(L) factor, the middle-band cost for g_a is O(Z^gamma T^alpha), with an extra 1/T for its derivative. The low band costs O(Z^(3/2)) or O(Z^(1/2)) respectively, and the high band costs O(Z^gamma) for either. For the marked estimate the middle bands gain min(1,t/T), the low band t/Z. For the first difference they gain min(1,h/T) and min(1,h/Z) respectively. Geometric summation proves (8) because 0<alpha<1. The unshifted derivative alone costs O(sqrt(L) Z^gamma), absorbed for h>=1.

**Completing the moments.** Use a_i <<_w L. From (6), (7) and (8) the cost of a scale for omega(a)>=2, divided by S N, is at most a constant times

    L Z^(-3) sqrt(L) Z^(3/2) exp(-10s) = s^(3/2) exp(-10s)

times (eta s)^alpha in (4), or (hs/L)^alpha in (5). For j>0 the exponential is from a>N^kappa and C kappa=10. At j=0 omit the exponential since s_0 is fixed. For eta L>Z/2 the unrestricted estimate suffices after a constant factor. These scale bounds are summable. For a=1 or a prime at scale zero the cost relative to S N is bounded by a constant times L/Z^2 multiplied by the corresponding elementary sum. In (4) that sum is O(eta L) for eta L<=Z/2 since a=1 is excluded and sum_{q<=exp(eta L)} (log q)/q << eta L. Otherwise it is O(L). In (5) it is

    O(h + sum_{q<=exp(Z)} min(h,log q)/q) = O(h (1+log^+(Z/h))).

These bounds give (4) and (5) also in the exceptional cases. All constants here are asymptotic and may be very large.

### 3. Recovering the signed test

For squarefree n>1 the logarithmic divisor identity, pairing d with n/d, gives Lambda(n)=(1-mu(n)) F_{sqrt(n)}(n). On nonsquarefree n the desired prime indicator vanishes. For those having a prime factor <=L^1000, use (4) with eta=1000 l/L. At most O(N/L^1000) of the others are divisible by a prime square with prime >L^1000. Their cost is O_w(N/L^2) by the same second divisor moment as above. Applying (5) with v(n)=log(n/N)/2 gives

    G = sum_i a_i (1-mu(n)) F_K(n) + O_w(M (h/L)^alpha).

For clarity, C_K=sum_{d<=K,(d,N)=1} mu(d) log(K/d)/phi(d) equals S+O_A(L^(-A)) for fixed A. Indeed the Dirichlet series of the unsmoothed coefficients is H(s)/zeta(1+s), where the factors of H are (1-q^(-1-s))^(-1) at q|N and (1-q^(-s)/(q-1))/(1-q^(-1-s)) otherwise. For H(s)=sum h_j j^(-s) the absolute coefficient moment sum |h_j|j^(1/l) is at most l^O(1). This follows by absolute convergence away from N and splitting q|N at L, using q^(1/l)<=e below L and O(L/l) prime divisors above it. Convolve with mu(d)/d and split j at sqrt(K). The tail is negligible even with the trivial O(L^2) bound. Below the split the prime number theorem gives sum_{d<=x} mu(d)log(x/d)/d=1+O_A((log x)^(-A)) at x=K/j. Evaluate H(0)=S.

Partial summation and Bombieri–Vinogradov up to K<=sqrt(N)/L^B now give sum_i a_i F_K(n)=c N C_K+O_w(N/L^2). Here B is chosen to absorb the coefficient bound L. The marked sum is exactly T + A_1 C_K. Subtracting proves (1).

## First unsupported estimate / gaps

The remaining analytic target is a one-sided bound for W or D at a prescribed N. In particular, (2) gives a sufficient condition W <= (1/5-epsilon) M when r=5, since W>=log(K/4)D_2 controls the actual first-modulus penalty 4D_2/(c N) in Step 1. In this last assertion keep D_2 in place of D there. No such upper bound is supplied here. The moment estimates alone provide no cancellation of T.

## Quantitative gain (or quantified obstruction)

The earlier small-square argument gave 1/20 for the scalar lower bound when 5 does not divide N. The first eligible prefix converts that to 1/5 at the cost of a penalty forced small by the very bound under investigation. The error at h=B l is now O_w((l/L)^alpha). Neither the error nor the gain is an effective numerical certificate at accessible N. The window implies i<p for N=3p+3 and large p, and i<P for 2P<=N<=4P. Failure in this window alone would not disprove either wider assertion.

## Finite algebra checks

The code uses h=1 for finite illustration, outside the asymptotic BV prescription. It checks the first eligible prefix, the exact cap from multiples of r but not r^2, the partial summation inequality and the signed decomposition with the actual residual E. It makes no inference about the error term. Output columns are p, N, r and pairs in the open interval.

```python
from math import log, exp, sqrt, gcd
from sympy import primerange, mobius, totient, divisors, isprime, nextprime

def check(p):
    assert isprime(p)
    N = 3*p+3
    r = 2
    while N % r == 0:
        r = int(nextprime(r))
    L = log(N)
    h = 1
    K = sqrt(N)*exp(-h)
    assert K > r
    A = {}
    U = E = G = cap = 0.
    pairs = 0
    for i in primerange(21*N//100+1,(24*N+99)//100):
        t = (100*i-21*N)/(3*N)
        a = log(i)*exp(4-1/(t*(1-t)))
        n = N-i
        mu = int(mobius(n))
        cap += a*int(n%r==0 and n%(r*r)!=0)
        f = 0.
        for d in divisors(n):
            if d>K:
                break
            A[d] = A.get(d,0.) + mu*a
            f += int(mobius(d))*log(K/d)
        pairs += int(isprime(n))
        g = log(n) if isprime(n) else 0.
        U += a*f
        G += a*g
        E += a*(g-(1-mu)*f)
    m = A.get(1,0.)
    C = log(K)
    T = W = D = 0.
    b = 1
    while b<K:
        s = peak = 0.
        for d in range(b+1,min(2*b,int(K))+1):
            if gcd(d,N)>1:
                continue
            v = int(mobius(d))
            y = int(totient(d))
            x = v*(A.get(d,0.)-m/y)
            C += v*log(K/d)/y
            T += x*log(K/d)
            s += x
            if d==r:
                assert abs(s-(m/(r-1)-A.get(r,0.))) < 1.e-8
            peak = max(peak,s)
        D = max(D,peak)
        W += peak*log(K/b)
        b *= 2
    assert D+1.e-8 >= m/(r-1)-cap
    assert T <= W+1.e-8
    assert abs(G-(U-T-m*C+E)) < 1.e-6
    return p,N,r,pairs

for p in (233,1009,10007,100003,1049,11549):
    print(check(p))
```

```
(233, 702, 5, 0)
(1009, 3030, 7, 8)
(10007, 30024, 5, 23)
(100003, 300012, 5, 184)
(1049, 3150, 11, 9)
(11549, 34650, 13, 53)
```

## Next action

Check the moving endpoint and the one-variable sieve independently. For r=5 study the weighted sum W directly, retaining its triangular weights instead of replacing every D_k by their maximum.
