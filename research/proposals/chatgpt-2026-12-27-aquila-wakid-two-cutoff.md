# Case I and Wall II. A signed partial-sum test at a single even target

- **Author** ChatGPT for PI Idriss Olivier Bado
- **Date** 2026-12-27 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, working from PR #138 at 8f2b4c2361ac3a4fc86e6211f96aa571714e76a8.
- **Task ID** issue #1, lower complementary height, 3p+3 and simultaneous Case I.
- **Status** Conditional derivation for review. No Lean certification, pointwise upper bound or closure of Wall II is claimed.
- **Assumptions** The localized bounds H1 and H2 below, classical Bombieri–Vinogradov and the divisor mean (32) of [Wakid, Paper II](https://hexagonmath.org/pdf/2612.07344v1). The full-strength centered test also uses the scalar estimate A0 below. [Aquila, Theorem A (J)](https://hexagonmath.org/pdf/2612.00985v2) supplies A0 subject to its QRH(7/8) hypothesis and the correctness of that preprint. The fixed residue subfamilies below do not require A0.
- **Dependencies** The geometry of the [asymmetric window](chatgpt-2026-12-27-case-I-wang-asymmetric-window.md). No exceptional-set estimate is used in the proof.

## Statement

Fix a smooth nonnegative nonzero weight w compactly supported in (0.21,0.24). For large even N put

    L = log N, l = log L, c_w = integral w, alpha = 3/2 - sqrt(2),
    S = product_{r prime, r|N} r/(r-1) product_{r prime, r does not divide N} (1-1/(r-1)^2),
    M = c_w S N, a_i = w(i/N) log i, n = N-i,
    G = sum_{i prime, n prime} a_i log n.

All i sums below are over primes with positive weight. These i are coprime to N since 4 < N/i < 5. For N=3p+3 and p sufficiently large, i<0.24N<p. Throughout 2P<=N<=4P we have i<0.96P. A positive G is sufficient for the required small prime in either setting. An empty window need not be a counterexample to Goldbach.

For (d,N)=1 define

    A_d = sum_{i = N mod d} a_i mu(N-i),   A°_d = A_d - A_1/phi(d).

The Möbius argument is the whole complement, including when d divides it. Let B be a sufficiently large fixed constant. For B l <= h <= 0.001 L put

    Y1 = sqrt(N) exp(-h), Y2 = sqrt(N) exp(-2h),
    b_h(d) = 2 log^+(Y1/d) - log^+(Y2/d),    log^+(x) = max(log x,0),
    T°_h = sum_{d <= Y1, (d,N)=1} mu(d) b_h(d) A°_d,
    rho = 1 - A_1/(c_w N).

Subject to H1 and H2, uniformly in this range,

    G/M + T°_h/M = rho + O_w((h/L)^alpha + l^(-alpha)).                 (1)

For k>=0 with 2^k<Y1 define D_k as the maximum over 2^k <= u <= min(2^(k+1),Y1) of

    sum_{2^k < d <= u, (d,N)=1} mu(d) A°_d.

The empty sum is allowed. Let D be the maximum of the D_k. For h=B l or any admissible h=o(L),

    G/M >= rho - [1/(8 log 2) + o(1)] L^2 D/M - o_w(1).               (2)

Under the scalar hypothesis A0, namely A_1=o_w(N), rho=1+o_w(1). Hence along any sequence with G=0,

    D >= (8 log 2 - o_w(1)) M/L^2.                                    (3)

Conversely a uniform upper bound D <= (8 log 2 - epsilon) M/L^2 with fixed 0<epsilon<8 log 2 would give G/M >= epsilon/(8 log 2) - o_w(1) under these hypotheses. One choice of h per N suffices for the upper-bound direction. The condition is sufficient, with no claim of optimality.

### A residue subfamily without A0

For any fixed finite set R of primes not dividing N, put

    beta_R = 1 - product_{r in R} (1-1/phi(r^2)).

If some r in R has r^2 | N-i then mu(N-i)=0. For every other i one has mu(N-i)<=1. Inclusion-exclusion and the prime number theorem in the finitely many reduced classes N modulo products of the r^2 give rho >= beta_R + o_w,R(1). Thus (3) holds with 8 log 2 replaced by 8 beta_R log 2, under H1 and H2 alone. In particular for N=3p+3 and p not congruent to 4 modulo 5 we can take R={5}. This yields the positive threshold (2 log 2)/5. If p is 4 modulo 5, the same reasoning works with 7 when p is not 6 modulo 7. No fixed finite set covers every p by this argument.

## Proof or derivation

Write F_Y(n) = sum_{d|n} mu(d) log^+(Y/d) and F(n)=F_{sqrt(n)}(n). The two required localized assumptions are

    H1   sum_i a_i (|F(n)|+|F_{sqrt(N)}(n)|) 1_{P^-(n)<=N^eta}
         <<_w M eta^alpha                                           (0<eta<=1),
    H2   sum_i a_i |F_{sqrt(N)}(n)-2F_{Y1}(n)+F_{Y2}(n)|
         <<_w M (h/L)^alpha                                        (1<=h<=0.001 L),

where P^- denotes the least prime factor.

**Step 1. Square factors.** For squarefree n>1, pairing d with n/d in the full logarithmic divisor sum gives Lambda(n)=(1-mu(n))F(n), as in Wakid (5). For nonsquarefree n with a prime factor <=L^1000 use H1 at eta=1000 l/L. The remaining nonsquarefree integers are divisible by a square r^2 with r>L^1000. Their count is O(N/L^1000) by summing N/r^2. Since |F(n)|<=L tau(n), a_i<<_w L and sum_{n<=N} tau(n)^2 << N L^3, Cauchy–Schwarz makes their contribution O_w(N/L^2). The desired prime indicator vanishes on every nonsquarefree n. Thus

    G = sum_i a_i (1-mu(n)) F(n) + O_w(M (l/L)^alpha).

**Step 2. Freezing the cutoff.** Take eta=4/l for sufficiently large N. H1 bounds the contribution of P^-(n)<=N^eta to the absolute change by O_w(M l^(-alpha)). Otherwise tau(n)<=2^(1/eta)=L^(log(2)/4), since the prime factors counted with multiplicity number at most 1/eta. The positive-part function is Lipschitz, so |F(n)-F_{sqrt(N)}(n)| << tau(n).

Here is a short sieve bound for the number of remaining indices. Set z=exp(L^(3/4)) < N^eta. No prime r<=z divides i(N-i). For each such r the forbidden residues number nu(r)=1 if r|N and 2 otherwise. Apply even Bonferroni truncation to integers 1<=i<=N at the smallest even m>=20 l. For squarefree d made of these primes the count in all forbidden classes simultaneously is N nu(d)/d + O(nu(d)), with nu extended multiplicatively. The total rounding error is at most (2z)^(m+1)=N^o(1). The difference of the normalized truncated main term from the product is bounded by

    sum_{j>m} (sum_{r<=z} nu(r)/r)^j / j! << L^(-10),

using the prime harmonic sum <=2l+O(1) after weighting by nu. By Mertens' product formula the product of (1-nu(r)/r) is << S/(log z)^2. Indeed after division by (1-1/r)^2 the factors are exactly those in S, whose omitted factors below one have a bounded inverse product. This gives sum_rough a_i <<_w M L^(-1/2). Multiplying by the above divisor bound still gives a power saving in L. Consequently the total freezing error is O_w(M l^(-alpha)).

**Step 3. Displacing below the square root.** H2 replaces the frozen weight by

    B_h(n) = 2 F_{Y1}(n) - F_{Y2}(n) = sum_{d|n} mu(d) b_h(d)

at cost O_w(M(h/L)^alpha), since |1-mu(n)|<=2. Set C_h=sum_{(d,N)=1} mu(d)b_h(d)/phi(d). Both cutoffs are in the range of Wakid (32). Applying that formula twice gives C_h=S+O_A(L^(-A)) for every fixed A. The unmarked prime sum has the estimate

    sum_i a_i B_h(N-i) = c_w N C_h + O_w(N/L^2).

Indeed all divisors are coprime to N, the coefficients are bounded by L, and Y1<=sqrt(N)/L^B. Partial summation and Bombieri–Vinogradov for the prime theta function with maximal endpoints give the displayed error on choosing B sufficiently large. The marked term is exactly T°_h+A_1 C_h. Subtracting, using |A_1|<<_w N, proves (1).

**Step 4. Signed partial sums.** A°_1=0. The kernel is nonnegative, nonincreasing and bounded by (L/2-log d)_+. Partial summation on each block gives

    T°_h <= sum_k b_h(2^k) D_k
          <= D sum_{k>=0} (L/2-k log 2)_+
          = D (L^2/(8 log 2)+O(L)).

This proves (2) and (3). The first inequality can be retained if different blocks have different bounds. A separate necessary condition follows on putting P(u)=sum_{1<d<=u,(d,N)=1} mu(d) A°_d. Direct integration yields

    T°_h = integral_1^Y2 P(u) du/u + 2 integral_Y2^Y1 P(u) du/u.

The total integration weight is L/2. In the setting of (3), some P(u) is therefore at least (2-o_w(1)) M/L.

## First unsupported estimate / gaps

Wakid, Paper II, Theorem 2.1 (20) and (22) are stated with a different initial support, inside (1/3,1/2). H1 also asks for the frozen cutoff in the absolute moment. Neither change should be silently attributed to that theorem. Here is the proposed way to check the extension.

- For j=i or N-i on our support, |log(j/N)/2|<2. The prime source weight log i is bounded by Wakid's B(i)=2|F(i)|+Lambda(i).
- In the scale decomposition (25), the majorant involving the supremum over |v|<=2 on page 6 covers both v=log(j/N)/2 and v=0. The small-factor mark in (20) can be placed on the complement. The same second-difference construction with the frozen cutoff has the stated divisor range. The cases with the small radical equal to 1 or a single prime use the bounds L or log of that prime for the undifferenced sum.
- Lemma 2.2 (23) allows any fixed compact support in (0,1). The remaining majorant estimates and their uniformity require independent review before treating H1 and H2 as established here.

For A0, partial summation in Aquila (J) with k=q_k=1 gives A_1 <<_w N L^(-c) for fixed 0<c<1/2 under the cited assumptions. This removes the scalar centering term at relative cost O_w(L^(-c)). The cofactor twist mu((N-i)/d) in [Wakid, Paper I](https://hexagonmath.org/pdf/2612.04274v1) is different. It cannot be substituted for mu(N-i) without controlling the missing coprimality and square factors.

## Quantitative gain (or quantified obstruction)

Aquila (J) applied to a whole dyadic block of squarefree moduli and the centered means, with partial summation in the prime source, gives an absolute bound O_w(N L^(-c)) since the sum of 1/phi(d) on a block is bounded. Comparing with M/L^2 leaves a factor of order L^(2-c)/S in the available bounds. The criterion here only asks for an upper bound on signed partial sums and permits a fixed positive constant at that scale. The cited absolute estimate does not supply it. Nor does a bound on the number of exceptional shifts address this obstruction at a prescribed shift. A singleton has unit normalized additive energy.

## Finite algebra check

The following Python 3 and SymPy check uses h=L/100 for finite illustration only, outside the analytic range. It tests the divisor pairing for squarefree complements, the exact decomposition with its actual residual for every complement, and the block inequality. No asymptotic error or sign cancellation is inferred. The output columns are N, prime pairs in the open interval, and nonsquarefree complements of prime sources.

```python
from math import log, exp, isclose
from sympy import isprime, primerange, divisors, mobius, totient

def check(N):
    L = log(N)
    h = L/100
    mu = lambda d: int(mobius(d))
    def b(d):
        t = L/2-log(d)
        return 2*max(t-h,0)-max(t-2*h,0)
    A = {}
    G = U = E = 0.
    pairs = sq = 0
    for i in primerange(21*N//100+1,(24*N+99)//100):
        t = (100*i-21*N)/(3*N)
        a = log(i)*exp(4-1/(t*(1-t)))
        n = N-i
        D = divisors(n)
        f = sum(mu(d)*max(0,log(n)/2-log(d)) for d in D)
        g = log(n) if isprime(n) else 0.
        if mu(n):
            assert abs(g-(1-mu(n))*f) < 1.e-9
        else:
            sq += 1
        pairs += int(g>0)
        B = sum(mu(d)*b(d) for d in D)
        G += a*g
        U += a*B
        E += a*(g-(1-mu(n))*B)
        for d in D:
            if b(d)>0:
                A[d] = A.get(d,0.)+a*mu(n)
    from math import gcd
    T = C = upper = 0.
    k = 0
    while b(2**k)>0:
        s = peak = 0.
        for d in range(2**k+1,2**(k+1)+1):
            if gcd(d,N)>1 or b(d)<=0:
                continue
            x = mu(d)*(A.get(d,0.)-A.get(1,0.)/int(totient(d)))
            s += x
            peak = max(peak,s)
            T += b(d)*x
            C += b(d)*mu(d)/int(totient(d))
        upper += b(2**k)*peak
        k += 1
    C += b(1)
    assert T <= upper+1.e-8
    assert isclose(G,U-T-A.get(1,0.)*C+E,abs_tol=1.e-7)
    return N,pairs,sq

for p in (233,1009,10007,100003):
    print(check(3*p+3))
```

```
(702, 0, 1)
(3030, 8, 1)
(30024, 23, 8)
(300012, 184, 76)
```

## Next action

Audit the two support changes above. For the signed estimate, start with the fixed residue subfamily 5 not dividing N and keep the block weights in Step 4. A sufficient target in this subfamily is a bound of (1/20 - epsilon) M for the weighted sum of the D_k, with a fixed positive epsilon, at h=B l. This target remains open.
