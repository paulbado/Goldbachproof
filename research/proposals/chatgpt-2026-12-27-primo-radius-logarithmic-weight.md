# Mur II at 3p+3: logarithmic Möbius weight cancels odd-complexity complements

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 UTC
- **Base commit:** main read at 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; working branch parent observed d9b242c3eb67ccca5136c9cf2a602309d6904715 (PR #138)
- **Task ID:** issue #1 / 3p+3 / weighted primo-radius / follow-up to #137–138
- **Status:** proved on paper (exact identity, uniform upper bound and weighted main-term reduction); independent review pending. No closure of Goldbach or Mur II is claimed.
- **Assumptions:** for the cancellation bound use PNT, Chebyshev, Mertens, and the two-prime upper sieve in Myers, *A generalised Kummer's conjecture*, Glasgow Math. J. 52 (2010), 453–472, Lemma 5.4, p. 466 (Halberstam–Richert Theorem 5.7), DOI 10.1017/S0017089510000340; these are precisely the inputs of #138 (5),(7). For the main term use the classical Möbius zero-free-region bound and Bombieri–Vinogradov in the prime-count version of Myers Lemma 3.2, p. 456, as in #137 §2. Alternatively, the prime-AP GRH estimate in #137 §1 permits B=6. The new cancellation estimate is unconditional for each fixed B>=6.
- **Dependencies:** PI Idriss Olivier Bado, *New Discovery on Goldbach Conjecture*, IJPSAT 13(2) (2019), 216–221, prime-reflection construction; PR #137 (small modulus convolution); PR #138 (two-prime sieve, weighted reciprocal sums). No claimed new literature theorem; logarithmic Möbius inversion is classical. The gain is its application and a uniform low-complexity error on the actual prime-conditioned rows.

## Statement

Use N=3p+3, P=nextprime(p), L=log P, ell=log L, D=floor(sqrt(P)/L^B), I={i odd prime <=P : gcd(i,N)=1}, a=N-i, so P<=a<=4P for sufficiently large p. Set

    R=floor((7/20) ell), y=exp(L^(1/100)),
    W_D(a)=(1/log D) sum_(d|a,d<=D) mu(d) log(D/d),
    H(N)=prod_(q>2 prime|N) (q-1)/(q-2).

Use omega(a) for distinct prime factors and Omega(a) for prime factors with multiplicity. Let G count prime complements. Then:

**Theorem 1.** Uniformly for the indicated heights, unconditionally,

    sum_(i in I, a composite, Omega(a)<=R, omega(a) odd)
      |W_D(a)| <<_B P/L^(2+1/50).                         (1)

In particular every squarefree odd-complexity class in the growing range, including the difficult five-factor classes of #138, is removed in absolute value for this NEW logarithmic score. The former unweighted parity cancellation of #138 was instead strongest on even classes; it cannot be applied to W_D without a separate proof.

**Theorem 2.** Let C2=prod_(q>2 prime)(1-1/(q-1)^2). With the fixed B sufficiently large for ordinary BV, or B=6 under prime-AP GRH,

    sum_(i in I) W_D(a)
      = li(P) * 2 C2 H(N)/log D + O_B(P/L^5).             (2)

Thus exactly the new residual is

    G = li(P) * 2 C2 H(N)/log D - E_even - E_high
          + O_B(P/L^(2+1/50)),                            (3)

    E_even = sum_(i in I, a composite, Omega(a)<=R, omega(a) even) W_D(a),
    E_high = sum_(i in I, Omega(a)>R) W_D(a).

Consequently E_even+E_high <= (1-delta) li(P)*2 C2 H(N)/log D for any fixed delta>0 uniformly eventually suffices for the large-p part of this restricted Goldbach family. This estimate is OPEN. The main term is positive and asymptotic to 4 C2 H(N) P/L² uniformly. Both residuals are signed, and neither may simply be discarded.

## Proof or derivation

### 1. Exact logarithmic cancellation

For b=rad(a), all nonzero mu(d) for d|a occur at divisors of b. Write

    J_x(b)=sum_(d|b, d<=x) mu(d) log(x/d).

If b is squarefree with odd omega(b), then mu(b/d)=-mu(d). At x=sqrt(b), paired divisors d and b/d have equal contributions to the full sum with weight log(sqrt(b)/d), since both signs reverse. There is no central divisor for squarefree b>1. The full weighted sum is Lambda(b) by classical Möbius inversion (sum mu=0 and sum mu(d)log(b/d)=Lambda(b)). Therefore

    2 J_sqrt(b)(b)=Lambda(b).                            (4)

In particular it vanishes exactly when omega(b)>=3 is odd. For b prime it is (log b)/2. The function J_x(b), viewed in log x, is continuous and piecewise affine with slopes sum_(d|b,d<=x) mu(d) of absolute value at most 2^omega(b). (At a divisor crossing the new term has weight zero.) Hence

    |J_D(b)-J_sqrt(b)(b)| <= 2^omega(b) |log D-(log b)/2|. (5)

This avoids any hypothesis about central divisor incidence or the sign of a five-factor profile. It works for squareful a via its radical, subject to controlling the logarithmic shift.

### 2. Weighted row-count estimate

For every actual a with 1<=Omega(a)<=R, choose its largest prime v, and put k=a/v (including k=1). Then v>=P^(1/R)>Z=P^(1/(3R)), and k<=4P/Z. Also gcd(k,N)=1. Apply #138 (5), the two-prime upper sieve to v and N-kv, yielding

    #{eligible v} << H(N) h(k) R² P/(k L²),

where h(k)=prod_(q>2 prime|k)(q-1)/(q-2); a single factor v is removed even if repeated. Each actual row maps to one pair (k,v). Dropping constraints after applying the sieve and using h*(k)=prod_(q^e||k) h(q)^e, the total weighted row count is bounded by

    sum_(i in I, Omega(a)<=R) 2^Omega(a)
    << H(N) R² P/L² * sum_(Omega(k)<=R-1, k odd, q|k=>q<=4P)
                                      2^Omega(k) h*(k)/k.

Put z=7/40. Since z<1, the last sum is bounded by

    z^(1-R) prod_(3<=q<=4P prime) (1-2z h(q)/q)^(-1)
    << z^(-R) L^(2z) <= L^beta,

by Mertens and convergence of the quadratic remainder, where

    beta=2z - (7/20)log z = 0.96003925677... < .9601.

The constant and the log estimate were certified in #138; changing from its two multiset factors to the one product with 2z leaves the same first-order exponent. In particular

    sum_(i in I, Omega(a)<=R) 2^Omega(a)
      << H(N) R² P/L^(2-beta).                          (6)

This is an upper bound only, uniformly for all eligible heights; no prime-pair lower estimate is assumed.

### 3. Transfer to the analytic radius

Rows with a square q²|a for q>y have total score at most

    2^R sum_(y<q<=sqrt(4P)) (P/q²+1)
      << 2^R(P/(y-1)+sqrt(P)) = o(P/L^A)

for any fixed A, even if q ranges over integers. All other repetitions are at primes <=y, so log(a/rad(a))<=R log y. Separately, composite prime powers (omega=1) are at most O(sqrt(P) L) integer values in [P,4P], a negligible total with weight <=2^R. Every remaining composite in (1) has odd omega>=3, hence (4) is zero. Since P<=a<=4P and D=floor(sqrt(P)/L^B),

    |log D-(log rad(a))/2| <<_B ell + R log y,
    log D asymptotic to L/2.

Combine (5),(6) and H(N)<<ell from #138 to obtain

    sum |W_D| <<_B H(N) R² P (ell+R L^.01)/L^(3-beta)
                      + o(P/L^A)
             <<_B P/L^(2+.02).

Indeed 1-beta-.01 > .0299, leaving .0099 to absorb all loglog factors. This proves (1), including nonsquarefree odd-distinct classes whose repetitions are small. For squarefree rows alone the margin is >.0399 before loglog factors.

### 4. Positive main term from the controlled moduli

With F_N(t)=sum_(d<=t,(d,N)=1) mu(d)/phi(d), #137 §2 establishes its convolution with a0(n)=mu(n)/n and h_N. The same convolution split at sqrt(t), without restricting to t=D, gives for every t>=D

    F_N(t) <<_A ell (log t)^(-A) + t^(-1/8) exp(C sqrt(log(3N))).

Indeed the absolute h_N norm at exponent zero is O(ell) and its weighted norm at exponent 1/4 is bounded as in #137 (9); the classical zero-free-region bound gives arbitrary log powers for the partial sums of a0. Consequently the weighted summatory expression

    Q_N(D)=sum_(d<=D,(d,N)=1) mu(d)/phi(d) log(D/d)
           = integral_1^D F_N(t) dt/t

differs from integral_1^infty F_N(t)dt/t by O_A(L^(-A)) for any fixed A (choose A+2 in the preceding bound). For fixed N, the latter integral equals the derivative at s=0 of

    A_N(s)=sum_(d>=1,(d,N)=1) mu(d)/(phi(d)d^s)
          = zeta(1+s)^(-1) H_N(s),

where H_N is the absolutely convergent convolution Euler factor at s=0. To see the sign, for s>0 partial summation gives A_N(s)=s integral_1^infty F_N(t)t^(-s-1)dt, and the integrable tail bound permits the limit s down to zero. Thus A_N(s)/s tends to that integral, and zeta(1+s)^(-1)/s tends to 1.

For q|N the local H_N(0) factor is (1-1/q)^(-1); otherwise it is 1-1/(q-1)^2. Because N is even, their product is

    H_N(0)=2 C2 prod_(q>2 prime|N)(q-1)/(q-2)=2 C2 H(N).

This is a positive main term, unlike the unweighted sum F_N(D) (which is itself small). Now exchange the finite sums over i and d. All AP coefficients mu(d) log(D/d)/log D have modulus <=1. The summed absolute AP errors are O(P/L^5) by the same BV input as #137 for sufficiently large B; under prime-AP GRH use D sqrt(P)L <= P/L^5 at B=6. The removed prime divisors of N contribute O(D log N). Hence

    sum_i W_D(a) = li(P) Q_N(D)/log D + O(P/L^5),

giving (2) with arbitrary log power in Q_N(D)'s tail. A prime a>D has W_D(a)=1, and (1) bounds the remaining odd-distinct low-complexity rows. Decompose the sum to obtain (3).

### 5. Why finitely many sharp cutoffs cannot achieve universal sign control

This is a separate exact shape obstruction to the multi-cutoff suggestion at the end of #138. Let 0<t1<...<tk<=1/2 be fixed logarithmic cutoff exponents, and real w_j with sum_j w_j=1. Define for a positive weight profile x_l totaling 1 the sharp score U_t(x)=sum_(S: sum_(l in S)x_l<t)(-1)^|S|. Then the composite score sum_j w_j U_tj(x) has no finite upper bound over all odd-length profiles. (This is a statement about factor shapes, not about occurrence on actual prime rows.)

Choose an index j with w_j>0. Choose 2m+1 tiny equal weights epsilon and two marked weights. If t_j<1/2, take a marked weight t_j-(2m+1)epsilon/2 and the other weight completing the total to 1, which exceeds 1/2 for sufficiently small epsilon. Choose epsilon so the total tiny mass is below the smallest cutoff and the interval of subset masses around the first marked weight contains no other cutoff. At every other cutoff the tiny subsets form complete alternating sums, hence the score is zero. At t_j the marked contribution equals -(-1)^m binom(2m,m). If t_j=1/2, take the two marked weights equal to (1-(2m+1)epsilon)/2; the same argument gives twice this value. For odd m the isolated score is positive and unbounded. All thresholds have strict separation. Such fixed profiles can be realized by prime factors of sizes P^x_l using PNT (with distinct factors, product between P and 4P); this does NOT establish primality of N-a. A finite family with several cutoffs having the same limiting exponent on the log scale can be grouped, including logarithmically shifted versions near 1/2.

The logarithmic weighting instead integrates sharp cutoffs continuously, giving (4). It is not a universal nonpositive composite weight: even-distinct profiles remain. For instance a squarefree semiprime a=uv with u<v has J_sqrt(a)=log u>0. A balanced four-factor shape has negative J_sqrt(a), so the even signed sum needs arithmetic cancellation. Neither the sharp-cutoff obstruction nor the log-weight identity settles the actual signed residual.

## First unsupported estimate / gaps

Theorem 2 has a known positive main term, but E_even+E_high is uncontrolled at the needed scale. The even side includes semiprimes and cannot inherit #138's even-parity sharp-cutoff estimate; that estimate concerns U_D, not the integral of U_t. The high-complexity sum has no proved negligible bound. To close the restricted family we need a uniform positive gap in (3), not an assumed parity/independence model. Effectivity and finite coverage are also unresolved. No Lean formalization or independent review has been performed.

## Quantitative gain (or quantified obstruction)

All odd-distinct composite scores with multiplicity <=floor(.35 loglog P) are now negligible in ABSOLUTE value O(P/log^(2.02) P) for the logarithmically weighted cutoff. This removes the previous B3/B5 competition inside that growing range, at the cost of a different even residual. The main term is explicit and positive. This is a changed reduction, not a monotone improvement of the full error from #138. The sharp finite-cutoff profile obstruction explains why merely tuning finitely many signed weights cannot yield a universal pointwise certificate.

## Next action

Estimate the even-distinct weighted sum relative to the explicit 2 C2 H(N) li(P)/log D; begin with the semiprime contribution and the compensating signs of four-factor profiles. Do not drop E_high. If a uniform quantitative gap cannot be achieved, seek an exact relation between the original sharp score and this integrated score at the SAME prime-conditioned heights, rather than replacing arithmetic correlations by a heuristic. Keep all follow-ups in the existing primo-radius branch/PR.

### Finite diagnostic checks

Executed an exact factor-vector test on integers 2..40000: 15,865 odd-distinct composites (omega>=3). For each prime r in rad(a), the coefficient of log r in 2J_sqrt(rad(a)) was computed as sum_(d|rad(a), d²<=rad(a)) mu(d)(1-2*1_(r|d)), and every coefficient was zero. Additionally verified the Lipschitz inequality at a diagnostic cutoff floor(sqrt(a-1)/2), with D>=1. The same checks for actual prime-complement rows at 667 heights p<=5000 and D=floor(sqrt(P)) gave 29,829 eligible rows, all passing. These diagnostic cutoffs are NOT the asymptotic D and do not certify the analytic bounds. The identities were checked by integer exponent vectors, and the Lipschitz inequality by floating-point logs with 1e-10 tolerance.

Reproduction (Python 3, standard library):

```python
from math import gcd, isqrt, log
M=40000
spf=list(range(M+1))
for q in range(2,isqrt(M)+1):
    if spf[q]==q:
        for n in range(q*q,M+1,q):
            if spf[n]==n: spf[n]=q
def check(a,D):
    f=[]; n=a
    while n>1:
        q=spf[n]; f.append(q)
        while n%q==0: n//=q
    m=len(f)
    if m<3 or m%2==0: return False
    b=1
    for q in f: b*=q
    cs=[0]*m; jd=0.
    for mask in range(1<<m):
        d=1; s=1
        for j,q in enumerate(f):
            if mask>>j&1: d*=q; s=-s
        if d*d<=b:
            for j in range(m): cs[j]+=s*(1-2*(mask>>j&1))
        if d<=D: jd+=s*log(D/d)
    assert cs==[0]*m
    assert abs(jd)<=abs(log(D)-log(b)/2)*2**m+1e-10
    return True
print(sum(check(a,max(1,isqrt(a-1)//2)) for a in range(2,M+1)))
ps=[q for q in range(2,M+1) if spf[q]==q]
n=0; h=0
for p,P in zip(ps[2:],ps[3:]):
    if p>5000: break
    h+=1; N=3*p+3
    for i in ps:
        if i>P: break
        if i==2 or gcd(i,N)!=1: continue
        n+=check(N-i,isqrt(P))
print(h,n)
```

No paid external model or paid API calls were made. Main is unchanged by this contribution.
