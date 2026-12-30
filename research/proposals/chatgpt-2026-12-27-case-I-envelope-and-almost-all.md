# Case I (2P <= N <= 4P): critical-rank envelope, simultaneous almost-all theorem, and finite verification

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 UTC
- **Base commit:** main observed 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; follow-up to ae7e0ac, the additive band programme
- **Task ID:** issue #1 / first autonomous Goldbach-type assertion A_1
- **Status:** exact elementary rank-envelope equivalence, classical circle-method consequence proved below, and finite computation. Universal Case I remains open. No assertion of novelty for the classical almost-all method; no Lean verification or independent referee review.
- **Assumptions:** Dirichlet approximation, Siegel–Walfisz in prime APs (Montgomery–Vaughan, *Multiplicative Number Theory I*, Cor. 11.21; Vaughan's lecture notes, https://personal.science.psu.edu/rcv4/571s25/Class571-03.pdf#page=44), classical Vaughan/Vinogradov bound for prime exponential sums (e.g. equation (3.2), https://real.mtak.hu/164172/1/PJ_DESCARTES_Conjecture1109.pdf#page=7), Chebyshev and Parseval. No RH or EH. The elementary envelope and finite verification require none of these estimates.
- **Dependencies:** Goldbach/WilliamsonDual.lean and ae7e0ac (A_1 equivalent to absence of BadFamily); hybrid parity note 9486ad63 (remaining pointwise weighted tail and high-complexity obstruction).

## Statement

Case I (A_1): for prime P>=5 and even N with 2P<=N<=4P, seek odd primes i,r with 3<=i<=P<=r and N=i+r or N=i+3r.

**Theorem 1 (critical-rank envelope).** For any even N>=10 write

    g(N)=min { i odd prime <=N/2 : N-i prime }, infinity if empty;
    t(N)=max { r prime >=N/4 : N-3r odd prime >=3 }, 0 if empty;
    P_min(N)=least prime >=max(5,ceil(N/4));
    P_crit(N)=least prime >=max(5,ceil(N/4),t(N)+1).

For every admissible prime P in [max(5,N/4),N/2], Case I holds at (P,N) iff

    P>=g(N) OR P<=t(N).

Consequently Case I holds for EVERY admissible prime P at fixed N iff P_crit(N)>N/2 or g(N)<=P_crit(N). A stronger sufficient criterion is g(N)<=P_min(N).

**Theorem 2 (simultaneous almost-all).** There is an absolute c>0 such that for every fixed A>0, outside a set E_A(X) of at most O_A(X/(log X)^A) even integers N in [X,2X], there are at least c X/(log X)^2 representations

    N=i+r, i,r odd primes, X/8<i<=X/4.

In particular, each good N satisfies Case I for EVERY admissible prime P simultaneously, using multiplier 1 alone. Thus for fixed large prime P, at most O_A(P/(log P)^A) even heights in [2P,4P] can fail Case I. For consecutive p,P and j<=p prime, the same exceptional count bounds the number of candidate labels j in 3p+j that can fail at this rank. For each fixed odd prime j, the number of exceptional p in [X,2X] for 3p+j is also O_A(X/(log X)^A), by injectivity and finitely many dyadic coverings.

These are exceptional-set results, not pointwise closure. Indeed the theorem is a standard-style classical deduction for a prescribed macroscopic prime interval; it is stated here for the exact simultaneous-rank target and no literature novelty is claimed.

**Finite verification.** For every even 10<=N<=4,000,000, the stronger criterion g(N)<=P_min(N) was verified using an exact Eratosthenes primality table. Thus Case I holds on this finite range for every admissible prime P>=5, with multiplier 1 alone. Total 1,999,996 even integers, zero failures. Largest observed g(N)=751, at N=3,807,404. This is computational, not a Lean or asymptotic proof.

## Proof or derivation

### 1. Exact envelope

If N=i+r with i<=P<=r and P<=N/2, then i<=N/2 and the smaller Goldbach component is at most P. Conversely if g(N)<=P, choose i=g(N), r=N-g(N)>=N-P>=P. Thus the multiplier-1 condition is exactly P>=g(N).

If N=i+3r with r>=P>=N/4, then i=N-3r<=N/4<=P. The small component is automatically admissible. Therefore existence of any such r>=P is equivalent to t(N)>=P. The union of the two permitted prime-rank intervals follows. Primes not already covered by multiplier 3 start at the explicitly defined P_crit, and multiplier 1 covers a monotone upper interval. This proves the criterion, including empty intervals. For N divisible by 3 the only possible i in a multiplier-3 representation is i=3, so t(N)=(N-3)/3 if this is prime and >=N/4, otherwise 0; this is an additional exact simplification.

Example: for first-failure N=3p+j with P=nextprime(p), if j-3(P-p) is an odd prime >=3, then i=j-3(P-p), r=P is a certificate immediately. This observation is only a sufficient test, not an existence result.

### 2. Circle-method setup for a fixed dyadic block, not a fixed rank

Put L=log X, e(t)=exp(2 pi i t). Let I=(X/8,X/4], J=(3X/4,2X]. Use von Mangoldt sums S(alpha)=sum_(n in I) Lambda(n)e(n alpha), T(alpha)=sum_(n in J) Lambda(n)e(n alpha). Then

    R(N)=integral_(R/Z) S(alpha)T(alpha)e(-N alpha)d alpha

counts weighted representations in I,J, exactly. For N in [X,2X], the overlap of these real intervals under reflection N-t has length X/8 (endpoints of zero measure), since N-I is contained in the closure of J.

Fix Q=L^B with B chosen large depending on the desired exceptional-set exponent A. On the circle take disjoint major arcs around reduced a/q with q<=Q and distance <=Q/X (disjoint for large X since Q³=o(X)). Dirichlet approximation with denominator cap ceil(X/Q) gives on minor arcs q>Q, q<=ceil(X/Q), and |alpha-a/q|<=1/q². Classical Vaughan's estimate, applied to the two prefix sums defining S, gives

    sup_minor |S(alpha)| << X L^4 / sqrt(Q) + X^(4/5) L^4.

For B sufficiently large this is <= C_A X/L^C for arbitrarily prescribed C. Parseval and Chebyshev give integral |T|²=sum_(n in J)Lambda(n)^2 << X L. The minor arc coefficients R_m(N) consequently satisfy

    sum_(N integer) |R_m(N)|² <<_C X³/L^(2C-1).           (1)

This is mean-square control, not a pointwise minor-arc bound.

### 3. Major arcs: uniform positivity despite variable N

On a major arc alpha=a/q+beta, Siegel–Walfisz and partial summation give

    S(alpha)=mu(q)/phi(q) V_I(beta)+O_{B,D0}(X/L^D0),
    T(alpha)=mu(q)/phi(q) V_J(beta)+O_{B,D0}(X/L^D0),

where V_I(beta)=integral_I e(beta t)dt and similarly V_J, and D0 can be arbitrarily large for fixed B. Indeed sum over reduced residue classes using the SW bound with arbitrarily many log powers, partial summation costs O(1+|beta|X), and summing over classes costs at most O(Q); non-reduced prime powers contribute O(log q log X). The endpoints are all constant multiples of X. The major-arc total measure is O(Q³/X), so the integrated error in the product is o(X) with D0 chosen large enough.

Let c_q(N) denote the Ramanujan sum. The common arc width gives

    R_M(N)= S_Q(N) * integral_(-Q/X)^(Q/X)
                         V_I(beta)V_J(beta)e(-N beta)d beta + o(X),
    S_Q(N)=sum_(q<=Q) mu(q)^2 c_q(-N)/phi(q)^2.

Fourier inversion for the interval convolution gives the full real integral equal to X/8 throughout [X,2X]. Because |V_I|,|V_J|<< min(X,1/|beta|), the truncation costs O(X/Q). Also |S_Q|<=sum_(q<=Q)1/phi(q)<<log(2Q): use q/phi(q)=sum_(d|q)mu²(d)/phi(d) and convergence of sum mu²(d)/(d phi(d)). Thus the error from truncation is o(X).

For even N, split squarefree q=d e with d|rad(N), (e,N)=1. The exact Ramanujan sum becomes c_q(-N)=phi(d)mu(e), so

    S_Q(N) = sum_(d<=Q, d|rad(N)) 1/phi(d)
                 sum_(e<=Q/d,(e,N)=1) mu(e)/phi(e)^2.

Each inner sum has initial term 1, and the absolute sum of all other terms is at most

    prod_(s>2 prime)(1+(s-1)^(-2))-1
      <= exp(sum_(m>=1)1/(4m²))-1
      = exp(pi²/24)-1 <1.

Thus each inner sum is >=c0=2-exp(pi²/24)>0, uniformly in N and Q/d>=1. The outer terms are all nonnegative; even just d=1 suffices for S_Q(N)>=c0. This avoids a nonuniform estimate for the absolute tail of the full singular series at unusually divisible N.

The major-arc contribution is therefore >=c0 X/8 + o(X) uniformly for even N in [X,2X], so >=c0 X/16 eventually.

### 4. Exceptional set and deduction of simultaneous rank coverage

Choose C with 2C-1>A. By (1) the set of N with |R_m(N)|>c0 X/32 has size O_A(X/L^A). Outside this set R(N)>=c0 X/32. Non-prime prime powers in either I or J give O(sqrt(X) log X) possible values and weights at most O(L²), hence a uniform O(sqrt(X)L³)=o(X) error. Pure prime pairs consequently have total weight >= c0 X/64 eventually. Divide by log²(2X) to obtain the asserted unweighted lower bound with an absolute c>0.

For such a pair i<=X/4<=N/4<=P and r=N-i>=3N/4>=P at every admissible rank P. Both primes are odd eventually. Thus a single family of representations works simultaneously for all P (not separate exceptional sets for each P). For fixed large P take X=2P. Intersect its exceptional set with N=3p+j to get the claimed bound on candidate j. For fixed j and p in [X,2X], the N=3p+j are distinct and lie in a union of finitely many dyadic blocks at scale X; apply the same theorem. No lower bound for each exceptional N follows. In the context of the hybrid identity, outside the exceptional set the large-lcm tail minus high-complexity score has this positive gap, up to its previous small error; on exceptional heights that gap is still open.

## First unsupported estimate / gaps

A finite initial interval and an arbitrarily log-sparse exceptional set do not prove universal Case I. In the envelope, it remains to establish g(N)<=P_crit(N) whenever P_crit<=N/2 for every remaining even N; in particular low offsets N=3p+3 where the restricted binary prime pair is required. The exceptional set bound does not force it empty. SW also introduces ineffectivity in the analytic thresholds. No claim that this is a new classical Goldbach exceptional-set theorem, or that its adaptation alone warrants a journal publication.

## Quantitative gain / next action

The exact threshold reformulation eliminates separate checking of every P for each N. The proof gives one common exceptional set of heights for ALL ranks in the Case I band, and a positive quantitative lower bound outside it (no reliance on a heuristic parity model). Exact finite checks to 4 million have no failure. The original goal is pointwise; next attack should use the envelope to address exceptional N and the prime-conditioned hybrid tail specifically there, rather than merely shrinking the exceptional set by more log powers. Keep the threshold and eventual proof status explicit; retain separate central-height Omega work.

### Reproducibility

Executed a JavaScript Eratosthenes sieve up to M=4,000,000 and the following exact test, with integer array indices. A Python 3 equivalent (standard library only) is:

```python
from bisect import bisect_left
from math import isqrt
M=4_000_000
P=bytearray(b'\x01')*(M+1)
P[0:2]=b'\x00\x00'
for q in range(2,isqrt(M)+1):
    if P[q]:
        P[q*q:M+1:q]=b'\x00'*((M-q*q)//q+1)
ps=[q for q in range(3,M+1,2) if P[q]]
count=fail=0
maxg=maxn=0
for n in range(10,M+1,2):
    pmin=ps[bisect_left(ps,max(5,(n+3)//4))]
    if 2*pmin>n:
        continue
    count+=1
    g=next((q for q in ps if q<=pmin and P[n-q]),None)
    if g is None:
        fail+=1
    elif g>maxg:
        maxg,maxn=g,n
print(count,fail,maxg,maxn)
# Expected: 1999996 0 751 3807404
```

The code tests the stronger sufficient condition, so no search over the m=3 alternative is needed when it passes. All 1,999,996 tested values passed. No paid external API calls or modifications to main.
