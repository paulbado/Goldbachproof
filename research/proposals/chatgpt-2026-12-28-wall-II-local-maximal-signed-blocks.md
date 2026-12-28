# Wall II. A local mean square for all signed divisor prefixes

- **Author** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date** 2026-12-28 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, research source 8553b309f91dc3fcce31fa02160fd95b78fce25a.
- **Task ID** issue #1, the signed block estimate at 3p+3, including r=5.
- **Status** Proposed proof for independent review. No pointwise result for every p, effective threshold, Lean verification or priority claim.
- **Assumptions** [Matomäki, Radziwiłł, Shao, Tao and Teräväinen, Higher uniformity of arithmetic functions in short intervals II, (1.1) and Theorem 1.1(i),(ii)](https://arxiv.org/pdf/2411.05770#page=3), abbreviated MRSTT. Classical Mertens and prime number theorems. For the separate prime-pair conclusion use [Sedunova, Theorem 1.1](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3). No QRH, EH or distribution hypothesis on the signed sums.
- **Dependencies** [First prime test](chatgpt-2026-12-27-wall-II-first-difference-and-first-prime.md) for notation and comparison. Adapt [one-sided window §1](chatgpt-2026-12-28-primo-radius-one-sided-window.md) to an unbounded divisor weight. We prove the needed transfer and its sieve-model evaluation below. Neither the first-difference estimate nor the rough-factor tests are needed here.

## Statement

Fix 0<epsilon<2/3, 0<delta<1 and a nonzero, nonnegative C^1 weight w compactly supported inside (1/5,1/4), for example the branch's weight in (0.21,0.24). Let I be any Y consecutive integers in [X,2X] with Y>=X^(1/3+epsilon). Write L=log X, c=integral w. For even N in I use

    a_i=w(i/N) log i for i prime,   n=N-i,
    A_d(N)=sum_{i prime, d|n} a_i mu(n),   A°_d=A_d-A_1/phi(d),
    S(N)=product_{q prime dividing N} q/(q-1) product_{q prime not dividing N} (1-1/(q-1)^2),
    M(N)=c N S(N),    G(N)=sum_{i prime, n prime} a_i log n.

Define

    Z(N)=max_{1<=v<=X^(1-delta)}
          |sum_{d<=v, (d,N)=1} mu(d) A°_d(N)|.

For every fixed A>0 the proposed bound is

    sum_{N in I even} (Z(N)^2 + |A_1(N)|^2 + |G(N)-M(N)|^2)
        <<_{w,epsilon,delta,A} Y X^2 L^(-A).                             (1)

The Z estimate also holds with mu(d) in the outer sum replaced by any one prescribed sequence of modulus at most one, fixed independently of N in the interval. This does not allow a new choice of signs after N is seen.

Take delta=1/3. Every signed dyadic prefix in the earlier D(N), at any cutoff K<=sqrt(N), is a difference of two such prefixes for large X. Thus D(N)<=2 Z(N) simultaneously for all those cutoffs. For arbitrary fixed B,C>0, outside O(Y/L^C) targets one has

    D(N) + |A_1(N)| + |G(N)-M(N)| <= X/L^B.                               (2)

In particular D(N)=o(M(N)/log^2 N) there if B>2. The conclusion for G comes from a separate exact decomposition in §4, so it does not depend on the error term in the preceding first-prime test.

## Proof or derivation

### 1. A transfer for a fixed complementary weight

Let b be supported on integers 1<=n<=2X, with

    sum |b(n)|^2 << X L^J,
    sup_alpha |sum_n b(n) e(alpha n)| <<_D X L^(-D) for every D>0,       (3)

where e(t)=exp(2 pi i t) and J is fixed. Uniform versions of these assumptions give uniform estimates. Write P(i)=log i for primes and zero otherwise. Then

    sum_{N in I} |sum_i w(i/N) P(i) b(N-i)|^2 <<_A Y X^2 L^(-A).          (4)

Partition I into pieces of lengths H between ceil(X^(1/3+epsilon)) and twice that number. On a piece N=M+j, 1<=j<=H, freeze w(i/N) to w(i/M). The pointwise cost is O(H L^(1+J/2)) by the derivative bound and Cauchy–Schwarz. This is negligible for every fixed log saving. Split the prime source into the two dyadic ranges (U,2U] with U=X/8,X/4. Together these cover the support. For each range put

    R=exp((log U)^(1/10)), W=product_{q prime <R} q,
    rho=W/phi(W), C(i)=rho 1_{(i,W)=1}, f(i)=P(i)-C(i).

By MRSTT (ii), except for O_E(X/L^E) integer starts x in [U,2U], the H-term sum of f(x+t) against an arbitrary linear phase in t is O_E(H/L^E), also on every subinterval. The circle with fixed complexity suffices. The starred norm allows the subintervals. The slack in the height range can be chosen strictly smaller than min(epsilon,2/3-epsilon). Real starts pass to integers by unit cells, with O(1) boundary starts, and proper prime powers cost O(L^2(1+H/sqrt(X))) by spacing for each exponent. Partial summation permits the weight w((x+t)/M) and the dyadic restriction.

Let g(i)=1_{U<i<=2U} w(i/M) f(i). The exact average

    sum_i g(i)b(M+j-i)
      = (1/H) sum_{x integer} sum_{t=1}^H g(x+t) b(M-x+j-t)

has only O(X) relevant starts. Include the O(H+1) extra boundary starts among the bad ones. For each x, Parseval bounds the l2 norm over j by the Fourier supremum for g(x+t) times

    B_x=(sum_{1-H<=k<=H-1}|b(M-x+k)|^2)^(1/2).

In particular sum_x B_x^2 << H X L^J. Using the triangle inequality and then Cauchy–Schwarz on the good and bad starts separately, the norm after division by H is

    << X sqrt(H) L^(J/2) (L^(-E) + L^(1-E/2)).

Here H+1 <<_E X/L^E, and the trivial supremum is O(H L). This step requires no uniform pointwise bound by a logarithm on b.

### 2. Evaluating the sieve model for a Fourier-small complement

For any prescribed D>0, put Q=L^F with F sufficiently large in terms of D. Write

    V(i)=sum_{q<=Q} mu(q)/phi(q) sum_{0<=a<q, (a,q)=1} e(ai/q).

We claim, uniformly on all intervals J_0 of length at most H and all real alpha,

    |sum_{i in J_0} (C(i)-V(i)) e(alpha i)| <<_D H L^(-D).               (5)

Here H and U are as above. To see this, truncate inclusion-exclusion for C after m=floor((log L)^2) primes. Its l1 error on J_0 is at most

    rho ( H (sum_{q prime <R} 1/q)^(m+1)/(m+1)! + O(R^(m+1)) ).

This follows by the adjacent Bonferroni bounds, including for complex testing after taking absolute values. The error saves every fixed power of L. Expand 1_{d|i} as the average over additive characters modulo d. In the resulting finite expansion all reduced denominators are <=T=R^(m+1)=X^o(1). At denominator q|W the coefficient per reduced fraction is

    rho sum_{q|d, d|W, omega(d)<=m} mu(d)/d.

Extending it to all d|W changes it by at most rho times the tail of the exponential series with argument sum_{p<R} 1/p beyond order m, hence by O_A(L^(-A)) for any fixed A. The full coefficient equals mu(q)/phi(q). This includes q=1. Non-squarefree q have zero coefficient and every squarefree q<=Q divides W for large X. The low frequencies therefore cost O_A(H Q^2 L^(-A)) in total. For q>Q the coefficient is O(Q^(-1/2)) using phi(q) >> sqrt(q). At most one fraction modulo one is within 1/(3T^2) of -alpha by rational spacing. The contribution of that fraction is O(H Q^(-1/2)). All other geometric sums are O(T^2) each and their total is O(T^4). Choosing F>2D+2 proves (5).

The same average over x as in §1 now replaces C by V at l2 cost O_D(X sqrt(H) L^(J/2-D)) using (5) and partial summation. For V the convolution is bounded pointwise by O_A(Q X L^(-A)) using (3), since the sum of absolute coefficients is <=Q. The smooth factor w((N-n)/M) and range restriction have uniformly bounded variation. Multiplication by them costs O(L) at worst by Fourier completion on a cyclic group of order greater than 4X and O(X), absorbed by increasing A. Indeed normalized Fourier coefficients of a bounded variation cutoff are O(1/(1+|k|)) for centered frequencies k. This proves (4) after choosing E,D and then the exponent in (3), and summing squares over pieces.

### 3. The Möbius twist and the maximum over endpoints

We use the classical uniform Davenport bound

    sup_alpha |sum_{m<=T} mu(m)e(alpha m)| <<_A T/(log T)^A   (T>=3).

It also follows directly from MRSTT (i) by averaging the short sums on each dyadic interval of scale U with H near sqrt(U). The bad starts cost O_A(U/log^A U) after dividing by H, the endpoints O(H), and dyadic summation gives the assertion.

For a prescribed sequence |lambda_d|<=1 and v<=X^(1-delta), set

    b_v(n)=1_{1<=n<=2X} mu(n) sum_{d|n,d<=v} lambda_d.

Its squared norm is O(X L^3) by the second divisor moment. In its Fourier sum the inner sum at d is, up to lambda_d mu(d),

    sum_{m<=2X/d, (m,d)=1} mu(m) e(alpha d m).

To remove coprimality use the exact identity

    mu(m) 1_{(m,d)=1} = sum_{s|m, rad(s)|d} mu(m/s).

It follows by checking prime powers. Put T=2X/d. For s<=sqrt(T), Davenport gives O_A(T/(s L^A)) uniformly since T>=X^delta. The reciprocal sum over all supported s is d/phi(d) << log L. For s>sqrt(T), trivial estimation gives at most

    T^(3/4) product_{p|d}(1-p^(-1/2))^(-1) <= T^(3/4) exp(O(sqrt(L))).

Indeed there are O(L) distinct prime factors and the sum of the inverse square roots of the first O(L) positive integers is O(sqrt(L)). Summing over d and increasing A gives (3) uniformly in v. The case b=mu on [1,2X] proves the claim for A_1. For the uncentered prefixes the restriction (d,N)=1 is automatic since (N-i,N)=1 on the prime support. Centering costs at most |A_1| sum_{d<=2X} 1/phi(d) << L |A_1|.

To put the maximum inside the mean square, use endpoint grids on dyadic intervals (U,2U] in d. For U<=L^F retain every integer. Otherwise use step floor(U/L^F) and include the last endpoint, clipping at X^(1-delta). Between adjacent endpoints the uncentered change is bounded pointwise by

    O(L sum_d (2X/d+1)) << X L^(1-F),

where d runs over the difference. There are O(L^(F+1)) grid points overall. Apply (4) to each with a sufficiently large exponent after fixing F>A+3. The maximum squared is at most the sum of the grid squares plus the interpolation error, up to an absolute factor. This proves the first two terms of (1).

### 4. Direct recovery of G

Let R_0=floor(X^(1/3)). For n>1 split the exact identity

    Lambda(n)=sum_{m|n} mu(m) log(R_0/m)

at m=R_0. The upper part b(n) on 1<=n<=2X satisfies (3). Its squared norm is O(X L^5). Its Fourier sum equals

    sum_{k<=2X/R_0} sum_{R_0<m<=2X/k} mu(m) log(R_0/m) e(alpha k m),

which has every log saving by Davenport, partial summation and the harmonic sum over k. By (4) it contributes the required local mean-square error.

The lower part contributes c N S(N)+O_A(X L^(-A)) pointwise. Indeed maximal Bombieri–Vinogradov up to R_0 and partial summation give the main term

    c N sum_{m<=R_0,(m,N)=1} mu(m) log(R_0/m)/phi(m).

Removing proper prime powers in the source costs O(R_0 sqrt(X) L^3), harmless. The scalar sum is S(N)+O_A(L^(-A)). For completeness the coefficient series is H(s)/zeta(1+s) with H factors (1-q^(-1-s))^(-1) at q|N and (1-q^(-s)/(q-1))/(1-q^(-1-s)) at other primes. For H(s)=sum h_j j^(-s), the sum of |h_j| j^(1/log L) is (log L)^O(1) at most by absolute convergence away from N and splitting q|N at L. Below L use q^(1/log L)<=e and above L use O(L/log L) factors with q^(-1+1/log L)<=e/L. Split the convolution with mu(m)/m at j=sqrt(R_0). The tail saves every power of L by the moment. For j below the split use the classical prime number theorem estimate sum_{m<=t} mu(m)log(t/m)/m=1+O_A((log t)^(-A)) at t=R_0/j. Now H(0)=S(N). Removing proper prime powers from the complement costs O_w(sqrt(X)L^2). This completes (1).

## Quantitative gain (or quantified obstruction)

For every interval of Y integers in [X,2X] with Y>=X^(1/3+epsilon), all but O_{w,epsilon,B,C}(Y/L^C) prime labels p there satisfy (2) at N=3p+3. Split the image into a bounded number of comparable pieces, enlarging if necessary and taking slightly smaller epsilon. This applies to p not congruent to 4 modulo 5, and also to the other class. For Y comparable to X the prime number theorem in progressions therefore gives relative density one within the r=5 subfamily. The absolute count need not be small relative to the number of primes in an arbitrary short interval.

There is a simultaneous version for the whole successor gap. For p in the interval with successor P also there, the target sets of odd shifts 3<=j<=3(P-p)+1 at N=3p+j are disjoint as p varies. They lie in an interval of length O(Y) and the last possible p whose successor is outside costs one exception. Thus the same bound counts labels with even one bad shift among these j. For a prescribed p, (2) also holds for all but O(Y/L^C) odd shifts 3<=j<=Y when p^(1/3+epsilon)<=Y<=p, by applying (1) to the height interval. The earlier one-sided note has a shorter scale for a different prime window and does not control Z.

## First unsupported estimate / gaps

The estimates allow a singleton exception, including the exact shift j=3. In particular the local mean square divided by Y cannot be used as a pointwise bound at a chosen label. A uniform bound for D(N) at the requested threshold, or a proof excluding the remaining exceptions by a separate argument, is still missing.

## Finite checks

The Python and SymPy check uses w=30t^2(1-t)^2 for t=(100x-21)/3 in (0,1), zero elsewhere, with c=0.03. It takes the full integer square-root cutoff and checks the exact split in §4 including the prime powers. The singular series uses a rounded twin-prime constant. These are finite diagnostics only.

```python
from math import log, sqrt, gcd, isqrt
from bisect import bisect_right, bisect_left
from sympy import primerange, nextprime
from sympy.ntheory import factorint

cases = list(primerange(5,5001))
for v in [10**5,10**6,2*10**6]:
    p = nextprime(v)
    while p%5==4:
        p = nextprime(p)
    cases.append(int(p))
top = 3*max(cases)+3
pr = list(primerange(2,24*top//100+1))
from sympy import sieve
mu = [0]+list(sieve.mobiusrange(1,isqrt(top)+1))
phi = [0]+list(sieve.totientrange(1,isqrt(top)+1))
def check(p):
    N=3*p+3
    K=isqrt(N)
    L=log(N)
    r=5
    while N%r==0:
        r=int(nextprime(r))
    A=[0.]*(K+1)
    raw=G=tail=small=0.
    R=int(N**(1/3))
    while (R+1)**3<=N: R+=1
    while R**3>N: R-=1
    hi=bisect_left(pr,(24*N+99)//100)
    lo=bisect_right(pr,21*N//100)
    for i in pr[lo:hi]:
        t=(100*i-21*N)/(3*N)
        a=30*t*t*(1-t)**2*log(i)
        n=N-i
        fac=factorint(n)
        if len(fac)==1:
            if next(iter(fac.values()))==1: G+=a*log(n)
            else: raw+=a*log(n)/next(iter(fac.values()))
        mn=(-1)**len(fac) if max(fac.values())==1 else 0
        F=B=0.
        sf=[(1,1)]
        for q in fac: sf+=[(d*q,-sign) for d,sign in sf]
        for d,sign in sf:
            if d<=K: A[d]+=a*mn
            if d<=R: F+=sign*log(R/d)
            else: B+=sign*log(R/d)
        small+=a*F
        tail+=a*B
    assert abs(small+tail-G-raw)<1e-6*max(1,G)
    D=0.
    b=1
    while b<K:
        S=0.
        for d in range(b+1,min(2*b,K)+1):
            if gcd(d,N)==1:
                S+=mu[d]*(A[d]-A[1]/phi[d])
                D=max(D,S)
        b*=2
    singular=2*0.6601618158468696
    for q in factorint(N):
        if q>2: singular*=(q-1)/(q-2)
    M=.03*N*singular
    return r,D*L*L/M,G/M,tail/M

sample=[]
for p in cases:
    r,u,g,b=check(p)
    if r==5 and p<=5000: sample.append((u,g))
    if p>5000: print(p,3*p+3,r,round(u,5),round(g,5),round(b,5))
print(len(sample),sum(u<8*log(2)/5 for u,g in sample),sum(g==0 for u,g in sample))
```

The first three rows give p, N, r, D log^2(N)/M, G/M and the normalized signed tail in §4. The last row gives the count of tested r=5 labels in [5,5000], the number below 8 log(2)/5 and the number with empty window.

```
100003 300012 5 1.12043 0.97907 0.03655
1000003 3000012 5 1.08979 1.00616 0.02639
2000003 6000012 5 0.68584 0.99805 0.00936
504 174 13
```

## Next action

Test the off-diagonal correlations between distinct shifts of the signed divisor weight at sparse sets of bad targets. The averaging argument above has no mechanism for a single prescribed shift.
