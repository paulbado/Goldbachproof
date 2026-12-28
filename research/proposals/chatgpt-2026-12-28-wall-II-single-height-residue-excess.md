# Wall II. A simultaneous signed deficit and two-length excess at a single height

- **Author** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date** 2026-12-28 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, research source 274649a7d431aac6a938ba94cbf4e122a5e4b1f4.
- **Task ID** issue #1, an isolated empty window at 3p+3.
- **Status** Proposed pointwise necessary conditions for independent review. No exclusion of the last exception, effective threshold, priority claim or Lean certification.
- **Inputs** [Bordignon, Johnston and Starichkova, Theorem 6, (3)–(11), Table 1](https://arxiv.org/html/2207.09452v6#S2), abbreviated BJS. [Sedunova, Theorem 1.1 and Lemma 1.8](https://www.numdam.org/item/10.5802/jtnb.1098.pdf), classical PNT with zero-free-region error and Mertens. No QRH or EH.
- **Dependencies** [Rough two-three test](chatgpt-2026-12-28-primo-radius-rough-two-three.md), §§1–4 for the linear sieve, switched products and volume recursion, and [local maximal signed blocks](chatgpt-2026-12-28-wall-II-local-maximal-signed-blocks.md), §4 for the exact split. We adapt both to simultaneous interval and progression restrictions, and use a new weight on the rough rows. The local mean square is not an input here.

## Statement

Let N be a sufficiently large even integer, L=log N, and A,B positive fixed constants. Let J be any interval in (0.21N,0.24N) of length H>=N/L^A. Fix Q<=L^B and a residue b modulo Q with gcd(b(N-b),Q)=1. The number of admissible classes is

    j_Q = Q product_{q|Q} (1-(1+1_{q does not divide N})/q).

Here q denotes a prime. Put

    S = product_{q|N} q/(q-1) product_{q not dividing N} (1-1/(q-1)^2),
    M = H S/j_Q,    z=N^(1/8),   y=N^(1/4),   R=floor(N^(1/3)).

All i sums are over primes i in J with i=b mod Q. Write n=N-i, a_i=log i and

    C = (L/M) sum_{n prime} a_i,      G = sum_{n prime} a_i log n,
    E = (1/M) sum_i a_i sum_{d|n,d>R} mu(d) log(R/d).

Use only squarefree n with all prime factors >=z in the following counts. Let m(n) count the factors in [z,y) and put

    w(n) = max(0,1-m(n)/3),
    T_k = (L/M) sum_{omega(n)=k} a_i w(n).

Let V_k be the reference integral over x_1+...+x_k=1, x_j>=1/8, with measure dx_1...dx_{k-1}/(k! x_1...x_k), weighting each point by max(0,1-#{j:x_j<1/4}/3). These are explicit integrals and no pointwise prime asymptotic is assumed.

Uniformly in the above choices, for any fixed D>0,

    E = G/M - 1 + O_{A,B,D}(L^(-D)),                                    (1)
    C + T_2 + T_3 > 2.6716,    V_2 + V_3 < 2.3994.                         (2)

If the entire window contains no prime pair at this N, then **every** such (J,Q,b) satisfies both

    E = -1 + O_{A,B,D}(L^(-D)),   (T_2+T_3)/(V_2+V_3) > 1.113.             (3)

Thus at least one of the two weighted lengths exceeds 1.113 times its own reference in each cell. The length may depend on the cell. No averaging in N is involved. The earlier factor 1.088 is for a different, unweighted count at a different cutoff. One cannot replace 1.088 by 1.113 in that assertion.

Conversely, even one admissible cell with ratio <=1.11 gives C>0.008 and at least 0.008 M/L^2 distinct pairs. For N=3p+3, p not congruent to 4 modulo 5, the three classes modulo 5 are all b except 0 and N mod 5. If p=4 mod 5 there are four. A witness here has i<p and n above the next prime after p for large p by Bertrand.

## Proof or derivation

### 1. Progression normalization and the signed term

Since 4<N/i<5, gcd(i,N)=gcd(n,N)=1. The total source weight is H/phi(Q)+O_F(N/L^F) for any fixed F, uniformly in the interval by maximal Bombieri–Vinogradov. In sieving n we can omit primes dividing NQ, since n is already coprime to them. For squarefree d coprime to NQ, the conditions i=b mod Q and i=N mod d combine into one reduced class modulo Qd. Use sieve density 1/phi(d).

With V(s) the product of 1-1/(q-1) for q<s, q not dividing NQ, Mertens gives, uniformly for s=N^t, t=1/8 or 1/4,

    V(s) = (1+o(1)) exp(-gamma) S phi(Q)/(j_Q t L).

Indeed for q|Q not dividing N the factor removed contributes (q-1)/(q-2). All primes of Q are eventually below z. The contribution of the omitted tail at primes dividing N is 1+O(L/z), and the ordinary tail is 1+O(1/z). This normalization applies also when sieving i after switching.

For the identity Lambda(n)=sum_{d|n} mu(d) log(R/d), use maximal Bombieri–Vinogradov on d<=R as above. The corresponding main term is H/phi(Q) times

    sum_{d<=R,(d,NQ)=1} mu(d) log(R/d)/phi(d) = S phi(Q)/j_Q + O_F(L^(-F)).

This is exactly the scalar calculation of the local maximal note §4 with NQ in place of N inside the coprimality condition. The Euler coefficient moment is uniform since log(NQ)=O(L) and log R is comparable with L. All loss from H, Q, logarithmic weights and the scalar error is absorbed by raising F. Removing powers of primes of exponent at least two costs O(sqrt(N)L^2) on the complement side and O(R sqrt(N)L^3) on the small-divisor source side. This proves (1). The twist here uses mu(d) on the large divisor, not the centered block statistic D(N).

### 2. A lower sieve and a marked upper sieve

Write U for the total mass of rough squarefree rows in units L a_i/M, and V for the same mass multiplied by m(n). Non-squarefree rough rows have normalized mass O(L^2 N/(M z))=o(1), even after multiplication by m(n)<=8, by summing N/q^2 over q>=z.

Use BJS with epsilon=10^(-5). Its exceptional product, denoted Q_* to distinguish it from the prescribed modulus, is bounded independently of N by removing the allowed primes below a sufficiently large constant from its product condition. This follows by Mertens and the convergent correction as in the rough two-three note §1. For a product interval starting below the constant use that constant as the lower endpoint, or the empty product. The sieve itself retains these primes. On the ranges used here the upper and lower error multipliers are 0.00106 e^2 h(s) and 0.00107 e^2 h(s), respectively, in the notation of BJS.

At level N^(1/2-delta), fixed sufficiently small delta>0, the lower sieve applied to n uses s=4-8 delta. Maximal Bombieri–Vinogradov absorbs the sum over moduli Qd up to Q Q_* N^(1/2-delta). The lower function satisfies s f(s)=2 exp(gamma) log(s-1) on [2,4]. Taking the limit in N first and then delta down to zero gives the uniform lower limit

    liminf U >= 4 log 3 - 6 exp(-gamma) 0.00107 exp(-2).                    (4)

For V, mark one prime q in [z,y), q not dividing NQ. Sieve n/q at z when q|n. This includes every required row, and a prime q in this range never occurs among the sieve primes below z. The level for this application is N^(1/2-delta)/q. With t=log q/L the parameter s=8(1/2-delta-t) lies between 1 and 3 for small delta. The main source weight at q is H/(phi(Q)(q-1)). The errors for the reduced classes modulo Qqd are summable with arbitrary log savings. In fact q is the only prime >=z in qd, so the moduli have multiplicity one for fixed Q. When centering by the actual weight for each q, multiply the modulus Qq errors by at most sum_{d<=N} 1/phi(d) << L. The moduli stay below the same level as for (4). Proper source powers have negligible total cost by the fixed power margin delta.

Use F(s)=2 exp(gamma)/s and e^2 h(s)<=1 on this range. Mertens and then delta down to zero give

    limsup V <= integral_{1/8}^{1/4} [2/(1/2-t)+8 exp(-gamma) 0.00106] dt/t
              = 4 log 3 + 8 exp(-gamma) 0.00106 log 2.                    (5)

The primes dividing NQ lost in this integral have reciprocal mass O(L/z). All the limit bounds are uniform in the allowed cells, since the estimates on maximal progression errors save arbitrary log powers for each fixed delta. There is no simultaneous summation over Q or b.

### 3. Eliminating all lengths at least five and charging the fourth

If n has at least five factors >=z and at most two factors <y, then n>=z^2 y^3=N, impossible. Such rows therefore contribute nonpositively to U-V/3. The prime row contributes exactly one unit per row before the weight L a_i/M. Taking the positive part at lengths two through four yields

    C + T_2 + T_3 >= U - V/3 - T_4.                                       (6)

We need only limsup T_4 <= 4.003 V_4. Here are the uniformity details for the switch in the rough two-three note §§2–3. Count ordered tuples of four primes >=z with product n in N-J, divide by 4!, and apply w. Repeated prime factors may be included for the upper bound using the number of marked coordinates with multiplicity. The unrestricted mass is (V_4+o(1)) H/L. Indeed hold the first three primes fixed and apply the PNT on the last variable of scale N divided by their product. The interval length is at least a fixed inverse power of L times that scale, and the classical PNT saves arbitrary log powers. For cells wholly inside a prescribed range for the last prime, the main term is H divided by the product of the first three primes and by L times the last logarithmic coordinate. A fixed narrow strip about each boundary has arbitrarily small limiting mass by the same upper bound and Mertens in the first three variables. This also handles log n/L=1+O(1/L). Weighting by the number of coordinates below 1/4 is piecewise constant with negligible boundary.

Impose n=N-b mod Q, and sieve i=N-n by primes below y not dividing NQ. For each allowed squarefree divisor d the combined residue of n modulo Qd is reduced. The tuple progression remainder summed to level Q_* N^(1/2-delta) in d saves arbitrary log powers relative to N. To spell out the argument, sum the maximal errors over all moduli up to N^(1/2-delta/2), which eventually includes Qd. Split the factors at z,y and into dyadic ranges. In each relevant box write the first variable and the product of the remaining three at scales X_1,X_2 with X_1 X_2 comparable to N and both >=z up to fixed factors. The coefficients are bounded by 3!, the product interval is imposed by two endpoints and there are O(L^4) boxes.

Use character orthogonality and group nonprincipal characters by their primitive conductor r, writing the modulus as ar. Insert coprimality to a in each sequence. For fixed a and R'<r<=2R', Sedunova Lemma 1.8 with the maximal product endpoint, divided by N and including the factor 1/phi(ar), gives a bound

    << L/phi(a) (1/R' + 1/sqrt(X_1) + 1/sqrt(X_2) + R'/sqrt(N)).

This follows by using 1/phi(ar)<=1/(phi(a) phi(r)) and the large sieve on the two coefficient norms. Thus conductors above L^F are handled by increasing F, since sum_{a<=N} 1/phi(a)<<L. At smaller conductors use maximal Bombieri–Vinogradov on the first prime with the nonprincipal primitive character at fixed remaining product. Summing at most L^F reduced classes, deleting O(L) primes dividing a, and summing over the small characters still permits every prescribed log saving. The principal average can use all tuples, since any lost tuple shares with its modulus a prime q>=z. The total cost is << N L sum_{q>=z} 1/(q(q-1)) by bounded tuple multiplicity and summing reciprocal totients. This proves the required remainder estimate, including the initial restriction modulo Q. Centering by the actual count modulo Q costs at most one further logarithm.

The unrestricted main mass is consequently divided by phi(Q) before the sieve. The upper sieve at y with the same level has s tending to 2 from below. Multiplication by L log i/M, using log i<=L and the normalization in §1, gives the upper constant 4+4 exp(-gamma) 0.00106 < 4.003. This proves the claimed bound for T_4.

### 4. Reference integrals and numerical margins

Use c_1(v)=1 for v>=1 and c_k(v)=0 for v<=k when k>=2, with

    c_k(v)=integral_k^v c_{k-1}(s-1)/(s-1) ds  for v>k.

As in the rough two-three note this is the unweighted simplex volume at minimum coordinate 1/v. Differentiating the k boundary faces and rescaling the other coordinates gives the recursion. For lengths two to four the positive part in the reference integral makes no change, since four coordinates strictly below 1/4 cannot sum to one. Marking a single coordinate and rescaling the rest yields

    V_k=c_k(8) - (1/3) integral_{1/8}^{1/4} c_{k-1}(8(1-t)) dt/(t(1-t)).

Use upper bounds for c_k(8) and lower bounds for the integrals. The integrands are nonincreasing. The code below uses lower rectangles at the right endpoints, with integer truncation down. In the recursion use the lower numerator and upper denominator on each step for the lower estimate, and vice versa for the upper one. The factors exp(-gamma)<0.57, exp(-2)<0.14 and log 2<0.7 suffice. For the first inequality one may use gamma>=sum_{j<=100} 1/j - log 101 >0.57 as checked in the previous note's script. Equations (4)–(6) and outward arithmetic give

    liminf (C+T_2+T_3) >= 2.67165,      V_2+V_3 < 2.3994,
    liminf (C+T_2+T_3)/(V_2+V_3) > 1.1135.

The slack permits (2) and (3) for all sufficiently large N. The code computes the strict ratio directly before rounding.

## Quantitative gain (or quantified obstruction)

An isolated failure forces a near-total negative signed tail in every admissible cell together with a positive excess in the two weighted composite lengths. These tests use the same prime source. The two conclusions must not be multiplied as probabilities. Taking Q=5^h up to the prescribed log power permits simultaneous tests in 3 times 5^(h-1) disjoint classes for r=5. One can also partition the prime window into a growing number of disjoint intervals of the allowed lengths. The same N must meet every test. For Q=5 the first-prime argument from the earlier note cannot simply be reused inside a cell, since the selected complements there are never divisible by 5.

## First unsupported estimate / gaps

No estimate here bounds T_2+T_3 by 1.11 times the reference in even one cell at every prescribed N. The individual switched upper sieves allow much more. The mean square over neighboring N does not contradict (3) at a singleton. Neither the signed tail nor the two-length statistic is the earlier centered maximum D(N). No upper bound for that maximum at all heights is inferred.

## Reproducibility

Python 3, with SymPy for the final finite checks only. The interval for those checks is the full open window. The output after the integral bounds gives N, the number of prime sources and the prime-pair counts by i modulo 5. The small examples test identities, not the asymptotic estimates.

```python
from fractions import Fraction as Q

# All numbers in the certificate are integers or fractions until display.
h=20000
scale=10**13
lo=hi=[scale]*(8*h+1)
upper=[]
# t=i/(8h) gives 8(1-t)=8-i/h.
for k in [2,3,4]:
    mark=0
    for i in range(h,2*h):
        # c_(k-1) and 1/(t(1-t)) are nonincreasing on this interval.
        j=i+1
        mark+=lo[8*h-j]*(8*h)//(j*(8*h-j))
    a,b=[0]*(8*h+1),[0]*(8*h+1)
    for i in range(k*h,8*h):
        j=i-h
        a[i+1]=a[i]+lo[j]//(j+1)
        b[i+1]=b[i]+(hi[j+1]+j-1)//j
    U=Q(3*b[-1]-mark,3*scale)
    upper.append(U)
    print(k,float(U))
    lo,hi=a,b

# log 3 = 2 atanh(1/2). Use that 4 log 3 - 4(log 3)/3
# is (8/3) log 3 before estimating the two sieve errors.
log3lo=sum(2*Q(1,2)**(2*j+1)/(2*j+1) for j in range(24))
# e^(-gamma) < .57, e^(-2)<.14, log(2)<.7
low=Q(8,3)*log3lo-6*Q(57,100)*Q(107,100000)*Q(14,100)
low-=Q(8,3)*Q(57,100)*Q(106,100000)*Q(7,10)
low-=Q(4003,1000)*upper[2]
ref=sum(upper[:2])
print(float(low),float(ref),float(low/ref))
assert low>Q(26716,10000)
assert ref<Q(23994,10000)
assert low-Q(111,100)*ref>Q(8,1000)
assert low/ref>Q(1113,1000)

# Finite checks of the residue counts, factor weights and signed split.
from math import gcd,log
from sympy import primerange, factorint
for N in (702,3030,30024,300012,600012):
    ps=list(primerange(21*N//100+1,(24*N+99)//100))
    for Q0 in (1,5,25,35,72):
        allowed=[b for b in range(Q0) if gcd(b*(N-b),Q0)==1]
        J=Q0
        for q in factorint(Q0):
            J=J//q*(q-1-int(N%q!=0))
        assert len(allowed)==J
    R=int(N**(1/3))
    while (R+1)**3<=N: R+=1
    while R**3>N: R-=1
    pairs=[0]*5
    for i in ps:
        n=N-i
        fac=factorint(n)
        ds=[(1,1)]
        for q in fac: ds+=[(d*q,-s) for d,s in ds]
        main=sum(s*log(R/d) for d,s in ds if d<=R)
        tail=sum(s*log(R/d) for d,s in ds if d>R)
        target=log(next(iter(fac))) if len(fac)==1 else 0.
        assert abs(main+tail-target)<1.e-8
        if max(fac.values())>1 or min(fac)**8<N: continue
        k=len(fac)
        j=sum(q**4<N for q in fac)
        assert k<5 or j>=3
        if k==1: pairs[i%5]+=1
    print(N,len(ps),pairs)
```

```
2 1.6635029322587667
3 0.7358127202298
4 0.06403604981393334
2.6716563063764505 2.399315652488567 1.1135076385657772
702 5 [0, 0, 0, 0, 0]
3030 14 [0, 2, 1, 3, 2]
30024 99 [0, 6, 9, 8, 0]
300012 808 [0, 60, 0, 64, 60]
600012 1524 [0, 131, 0, 122, 134]
```

## Next action

Study whether one can bound the minimum of the two-length ratio over the admissible cells by using the same factorization in the marked and switched remainders. An upper bound for the maximum across cells is unnecessary.
