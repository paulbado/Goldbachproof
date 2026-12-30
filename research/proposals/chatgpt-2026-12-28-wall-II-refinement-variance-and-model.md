# Wall II. A cell variance criterion and a parity model with flat ratios

- **Author** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date** 2026-12-28 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Research source dfeed46e8d056594d99543edf97f72ce951e6c08.
- **Task ID** issue #1, 3p+3, minimum over admissible classes.
- **Status** Proposed proof for independent review. No pointwise variance lower bound, effective starting height, Lean certification or counterexample for true primes.
- **References** [Single-height residue excess](chatgpt-2026-12-28-wall-II-single-height-residue-excess.md), here called SH, for notation, lower bound and switched distribution. [Bordignon, Johnston and Starichkova, Theorem 6](https://arxiv.org/html/2207.09452v6#S2) for the sieve functions. [One-sided window §4](chatgpt-2026-12-28-primo-radius-one-sided-window.md) for the all-residue Liouville mean-value estimate and the rounding method. The compensation below is adapted from [Wren Aquila, Theorem B(ii), §8](https://hexagonmath.org/pdf/2612.00985v2). The two-threshold idea is Aquila's. We evaluate the new two-length test, include simultaneous source progressions and use a two-range truncation. No QRH input.

## Statement

Retain the hypotheses of SH. Write L=log N, ell=log L, n=N-i, z=N^(1/8), y=N^(1/4). A cell consists of a subinterval J of (0.21N,0.24N) of length H>=N/L^A and a class i=b mod Q with Q<=L^B and gcd(b(N-b),Q)=1. Put M=H S(N)/j_Q where S is the Goldbach singular series and j_Q the number of admissible residues. On squarefree n with least prime factor >=z put m=#{q prime dividing n: q<y}, w=max(0,1-m/3). Use the SH statistics

    T_k = (L/M) sum_{i prime in cell, n as above with k prime factors} (log i) w,
    R_b = (T_2+T_3)/(V_2+V_3),     C = (L/M) sum_{i prime in cell, n prime} log i.

V_k is the corresponding weighted simplex volume in SH §4. The following statements hold for all sufficiently large even N with fixed A,B.

1. Uniformly in each cell, C+T_2+T_3 < 4.0754 and R_b < 1.699. If the whole window is empty, SH also gives R_b > 1.113.
2. At a fixed J,Q let u and v be the population mean and variance of the R_b over admissible b. An empty window forces

       v <= (1.699-u)(u-1.113) <= 0.085849.                                (1)

   In particular v>=0.0859 suffices for a prime pair. The first bound is more informative when u is known. No lower bound of that size is claimed.
3. For Q dividing Q' within the allowed range, every parent ratio is exactly the average of its children. The mean stays fixed, the minimum cannot increase, and the variance increases by the mean conditional variance. In particular 5,25,125 are nested tests. For N=3p+3 with 5 not dividing N they have 3,15,75 eligible classes.
4. For each N there is a nonnegative substitute for the prime source with no prime complement in the window, with all cell ratios simultaneously

       R_b = 2 V_2/(V_2+V_3) + o(1),    1.3866 < 2 V_2/(V_2+V_3) < 1.3868.   (2)

   It can use only weights 0 and log i, and obeys the ordinary source progression estimate and scalar cancellations in §3 below. This demonstrates an obstruction to deducing the desired minimum from these inputs. It does not identify the actual values of R_b for primes.

## Proof or derivation

### 1. A pointwise upper bound

Use U and V from SH §2, the total rough squarefree mass and the corresponding mass with one marked factor in [z,y). Reverse the two sieve directions used there. Put

    I = integral_1^2 log x/(1+x) dx.

At the limiting parameter 4 the upper linear sieve gives

    limsup U <= 4(1+I) + 6 exp(-gamma) 0.00106 exp(-2).

This follows by integrating (sF(s))'=f(s-1) from 3 to 4. At each marked prime q=N^t the limiting parameter is 4-8t. The lower sieve gives

    liminf V >= integral_{1/8}^{1/4} 2 log(3-8t) dt/[t(1/2-t)]
                - 8 exp(-gamma) 0.00107 log 2.

The distribution and normalization are exactly those of SH §§1–2. At a fixed level exponent 1/2-delta discard the final strip t>1/4-delta in the lower bound so s>=2. First take the limit in N and then let delta go to zero. Removing nonsquarefree rough products, also with marked multiplicity, costs o(1).

The integral equals 12 I. Indeed x=3-8t gives 4 times the sum of I and the integral of log x/(3-x) from 1 to 2. The latter equals 2 I since the derivative in a of the integral of log x/(1+a-x) from 1 to a is 2 log a/(1+a), by integration by parts. The two contributions involving I cancel in U-V/3.

The signed weight 1-m/3 agrees with the desired weight at lengths one through three. A negative charge at length four requires all four factors below y, a zero-volume boundary in the limiting simplex. It contributes o(1) by the switched upper sieve of SH §3 applied to arbitrarily small fixed neighborhoods of that boundary. At lengths five through seven, compensate the negative part by at most (k-3)/3 per row. There are no longer lengths since n<N. The switched bound 4.003 c_k(8) applies at each of these fixed lengths by the same proof, grouping the first prime against the remaining product with multiplicity at most (k-1)!. Thus

    limsup (C+T_2+T_3)
      <= 4 + 6 exp(-gamma) 0.00106 exp(-2) + (8/3) exp(-gamma) 0.00107 log 2
           + 4.003 sum_{k=5}^7 ((k-3)/3) c_k(8) < 4.0754.

The exact inequalities in the code include the division by a lower bound for V_2+V_3.

### 2. Conditional means and a test on their differences

Every prime divisor of Q' is <z for large N. Both i and the counted n are units at all these primes. Every parent has exactly j_{Q'}/j_Q admissible lifts by CRT, and each child's normalization M equals the parent's divided by this number. Hence the mean identity, including Q=1. The same statement holds at finite N if every prime dividing Q' is <z and i is larger than those primes. Expanding squares gives

    v(Q') - v(Q) = average over parents of average over children of (R_child-R_parent)^2.

This is an exact sum of nonnegative terms. In any sequence of refinements starting at Q=1, the accumulated sum equals the final variance. If a=min R_b, average (R_b-a)(1.699-R_b)>=0 to obtain

    a <= u - v/(1.699-u).

SH gives a>1.113 on an empty window. This proves (1) and also bounds the total squared increments available to any such window. An average alone cannot force a strict drop.

### 3. Construction testing the limitation of the method

We specify what the substitute preserves. Let W be the whole source window. For each N let B_i be its substitute weights inside W. For fixed 0<xi<1/2 and any fixed F>0 they satisfy

    sum_{d<=N^xi} max_{(a,d)=1} max_{I subset W}
      |sum_{i in I, i=a mod d} B_i - |I|/phi(d)| << N/L^F,                  (3)

where I ranges over intervals. For f=mu or lambda (Liouville) and every fixed B,F>0 they also satisfy

    max_{Q<=L^B, b admissible, I subset W}
      |sum_{i in I, i=b mod Q} B_i f(N-i)| << N/L^F.                       (4)

Here the source indices i in the model run over integers. They are not asserted to be primes. In addition, the signed tail E of SH equals -1+O_D(L^(-D)) on every cell for every fixed D. The construction depends on N.

Let Y=exp(L sqrt(log ell)/ell), P(t)=product of primes <=t, D(t)=phi(P(t))/P(t), and define

    e_0 = D(Y^3)/(D(Y)-D(Y^3)),    rho=1/D(Y),
    psi(n)=(1+e_0) 1_{gcd(n,P(Y^3))=1} - e_0 1_{gcd(n,P(Y))=1},
    B_i^* = rho 1_{gcd(i,P(Y))=1} (1+lambda(n) psi(n)).

By Mertens e_0 tends to 1/2. Thus 0<=B_i^*<=2 rho=o(L), and Y^3<z eventually. The weight vanishes for n prime, doubles the presieve for rough semiprimes and vanishes for rough triples.

**Truncation used in the calculations.** Small-prime conditions remove at most two classes per prime. Split at Y^(1/ell). In the lower and upper groups truncate inclusion-exclusion at even orders just above ell^(3/2) and ell/(log ell)^(3/4), respectively. Products including one further prime per group are N^o(1), by taking logarithms. Reciprocal sums in the two groups are respectively O(ell) and O(log ell). Hence each first omitted elementary symmetric sum, bounded by the corresponding reciprocal sum times two raised to order m and divided by m!, is O_F(L^(-F)) for every fixed F. To be explicit, the bound is (2 sum 1/q)^m / m!. The error for the product of two truncated indicators is bounded by the sum of the two first-omission counts and their product, since either even truncation exceeds its indicator by at most the first omitted term. The same absolute error applies to signed sums. For an external progression discard primes whose conditions are already fixed after checking for incompatibility. CRT counts give total rounding error N^o(1) per progression. This reasoning also applies directly to the independent local products.

**Ordinary source data.** For the unperturbed presieve in a reduced class mod d, the conditional density after normalization is the product of q/(q-1) over q|d, q<=Y. Its relative difference from d/phi(d) is O(L/Y). The preceding truncation gives (3) for this part. For the signed perturbation, intersect each retained term with the external class and reflect to n=N-i. This gives an interval in one possibly nonreduced progression of modulus k=lcm(d,s) with s the retained squarefree product. For any fixed k there are at most tau(k)^3 choices of d,s and local residue selections. The all-residue Liouville bound in the one-sided note §4 applies up to k<=N^nu for xi<nu<1/2. Its divisor weight tau^2 may be replaced by tau^3 by Cauchy–Schwarz with the unweighted bound and the trivial O(N/k) bound, using sum_{k<=N} tau(k)^6/k << L^64. The latter follows from tau^6<=tau_64 on prime powers. The truncation errors summed over d are O_F(N/L^F) after raising precision, since the main error per d is at most (N/d) times an arbitrarily small log power and the total floor cost is N^(xi+o(1)). This proves (3).

**Scalar cancellation.** The unperturbed presieve against f contributes O_F(N/L^F) in each admissible polylogarithmic progression by the same truncation and all-residue estimates for mu and lambda. The mu version follows from the reduced estimate of the one-sided note §4 by writing n=gm with g=gcd(n,k) fixed in a class mod k. For squarefree g insert 1_{(m,g)=1} using the convolution with integers supported on primes dividing g, as in the local maximal note §3. Alternatively, here it suffices to observe that for every retained term all the congruences on n away from Q are n=N mod s. Dividing out the forced zero residues at primes of s dividing N leaves the coprimality correction just described. For clarity, for k<=N^o(1) group by g|k, then sum the correcting variables h supported on g. A nonempty class requires (h,k/g)=1. For h<=N^(1/4) use reduced maximal Möbius distribution at scale N/(gh) and sum 1/h<=g/phi(g), then sum 1/g. Larger h cost O(N^(7/8+o(1))) per k by the reciprocal tail bound with exponent 1/2. Fixed powers of tau(k) are absorbed by Cauchy–Schwarz as above.

For the perturbation, lambda(n)f(n) is 1 or mu(n)^2. On n free of primes <=Y, removing square factors costs O(rho N/Y). For Z=Y or Y^3 the unsigned conditional mass is

    rho sum_{i in I, i=b mod Q} 1_{(i,P(Y))=1} 1_{(n,P(Z))=1}
        = |I| S(N) D(Z)/j_Q + O_F(N/L^F).

At primes <=Y this follows by counting the one or two forbidden residues and dividing by the presieve density. At Y<q<=Z only zero for n is excluded. The singular-series tail is 1+O(L/Y). The two main terms cancel by the definition of e_0, proving (4).

**A bound on signed dyads.** More precisely, for squarefree k<=N^theta with (k,N)=1 and fixed theta<1 put

    A_f(k,I)=sum_{i in I,k|n} B_i^* f(n).

Then uniformly for either sign function and every fixed F,

    A_f(k,I) = -e_0 S(N) D(Y) (|I|/k) 1_{Y<P^-(k)<=Y^3}
               + O_F((N/k)L^(-F)),                                        (5)

where P^-(1)=infinity. Indeed write n=km. For the baseline, the presieve on i gives either automatic exclusions already satisfied at primes dividing k or at most one forbidden residue per prime on m. For lambda remove k by complete multiplicativity. For mu insert mu(k) and coprimality of m to k by the same convolution as above. More explicitly the correcting variable h is supported on k, hence invertible at every active presieve prime. With X=N/k and h<=X^(1/4) use the all-residue estimate at X/h for the retained moduli N^o(1), paying sum 1/h<=k/phi(k). The tail of the convolution costs O(X^(7/8) exp(O(sqrt(L)))) by summing h^(-1/2) over integers supported on k. This is negligible since X>=N^(1-theta). The same proof of the all-residue mu bound just given works at these scales. For the perturbation at cutoff Z the term vanishes if P^-(k)<=Z. Otherwise k is a unit at all active primes and the density calculation is unchanged with length |I|/k. To replace mu(km)^2 by 1 on that support, the extra loss from primes shared by k and m is O(rho X L/Y), again negligible. This proves (5).

On each dyad K<k<=2K within the range, the sum of maximal absolute signed errors, raw or centered by A_f(1,I)/phi(k), is therefore

    << S(N) N/(log Y)^2 = S(N) N ell^2/(L^2 log ell).                     (6)

Indeed a contributing dyad has 2K>Y, and the number of k there without a prime <=Y is O(K/log Y) by the elementary upper sieve at min(Y,K^(1/4)). This scale still exceeds the desired constant times S(N) N/L^2 by a diverging factor. Thus the construction does not refute the earlier sufficient bound on D.

**A matching obstruction on one block.** Take K the smallest power of two >=Y, so 2K<Y^2 eventually. In K<k<=2K the only k with P^-(k)>Y are primes. For these primes the main term in (5) is negative and the outer factor mu(k) is -1. All other squarefree k contribute only errors. For the full source window W and f=mu, (4) and (5) therefore give

    sum_{K<k<=2K,(k,N)=1} mu(k) [A_mu(k,W)-A_mu(1,W)/phi(k)]
       = (exp(-gamma) log(2)/2 + o(1)) S(N) |W|/(log Y)^2.               (7)

Indeed D(Y) is asymptotic to exp(-gamma)/log Y and the reciprocal sum of primes on the dyad is asymptotic to log(2)/log Y by the PNT. Omitting divisors of N costs O(L/Y). Thus even a positive signed prefix, without absolute values, attains the order in (6). This dyad lies below sqrt(N)/(log N)^B for every fixed B. The same calculation holds after rounding. On the true prime side, ruling out (7) in that particular block would distinguish this model but would not bound all the other blocks.

**Evaluating the new cell statistics.** Every rough n in the test has P^-(n)>Y^3 eventually. The weights on lengths two and three are respectively twice the presieve and zero. For the remaining semiprime sum apply the switched distribution proof of SH §3 with two factors, separating the ranges at y. The total unpresieved mass of products with the stated weight is (V_2+o(1)) H/L. Repeated factors cost O(sqrt(N)). Impose n=N-b mod Q and exclude i=N-n divisible by primes <=Y. Primes dividing Q are handled by the chosen cell. Those dividing N cannot divide i since the product is rough. For the other primes use the two-range truncation above, with local densities 1/(q-1) instead of 1/q. Each retained term uses a reduced residue modulo Qd<=N^o(1), of multiplicity one for fixed Q. The switched absolute remainder saves arbitrary powers of L, including at the first omitted levels. The total main multiplier including rho is

    (rho/phi(Q)) product_{q<=Y, q not dividing NQ}(1-1/(q-1))
       = (1+o(1)) S(N)/j_Q.

Consequently T_2=2V_2+o(1), T_3=0. To evaluate E, the proof of SH §1 applies with (3) at any fixed xi between 1/3 and 1/2. Moduli sharing a prime with Q cannot divide n in this cell. If d shares a prime with N, a contributing index i is divisible by a prime of N exceeding Y. In the small divisor sum d<=N^(1/3) their total weighted contribution is negligible by summing O(rho L(N/d+1)) over such d, using sum_{p|N,p>Y} 1/p << L/Y. There are no prime complements, and prime powers are negligible. Hence E=-1+O_D(L^(-D)).

**Rounding.** Independently keep log i with probability B_i^*/log i, otherwise zero. By the bounded-variable exponential inequality and a union bound, for each test in (3), (4), (5) the rounding error can be bounded simultaneously by O(L^3 sqrt(N/d+1)) where d is its progression modulus (k for (5)). The tests have only polynomially many choices, including interval endpoints, and each failure probability is exp(-Omega(L^4)). Summing dyadically or up to N^xi preserves all displayed error budgets. Apply the same argument with bounded composite weights for the two lengths in each cell. The signed tail follows again from (3) and the retained support. One may impose the concentration conditions for all moduli up to N and all intervals at once. This gives one choice per N for every fixed range of parameters. The construction does not require actual prime indices, primality outside the source interval, or a common choice across different N.

## Quantitative gain (or quantified obstruction)

For the true prime source the available bounds would force every ratio of an empty window inside (1.113,1.699), with the variance budget (1). In the substitute, the ratios at all fixed log-power refinements converge uniformly to the same interior point, the variance tends to zero and every allowed prime complement is absent. The substitute also passes (3)–(6). In particular the dyadic obstruction has an explicit shrinking relative exponent range for the least prime divisor of k in (5). These are properties of the substitute, not estimates for the primes.

## First unsupported estimate / gaps

It is still unknown here how to force an actual class below the target at an arbitrary prescribed N. A uniform variance lower bound is not expected on ordinary well-distributed heights. It would be enough to prove the variance contradiction only conditional on an empty window. A useful distinguishing property must exploit information about prime sources beyond the displayed tests, such as the exclusion of composite indices with prime factors above Y.

## Reproducibility

The volume enclosure extends the exact lower and upper rectangles of SH §4. For the marked integral, use the left endpoint for the upper sum and the right endpoint for the lower sum since both factors are nonincreasing. All enclosure calculations use integers and fractions. The final diagnostic uses a midpoint volume and a rounded twin-prime constant. It prints N, Q, minimum, mean and population variance. These small-scale values test the refinement identities only. The examples all have N>5^8, so the lift condition holds.

```python
from fractions import Fraction as F
h=20000
scale=10**13
lo=hi=[scale]*(8*h+1)
bounds=[]
for k in range(2,8):
    ml=mh=0
    if k<=3:
        for i in range(h,2*h):
            j=i+1
            ml+=lo[8*h-j]*(8*h)//(j*(8*h-j))
            mh+=hi[8*h-i]*(8*h)//(i*(8*h-i))+1
    a,b=[0]*(8*h+1),[0]*(8*h+1)
    for i in range(k*h,8*h):
        j=i-h
        a[i+1]=a[i]+lo[j]//(j+1)
        b[i+1]=b[i]+(hi[j+1]+j-1)//j
    lo,hi=a,b
    bounds.append((F(3*a[-1]-mh,3*scale),F(3*b[-1]-ml,3*scale)))
v2,v3=bounds[:2]
loss=sum(F(k-3,3)*bounds[k-2][1] for k in (5,6,7))
upper=4+6*F(57,100)*F(106,100000)*F(14,100)
upper+=F(8,3)*F(57,100)*F(107,100000)*F(7,10)+F(4003,1000)*loss
U=upper/(v2[0]+v3[0])
print(float(upper),float(U))
print(float(2*v2[0]/(v2[0]+v3[1])), float(2*v2[1]/(v2[1]+v3[0])))
assert upper<F(40754,10000) and U<F(1699,1000)
assert F(13866,10000)<2*v2[0]/(v2[0]+v3[1])
assert 2*v2[1]/(v2[1]+v3[0])<F(13868,10000)
assert (F(1699-1113,1000)/2)**2<F(859,10000)

# Finite check of the refinement laws, including classes with no rows.
from sympy import primerange, factorint
from math import gcd, log
for N in (600012, 3000012, 6000012):
    records=[]
    for i in primerange(21*N//100+1,(24*N+99)//100):
        n=N-i
        f=factorint(n)
        if min(f)**8<N or max(f.values())>1 or len(f) not in (2,3): continue
        m=sum(q**4<N for q in f)
        records.append((i,log(i)*(3-m)/3))
    S=2*.6601618158468696
    for q in factorint(N):
        if q>2: S*=(q-1)/(q-2)
    ref=float(sum(v2+v3)/2)
    prev=None
    for Q in (5,25,125):
        cells={b:0. for b in range(Q) if gcd(b*(N-b),Q)==1}
        for i,w in records: cells[i%Q]+=w
        values={b:v*len(cells)*log(N)/(.03*N*S*ref) for b,v in cells.items()}
        mean=sum(values.values())/len(values)
        var=sum((v-mean)**2 for v in values.values())/len(values)
        if prev:
            for b,v in prev.items():
                assert abs(v-sum(values[b+t*(Q//5)] for t in range(5))/5)<1.e-9
            assert var>=lastvar-1.e-9
        print(N,Q,*(round(v,5) for v in (min(values.values()),mean,var)))
        prev,lastvar=values,var

```

```
4.075326922363719 1.6986472519672766
1.3866348507514583 1.3867083061036605
600012 5 0.66574 0.68449 0.00018
600012 25 0.55658 0.68449 0.00699
600012 125 0.31478 0.68449 0.03507
3000012 5 0.84318 0.85727 0.00011
3000012 25 0.80839 0.85727 0.00106
3000012 125 0.57882 0.85727 0.00878
6000012 5 0.80187 0.80885 3e-05
6000012 25 0.76796 0.80885 0.00051
6000012 125 0.59818 0.80885 0.00679
```

## Next action

Quantify how much of the substituted semiprime mass survives when also excluding composite source indices with a factor in a specified polynomial band above Y. Compare the joint source and complement estimate with the true prime support before trying to force dispersion from congruences alone.
