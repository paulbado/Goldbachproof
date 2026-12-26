# Mur II. Two independent sieve coordinates and shifts by a full period

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, pointwise terminal strip across the square and cube, adaptive exceptions
- **Status:** proposal for independent audit. No effective starting threshold or pointwise exclusion of all failures.
- **Assumptions:** ordinary PNT, elementary divisors and CRT, smooth Poisson summation, Parseval, second derivative test as proved in [#99 §2](https://github.com/paulbado/Goldbachproof/blob/e15e1e9b86955099acd7e415c3ea4723cd3f9d3b/research/proposals/chatgpt-2026-12-25-cubic-band.md). Only the lower range uses the classical Weil bound in the form immediately following [Demirci Akarsu and Marklof, (3.18)](https://arxiv.org/pdf/1207.1607#page=9), with t=1. Only squarefree moduli are needed.
- **Dependencies:** [quotient-square at 7a68ef3](https://github.com/paulbado/Goldbachproof/blob/7a68ef3ecc27dc21ea0c4c5c08a7734a76ef403b/research/proposals/chatgpt-2026-12-25-quotient-square.md) §3 for the elementary higher-power argument, [shared residues at f38e0ea](https://github.com/paulbado/Goldbachproof/blob/f38e0eae6e439a796899607d5a597926a114cf3e/research/proposals/chatgpt-2026-12-25-crowded-fibres.md) §§1,3–5 for the mean and adaptive consequences. Only the final extension to sqrt(N) needs the path results of #99. Related work [#80](https://github.com/paulbado/Goldbachproof/pull/80) uses shifts on different dual sums. No API estimate or factorable linear sieve enters.

## Statement

Let P tend to infinity through real values, L=log P, N even, K=log N/L. For any fixed .95<=a<1 write

    T_a(N)=sum_(odd primes l<=P) sum_(prime P^a<q<=P) ord_q(N-l) log q.

For **each height**, uniformly in the indicated K, the proposed bound is

    T_a(N)/P <= C(K) (1-a²)/2 + o(1),                                  (1)

    C(K)=48/(3-K)²       for 5/3<=K<=9/4,
    C(K)=168/(4-K)²      for 9/4<=K<=3.1.

At the common endpoint either bound holds. In particular for a=.989 the cost is below .296 P at K=5/3 and below 1.838 P at K=3. This result is useful across and above K=2. It does not improve every earlier profile below 2, notably [the critical-band synthesis](https://github.com/paulbado/Goldbachproof/blob/dc92da42dfd105d47c44f91b026fbb117cfeb4cb/research/proposals/chatgpt-2026-12-23-profile-synthesis.md). The earlier quotient-square argument alone used a=.999992.

Let V_P(N) count labels l as above with a prime divisor >P of N-l. For any set of at least ceil(P^.9781) distinct heights in [P^(5/3),P^3.01], the mean V_P is >=.03 P/L for sufficiently large P. In [P^3.01,P^3.1] use ceil(P^.9813) instead.

Call an even N exceptional if **some** real p in the specified range gives fewer than .001 p/log p odd prime labels l<=.9998 p for which N-l has a prime divisor >1.0002 p. Up to X the proposed counts are

    5<=p<=N^(1/3)        O(X^.3261),
    5<=p<=sqrt(N)        O(X^.3332)   with #99.

## Proof or derivation

### 1. A positive square with independent local coordinates

Count pairs (x,y) with x comparable to Q=P^t, a<=t<=1 up to O(1/L), and l=N-xy. Use a nonnegative smooth weight W(l/P) majorizing [0,1], of compact support and integral arbitrarily close to one. Use a smooth nonnegative dyadic weight on x, with log x inserted (derivatives in x/Q are O_j(L)). The target has x and l both prime. We will remove the small labels first, as detailed below.

For every sieving prime b define two indicators U_b,V_b. Use U_b=1_(b|x). If b does not divide x take V_b=1_(b|l). If b divides x replace V_b by a Bernoulli variable with probability 1/b. These auxiliary variables are independent across b, with just one copy for each b, even when the square repeats an index. Equivalently take a finite convex combination. At a target pair with both primes larger than all indices every indicator vanishes. At all other pairs the averaged square is nonnegative. This step requires no probabilistic hypothesis on the integers.

For squarefree s,r let U_s,V_r be the respective products. The empty products are one. Set g=(x,r), R=r/g. Exactly

    E U_s V_r = 1_(s|x) 1_(R|N-xy) / g.                                 (2)

In particular when a prime divides N and x its second indicator still has mean 1/b. A literal divisibility test in both coordinates would not have the product density used here.

Use the average of the square of sum lambda_(i,j) U_i V_j, on the downward closed support of squarefree pairs

    log_P i / alpha + log_P j / beta <= 1,    lambda_(1,1)=1.

No coprimality between i and j is imposed. The main density of (2) will be 1/(sr) for s=[i,i'], r=[j,j'] (brackets denote lcm). Consequently the main quadratic form diagonalizes to

    sum_(d,e) phi(d) phi(e) Y_(d,e)^2,
    Y_(d,e)=sum_(d|i,e|j) lambda_(i,j)/(ij),

by the two gcd expansions. Set G=sum_(d,e) 1/(phi(d)phi(e)) on the support, and Y_(d,e)=mu(d)mu(e)/(phi(d)phi(e)G). Divisibility inversion gives lambda_(1,1)=1, main form 1/G and |lambda_(i,j)|<=ij/(phi(i)phi(j))=P^o(1). For the bound, factor out the two indices in the inversion and enlarge the remaining support to the original one.

The sum of mu²(n)/phi(n) up to Z is log Z+O(1), by removing zeta(1+w) from its Dirichlet series. The residual factors (1+p^(-w)/(p-1))(1-p^(-1-w)) give an absolutely convergent series near zero of value one there. Partial summation then gives

    G=alpha beta L²/2 + O(L).                                           (3)

All parameters below stay in compact positive ranges. Actual labels below the largest index are negligible since each costs O(L) in total and the indices are <=P^(1/3). Also x>P^a exceeds all indices on the target.

### 2. The two Poisson parameters

Suppress factors P^(O(xi)+o(1)) for an arbitrarily small fixed xi>0. For fixed x divisible by s, use Poisson summation in y on the progression y=N inv_R(x) modulo R. The zero frequency after the factor 1/g is exactly

    P integral(W)/(r x).

Summing over x divisible by s against the dyadic weight gives the claimed 1/(sr) times the corresponding continuous integral, with arbitrary power accuracy by smooth sampling since s<=P^(2/3). For the remaining terms group g|r, put c=[s,g], x=cn, B=Q/c, H=RQ/P. Require (c,R)=1, otherwise that group is empty. The exact remaining coprimality constraint is (n,R)=1.

With e(z)=exp(2 pi i z), and up to changing the sign of h, the nonzero part for this group is bounded by the sum over 1<=|h|<=H P^xi of 1/(gH) times the absolute value of

    sum_((n,R)=1) w(n/B) e( hN/(Rcn) - hN inv_R(cn)/R ).                 (4)

Here w depends on h and absorbs the Fourier transform of W at hP/(Rx), the smooth dyadic weight, Q/x and log x. All fixed derivatives in n/B are O_j(L) by rapid decay, which also makes the removed tail negligible to arbitrary powers. For R=1 the inverse term is zero. Put

    A=|h|N/(RQ),     A0=N/P,     A=A0 |h|/H.

Below s,r have exponents u,v with u/alpha+v/beta<=2, since the lcm is at most the product in each coordinate. Dyadic rounding costs O(1/L). Each lcm pair arises with multiplicity P^o(1) by divisor bounds. There are at most P^(u+v) up to constants in one dyadic rectangle. We require a power saving against P after this summation.

### 3. Lower range by completing the inverse phase

Use K in [5/3,9/4] and let

    alpha=(1-eta)(3-K)/4,    beta=2 alpha/3

for any fixed small eta>0. Now A>=P^(K-1-v) up to constants and K-1-v>=2/9. Complete (4) modulo R by Poisson summation. The complete coefficient at integer k is a Kloosterman sum divided by R, bounded by

    tau(R) sqrt(gcd(k,R)/R)

by Weil, keeping no restriction on gcd(N,R). The integral in n has phase of the form ±A/z - kBz/R with z=n/B and an outside factor B. Its absolute value is O(L B/sqrt A) by the second derivative integral estimate (discard where the derivative is below sqrt A in magnitude, then integrate by parts). Outside |k| comparable to RA/B, including k=0, integration by parts gives O_j(L B (A+|k|B/R)^(-j)), summably negligible. For the remaining nonzero integers use

    sum_(1<=k<=Z) sqrt(gcd(k,R)) <= Z sum_(d|R) d^(-1/2).

Thus (4) costs at most sqrt(R A) up to suppressed factors, also if the stationary range contains no integer. After the h average and sum over g this is at most sqrt(r A0). The summed exponent is at most

    u + 3v/2 + (K-1)/2 < 1,

with a fixed margin by the choice of alpha,beta.

### 4. Upper range by shifting before taking absolute values in residue classes

For 9/4<=K<=3.1 take

    alpha=(1-eta)(4-K)/6,    beta=3 alpha/7.

We claim that (4) costs at most

    B^(1/2) (R A)^(1/6) + B (R A)^(-1/6)                                (5)

up to suppressed factors. Shift n by multiples of R. Since 3v<K-t with fixed slack, R³<=R A=|h|N/Q and J=floor(B/(R A)^(1/3)) satisfies JR<=B. When B/(R A)^(1/3)<2 the trivial bound suffices. Otherwise average J translates, extend by zero and apply Cauchy over length O(B). The square is bounded by O(B²/J) plus O(B/J) times the sum of absolute correlations at steps jR, 1<=j<J, up to logarithms.

The periodic factor disappears exactly, leaving 1_((n,R)=1). The real phase difference has second derivative comparable in absolute value to A jR/B³, by integrating the fixed-sign third derivative. Expand coprimality by Möbius inversion. On n divisible by d|R the curvature is multiplied by d² and the length divided by d, hence the ordinary second derivative bound, with partial summation for weights, is

    << sqrt(A jR/B) + (B/d)/sqrt(A jR/B)

up to logarithms. Sum over d and average in j. The squared bound becomes

    B²/J + B sqrt(A JR/B) + B²/sqrt(A JR/B).

This proves (5). In particular the shift length was chosen using the **actual h**, including h small. Averaging both powers in (5) costs their values at A0 up to the allowed losses since sum_(h<=Z) h^(-1/6) << Z^(5/6). Restore 1/g and use B<=Q/s, R=r/g. Even the negative power of R loses nothing because g^(-1+1/6)<=1. The summed exponents of the two terms are respectively

    t/2 + u/2 + 7v/6 + (K-1)/6,    t + 5v/6 - (K-1)/6.

Both are strictly below 1 with uniform slack. The second uses v<=(1-eta)(4-K)/7 and 5(4-K)<=7(K-1) for K>=9/4. Choose xi sufficiently small after eta.

### 5. Constants and powers

Sum a smooth dyadic partition majorizing the x interval. For example normalize overlapping smooth bumps on powers of two to a partition of unity, keeping all pieces meeting the interval. This enlarges the ends by constant factors and changes the log integral by O(L). The continuous main term is

    P integral(W) / G times ((1-a²)L²/2 + O(L)).

Let the smooth enlargement of the label interval and eta decrease after taking the uniform limsup. Equation (3) gives (1) for first powers.

For powers j>=2 there are only j=2,3 since 4a>3.1. On each dyad put F=N/Q^j << P^1.2. If F<=P^.4 count O(P^.4) possible positive cofactors, each allowing at most one base since its successive values times x^j differ by more than P. Otherwise any base x satisfies ||N/x^j||<=P/Q^j up to constants. The Fejér majorant of order J=floor(P^.1) and the second derivative estimate of quotient-square §3 give

    << Q/J + sqrt(JF) + Q/sqrt(JF) << P^.91

possible bases including integers. Each allows at most one label since x^j>P. This adds o(P) uniformly.

### 6. Exceptional heights

Through P^a the estimate in shared residues §1 applies to sets of M>=P^m heights with 2a<1+m. Indeed the discrepancy divided by P on a dyad of size Q is O(L sqrt((1+Q²/P)(1/M+4L/Q))), summably small from L^10 through P^a. The higher-power ones cost O(P^a L). The small-base progression sieve and convergent reciprocal tail there apply unchanged. Thus the mean cost through P^a is <=(a+o(1))P. To compare different K in the same set, charge each nonwitness at least K L-o(1) and use the pointwise budgets below.

| K | a | m | maximum endpoint value of C(K)(1-a²)/2 |
|---|---|---|---|
| [5/3,9/4] | .989 | .9781 | .933504 |
| [9/4,3.01] | .989 | .9781 | <1.876 |
| [3.01,3.1] | .9906 | .9813 | <1.941 |

On each line 1+C(K)(1-a²)/2 < .97 K with fixed slack, checked at both endpoints by convexity. For variable K the resulting bound is mean(K V_P) >= .03 mean(K) P/L + slack, which alone need not imply the stated unweighted mean. More precisely the minimum of K-1-C(K)(1-a²)/2 over all three lines exceeds .134. Thus mean V_P >= (.134/3.1-o(1)) P/L, as required. The first two lines use the same a and m so the low mean is taken over their union.

Round p to the first geometric anchor P=(1.0002)^j >=1.0002p as in shared residues §5. The lost labels cost <=(.00060004+o(1))p/log p by PNT and any failure gives V_P<.002 P/L. For p<=N^(1/3), the anchors for the first two lines are <=1.001 X^(1/3), and the last line has P<=X^(1/3.01). For N>P^3.1 through P^20 use shared residues A, costing O(X^(1/3.1)) by geometric summation. Still higher heights cost O(X^.1) by shared residues §§4–5, which also treat bounded p. This proves the .3261 estimate since .9781/3 and .9813/3.01 are below .3261.

For p<=N^(1/2.94) only the first exponent needs changing to .9781/2.94. For the rest up to sqrt(N) invoke #99 §6 upper band with epsilon=.06. Its cost exponent .34-.02/2.94 and the preceding .9781/2.94 are both below .3332. No estimate on a single isolated failure follows.

## First unsupported estimate / gaps

Please audit the dummy indicator at common primes, the k=0 removal and the sign of the R exponent in (5). The remaining mathematical gap is the middle range at one fixed N. Its low-base mean bound has not been made pointwise. There is no numerical starting P and no conclusion about the absence of a single exceptional height.

## Quantitative gain (or quantified obstruction)

The method extends the terminal interval across K=3, with a fixed exponent width .011 instead of .000008 in the earlier quotient argument. The cost cap changes with the width. At K=5/3 and a=.98, (1) costs .5346 P plus o(P). At a=.9745 even a hypothetical unit-cost pointwise estimate through P^a would suffice there, since .9745+27(1-.9745²)/2<5/3. This last estimate on low primes is a missing input. Neither this calculation nor the two exceptional-set consequences settle Lemma Ω.

## Next action

For K near 3 test a second differencing step only where (5) loses on small h. For K near 5/3, any attempt to extend (1) must compete with the better critical-band profiles already in the repository. The companion Python script checks two-index squares, exact finite residue identities, budgets and finite valuations. The Lean file covers scalar inequalities only.
