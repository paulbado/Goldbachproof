# Mur II: uniform collapse of private owners at subpolynomial heights and an exact near-linear obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / complementary heights K approaching 1 / joint deficits
- **Status:** paper proof of an unconditional uniform estimate and an exact reduction/obstruction. Not a closure of Wall II. Lean not executed.
- **Assumptions:** ordinary PNT, Bertrand, Mertens' prime product, Halberstam–Richert *Sieve Methods* Theorem 5.7 in the precise statement of Myers, *A generalised Kummer's conjecture*, Lemma 5.4, p. 466, [source](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B5F33B0C0018EE73E9BEC558DB5732CC/S0017089510000340a.pdf#page=14). Only the sharpness construction uses Linnik's least-prime theorem (e.g. Xylouris, *On the least prime in an arithmetic progression and estimates for the zeros of Dirichlet L-functions*, Acta Arith. 150 (2011), 65–91, p. 65, [source](https://www.impan.pl/shop/en/publication/transaction/download/product/83078)). No EH, GRH or prime-pair asymptotic.
- **Dependencies:** [WilliamsonMurII.lean](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurII.lean), BadFamily, PreviousRankConditions, Private, Deficient and MultipleDeficits; [WilliamsonMurIIBridge.lean](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurIIBridge.lean), chain conclusion; [#131](https://github.com/paulbado/Goldbachproof/pull/131), quotient filter and the surviving N=3p+3 family; prior [logarithmic-height switching note](https://github.com/paulbado/Goldbachproof/blob/research/chatgpt-2026-12-26-logarithmic-height/research/proposals/chatgpt-2026-12-26-logarithmic-height.md) for comparison only. The new harmonic-prefix argument does not require the cofactor interval average or the positive lower bound on log(N/P) used in the earlier logarithmic-height note.

## Statement

Let P grow through primes, put L=log P, m=pi(P)-1, and let N>P be even. Let B(P,N) count the odd prime labels i<=P having a private prime power, exactly as in Lean. Let D(P,N)=m-B(P,N), the number of deficient labels. Write X=N L/P. Fix 0<delta<1. Uniformly for P<N<=P^(1+delta),

    B(P,N) <= pi(P/L) + O_delta(L)
           + (8 exp(gamma_E)+o_delta(1)) P log X / log²(P/X),           (1)

where gamma_E is Euler's constant. This estimate is for ALL such heights, not only BadFamily or previous-rank heights and not off an exceptional set. In particular:

* If N/P=P^o(1), then D(P,N)=(1-o(1))m uniformly for any fixed envelope N<=P^(1+epsilon(P)) with epsilon(P)->0.
* For each fixed C>=0 and A>1, uniformly when P<N<=A P L^C,

      B(P,N) <= (8 exp(gamma_E)(C+1)+o(1)) P log L/L².                 (2)

* Even at the fixed upper height exponent 1.06, (1) implies D> .027 m for all sufficiently large P (the rational upper proxy 8*1.79*.06/(.94)^2 < .973 suffices). Consequently the no-multiple-deficit branch Wall I is excluded throughout P<N<=P^1.06 once P is sufficiently large, irrespective of BadFamily. This is a corollary in the indicated band, not a claim to replace stronger earlier Wall I results.

There is an exact obstruction to using the resulting abundance of deficits to close Wall II near its lower boundary. Let p be prime, P its successor, and consider even N in

    3p+3 <= N < 3P+3.                                                 (3)

Then BadFamily(P,N) is equivalent to the absence of a prime among N-i, for odd prime i<=P. No additional smoothness check is needed on the composite complements. In particular, for N=3p+3, PreviousRankConditions and the full rank-chain conclusion hold automatically; MultipleDeficits holds automatically for all sufficiently large p by (2). For that family the Wall II target is therefore exactly the restricted binary Goldbach assertion

    3p+3=i+r,   i,r odd primes, i<=nextprime(p).                         (4)

It does not follow from the owner chain, the factor cap applied to composite rows, or a lower bound of even (1-o(1))m on D. This is a reduction of the target, not a counterexample to (4).

There is also a sharpness obstruction in this very same family: infinitely many actual primes p with N=3p+3 and P=nextprime(p) attain the leading coefficient exp(gamma_E) in the harmonic singular-series upper bound (6) below. On that subsequence the composite-only harmonic contribution is O(1), so if G(P,N) is the number of prime complements then

    0 <= B(P,N)-G(P,N) = O(P/L²).                                      (5)

Thus the prime-complement contribution really has to be distinguished, not simply combined with the composite owner estimate.

## Proof or derivation

### 1. Counting large-factor rows by an upper sieve

Let z=P/L. Each small base prime q<=z has at most one private owner, since if q^a and q^b were private on distinct labels, the smaller power would divide both. Thus there are at most pi(z) labels whose private power has a small base. Every remaining nondeficient row contains a prime r>z, with N-i=kr and 1<=k<=X. This is a positive odd integer k. If gcd(k,N)>1 then that gcd divides i, so i is a prime divisor of N. All such exceptional labels together number O(log N)=O_delta(L). For the other rows, gcd(k,2N)=1.

For fixed k count the two primes r and i=N-kr. Enlarge the eligible interval for r to (N/k-P/k,N/k], of length Y=P/k and upper endpoint N/k>=Y. The linear forms are t and N-kt, the determinant product is -kN, and their local root counts are one at 2, one at each odd prime dividing kN, two at all other odd primes. All counts are strictly less than the prime modulus. Therefore the cited Lemma 5.4 with g=2 gives at most

    (8+o_delta(1)) (P/k) S_N(k) / log²(P/k)

eligible integers r, where, with C_2=prod_(s>2 prime) (1-1/(s-1)^2),

    S_N(k) = 2 C_2 h(N) h(k),
    h(n) = prod_(s>2 prime, s|n) (s-1)/(s-2).

Here coprimality of k and N is used in the product, and negative coefficients of the linear forms are permitted by the stated lemma. Its relative remainder is O((log log(3Y)+log log(3|kN|))/log Y), with an absolute constant for two forms. Uniformly k<=X<=P^delta L, so log Y>=(1-delta)L-log L and kN<=P^(1+2delta)L. The relative remainder tends to zero uniformly. Summing gives the large-row count bounded by O_delta(L) plus

    (8+o_delta(1)) P/log²(P/X) * sum_(k<=X,(k,2N)=1) S_N(k)/k.

This is a row-counting majorant (multiplicity can only increase the upper count). It also permits k=1 and r>P, unlike an argument solely for the strip q<P. Removing those possibilities at the outset would give an invalid estimate for unrestricted private owners.

### 2. New harmonic prefix: exact cancellation of the large singular factor

The central gain is that no averaging theorem for an interval starting near H=N/P is required. Positivity and the full finite Euler product yield

    sum_(k<=X,(k,2N)=1) h(k)/k
       <= prod_(2<s<=X prime, s does not divide N)
                 [1 + ((s-1)/(s-2)) sum_(a>=1) s^(-a)]
        = prod_(2<s<=X prime, s does not divide N) (s-1)/(s-2).

Multiplication by h(N) restores the missing primes up to X exactly. Hence

    sum_(k<=X,(k,2N)=1) S_N(k)/k
      <= 2 C_2 prod_(2<s<=X prime) (s-1)/(s-2)
                      prod_(s>X prime, s|N) (s-1)/(s-2)
       = (exp(gamma_E)+o_delta(1)) log X.                              (6)

For the last equality, the ratio of the first finite product to the odd-prime Mertens product is the reciprocal finite C_2 product. Including the factor 2 gives exp(gamma_E) log X (1+o(1)). The logarithm of the second product is O(sum_(s>X,s|N)1/s)=O(log N/(X log X))=O_delta(1/log L), since X>=L. This is uniform even when N/P is bounded. The same argument applies to real X by the usual integer floor; including extra Euler powers only enlarges the sum. This makes (6) genuinely different from, and compatible with, the previous counter-obstruction to a short interval mean of S_N(k).

Combining §1 and (6) proves (1). For fixed A,C as in (2), log X <= (C+1)log L+log A, log(P/X)=(1-o(1))L, and pi(P/L)=O(P/L²) by PNT. More generally for any subpolynomial envelope, log X/L tends to zero uniformly, so (1) is o(m). For delta=.06 the normalized upper limit is at most 8 exp(gamma_E) delta/(1-delta)^2. Use exp(gamma_E)<1.79 to obtain 8*1.79*.06/.94²<.973, as claimed. Taking one or more deficient labels is not a contradiction to BadFamily; only eliminating the branch with at most one deficient label follows.

### 3. Exact gap-window reduction and the row-three case

By Bertrand P<2p, so for N in (3) every complement N-i is an odd integer >1. If it is composite, it has at least two odd prime factors with multiplicity, and any prime divisor r obeys

    3r <= N-i <= N-3 < 3P,

so r<P. The reverse implication of the equivalence follows directly from the no-prime clause of BadFamily. No assumption on prime gaps beyond Bertrand is needed for this exact equivalence. (3) has precisely 3(P-p)/2 even heights.

Take N=3p+3. It has the previous-rank congruence N=3 mod p, including p=3 when the residue is zero, and N reaches the lower height bound with equality. The pair i=3,r=p certifies the full owner-chain conclusion for every prime q with 3<=q<P. This is a statement about the necessary conclusion of first_failure_rank_chain, not its converse or a claim that P is globally the first failing rank. For large p, P~p and N<=4P, so (2) with C=0 proves MultipleDeficits independent of whether there is a prime complement. Thus excluding BadFamily with MultipleDeficits and PreviousRankConditions on this family reduces exactly to (4). The restriction i<=P can make (4) stronger than merely finding any Goldbach representation. Even if N has a Goldbach representation with both primes >P, that fact would not supply (4).

### 4. Sharpness of the harmonic coefficient at actual previous ranks

For y->infinity let M_y=prod_(s<=y prime) s. By Linnik applied to the reduced class -1 modulo M_y, there is a prime p=-1 mod M_y with M_y-1<=p<=C M_y^A for absolute C,A. Ordinary PNT gives log M_y~y, hence log p is bounded above and below by positive constants times y. Let P be its successor, N=3p+3. We have P~p and X=N log P/P comparable to y; in particular log X~log y. Every prime <=y divides N. The k=1 summand in (6) is

    S_N(1)=2 C_2 h(N) >= 2 C_2 prod_(2<s<=y prime) (s-1)/(s-2)
                       = (exp(gamma_E)+o(1)) log y.

The upper bound (6) with log X~log y matches this lower bound. This proves actual-height sharpness of the leading harmonic coefficient, not sharpness of the upper sieve or a lower bound for actual prime pairs. The ranks go to infinity since p>=M_y-1.

In fact the part with k>1 is O(1) on this subsequence. Every k<=X coprime to 2N has all prime factors >y; because X=O(y)<y² for large y, every such k>1 is a prime in (y,X]. Uniformly h(k)=1+O(1/y), and h(N)=O(log y) by Mertens and the same tail estimate applied at y (log N=O(y)). By PNT sum_(y<k<=X prime)1/k=O(1/log y) (zero if X<=y). Therefore (6) after dropping k=1 is O(1). Applying §1 to composite rows alone gives at most O(P/L²) such nondeficient rows, including the pi(P/L) small bases and the O(L) exceptional labels. On this sequence for large p, N-P>P. Every prime complement is greater than P and private because two distinct label differences have magnitude less than P. Thus G<=B and B-G=O(P/L²) as in (5).

This distinguishes the missing prime-pair positivity from the composite cap quantitatively, even along a family satisfying every previous-rank and rank-chain test. It does not imply an asymptotic for G or the absence of bad families.

## First unsupported estimate / gaps

The actual pointwise lower bound G(P,3p+3)>=1 for every sufficiently large prime p is still unproved here. The upper sieve bounds only how few private owners can exist; near K=1 most labels are deficient even without a failure. A positive lower bound on the number of deficient rows, even approaching all rows, cannot itself produce a contradiction. Neither the Linnik construction nor the exact chain witnesses prove BadFamily. No explicit P0, no Lean verification (lean/lake absent in this environment), and no conclusion for the central K=5/3 Omega budget. The branch beyond the near-linear subpolynomial envelope still needs its separate estimates. The result uses the classical sieve theorem as precisely stated above rather than a claimed new prime-pair lower bound.

## Quantitative gain (or quantified obstruction)

(1) provides a single uniform bound all the way down to bounded N/P without any minimum log-height or distribution hypothesis, where the cycle 11 report explicitly left K-1->0 uncovered. It extends the prior compact-band private-owner deletion to every subpolynomial envelope, with an explicit O(P log log P/log² P) rate at fixed N/P and at every fixed polylogarithmic ceiling. The harmonic prefix is optimal in the coefficient exp(gamma_E) even within the surviving j=3 family, by §4. The exact gap-window equivalence diagnoses why further owner-chain/cap bookkeeping cannot alone close the near-linear Wall II on that family; one needs new information on prime complements, not another lower bound on the number of deficient labels.

The companion passed 9,244 height/rank cases (340,760 checked rows), 9,244 exact rational finite Euler inequalities, and 1,509 gap-window cases (140,076 checked rows). Eight actual primorial progression examples extend through y=29, p=38,818,159,379, P=38,818,159,417. It verifies the rational proxy 0.9723856949 for the Wall I band. These computations do not test the asymptotic remainder, the sharpness limit or (4) as a universal statement.

## Next action

Look for a deterministic lower bound for a prime complement at N=3p+3, or an argument using the global minimal-rank hypothesis beyond its existing chain conclusion; the latter is logically absent from the exact obstruction. A different parity-breaking input is needed for the restricted binary prime-pair problem. On other heights, use the stronger deficiency count only as a reduction to the joint-deficit problem, not as its solution.

Audit: main unchanged at source SHA. Issue #1 still 87 comments, latest substantive Claude audit 2026-12-23 16:16 (PR #98); no new comments on PR #3 or #129–131. Latest bounded workflow run 51984517752 succeeded; artifact 17927016308 downloaded and read, proposal and audit report estimates total $1.513876 (conservative check $3.049638, unchanged from prior audit). Audit explicitly leaves subpolynomial K-1 uncovered. No paid API calls, reruns, or edits to main.
