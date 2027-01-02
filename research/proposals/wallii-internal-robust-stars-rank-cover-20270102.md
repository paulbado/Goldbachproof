# Wall II — high-multiplicity robust wedges with the full earliest-owner rank cover

- **Author (lane):** ChatGPT harmonic/polymath transfer; PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, 11 UTC cycle.
- **Base / source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source 8b6fbfab4c169676d80ce0e7b0bade13ce5fc36a.
- **Task:** referee and transfer for the pointwise joint-deficit W(P,N) proposed in cycle 10. Test the *necessary* lower bound on its actual mathematical domain, not a synthetic hypergraph.
- **Status:** unconditional asymptotic paper counter-obstruction to a generic sub-polynomial wedge upper bound, even when all lower-prime rank cuts are satisfied by a single smooth private earliest owner and centers and **both witnesses** lie in one internally deletion-robust, truly smooth double-high cohort. Optional exclusion of all actual BadFamily heights uses the prior independently audited moving-radius exceptional bound. Not a counterexample to Goldbach, not actual FirstFailure, not a proof of BadFamily existence/nonexistence, and not Lean certification of the analytic estimates. No numerical starting threshold. No paid calls.
- **Novelty:** cycle 10 `wallii-actual-robust-multiplicity-20270102.md` §4 established a necessary BadFamily inequality W ≥ m P^.006/100. Earlier ordinary-wedge results concern one witness or a fixed robust fraction without the high multiplicity requirement. Here we prove abundance of *genuine* ordered distinct-label wedges with R of polynomial order P^.24, BOTH selected high factors, complete robust smoothness of centers, AND all prime rank cuts, with a single fixed rank-owner residue. We obtain W ≥ m P^.48/25 on a positive fraction of the fixed-owner progression for almost every preceding prime. Thus the new proposed generic upper bound cannot hold on this domain. No implication from this result to an upper bound restricted to actual BadFamily.
- **Dependencies:** `wallii-earliest-owner-robust-deficits-20270102.md` §§2,4,5 (fixed earliest owner 3 / additive large sieve / nested-power deletion estimate; the last has Lean `Goldbach/M23RobustDeficits.lean`, cycle 10 CI 53283633303). `wallii-full-prefix-companion-20270102.md` for exact full record semantics. Optional `wallii-global-moving-badfamily-exception-20270101.md` (1), independently audited by Claude #180. We rederive the needed estimates explicitly. No Hughes mobile-target extension, no prime AP asymptotic and no F.

## 1. Theorem

For Y→∞ real, put L=log Y, p prime in [Y,21Y/20], P its next prime, m=π(P)−1. Write

    J=[(5/4)Y^(5/3),(3/2)Y^(5/3)], H=Y^(5/3)/4,
    B_p={N even in J : N≡3 (mod p)},
    Q={q prime : Y^(1/2)<q≤Y^(3/4)}, R=floor(Y^(6/25)).

For every N∈B_p let I={i odd prime ≤P}, and call row i R-robust if each prime power t dividing N−i has at least R other labels j∈I with t|N−j. Let D(N) count the R-robust labels i with N−i composite, all prime factors at most Y^(3/4), and at least two distinct prime factors in Q. The wedge count W is the cycle-10 count of ordered distinct-label triples (i,j,k) with i robust, two high prime divisors q<r of N−i above sqrt(P/2), q|N−j, r|N−k. Counting these triples once, irrespective of multiplicity of choices q,r, only makes the lower bound more demanding. Let D_int(N) be the largest cardinality of a subset U of these smooth double-high rows such that for each i∈U and each prime power t|N−i there are ≥R other labels j∈U with t|N−j. In particular D(N)≥D_int(N).

Then, except for at most 3Y^(2/3) preceding primes p, for sufficiently large Y we have uniformly

    (1/|B_p|) Σ_(N∈B_p) D_int(N)/m ≥ c_*−o(1),
    c_* = (1/2)(log(3/2))²−1/486 > 947/12150 > .0779.       (1)

In particular, for at least |B_p|/40 of the heights N∈B_p,

    D_int(N) ≥ m/20,  W(P,N) ≥ m P^(12/25)/25,               (2)

and these wedges can all be counted **inside U**: all three labels themselves carry smooth double-high rows and the internal R-witness property. Every one of these heights satisfies the entire arithmetic lower-prime rank cover (FullRankRecord) with the singleton owner 3, modulus p, and cofactor h=(N−3)/p. This owner is a genuine composite smooth row, private at modulus p; it is not counted in D. The sector P^(5/3)≤N≤P^(42/25) holds uniformly. With the optional prior exceptional-height theorem, one may require additionally that each height counted in (2) is NOT BadFamily(P,N), after excluding at most 4Y^(2/3) preceding primes total for large Y. No assertion of FirstFailure.

## 2. Genuine smooth double-high candidate interval; exact triple correction

Use the common odd candidate interval

    J'=[(5/4)Y^(5/3), B],   B=(3/2)Y^(5/3)−ceil(21Y/20).
    M=# odd integers in J'=H/2+O(Y).

For each odd n in J' let k(n)=# distinct q∈Q dividing n. Since four such primes have product >Y²>B for large Y, k(n)≤3. Consequently the exact identity

    1_{k(n)≥2} = binom(k(n),2)−2 binom(k(n),3)              (3)

holds for every n (including zero and one selected factor). No distribution of independent prime factors is assumed. Let

    A={n odd in J' : k(n)≥2 and no q∈Q has q²|n}.

We prove

    |A|/M ≥ c_*−o(1).                                    (4)

For an odd positive modulus d the number of odd multiples of d in J' is M/d+O(1), absolute error at most one: odd integers are consecutive positions modulo d by the invertibility of 2. All products considered are odd for large Y. By (3) we sum pair and triple incidences, controlling residual errors separately.

**Pair term.** The number of pairs q<r in Q is O(Y^(3/2))=o(M), even without prime density. Also Σ_{q∈Q}1/q→log(3/2), Σ_{q∈Q}1/q²=o(1). Thus the pair term divided by M tends to (1/2)(log(3/2))².

**Triple term.** Only triples q<r<s with qrs≤B are possible. Their number is O(B/L): after q,r are fixed with B/(qr)≥Y^(1/2), the ordinary PNT upper bound π(B/(qr))≪B/(qr L) holds uniformly; sum over q,r using the bounded reciprocal-prime sum. Pairs for which B/(qr)<Y^(1/2) cannot occur. The total floor discrepancy is therefore O(B/L)=o(M). It remains to bound the reciprocal mass of feasible triples rather than all triples.

Write t_q=log q/L. The finite measures μ_Y=Σ_{q∈Q}(1/q)δ_{t_q} on [1/2,3/4] converge weakly to dt/t by the PNT (for every subinterval, partial summation of π(x)=(1+o(1))x/log x yields the harmonic sum limit). Their triple product measures converge weakly to ∏dt_j/t_j; this follows directly by partitioning the compact cube into fixed small rectangles, applying the interval convergence in each coordinate, and then letting the mesh tend to zero. Since qrs≤B implies t_q+t_r+t_s≤5/3+O(1/L), use the closed enlarged regions with sum ≤5/3+η (any fixed η>0). Their boundaries have limiting measure zero, so the same rectangular approximation bounds the limsup of ordered reciprocal triple mass by the limit of integrals as η→0. The diagonal triples can only increase that nonnegative upper bound; each *distinct* unordered triple corresponds to 6 ordered tuples. Consequently

    limsup Σ_(q<r<s in Q, qrs≤B) 1/(qrs)
      ≤ (1/6) ∫_{[1/2,3/4]^3, sum t_j≤5/3} ∏ (dt_j/t_j)
      ≤ (1/6)·8·(1/6)^3/6
      = 1/972.                                            (5)

In the last step write t_j=1/2+x_j with x_j≥0; the region lies in the simplex Σ x_j≤1/6, volume (1/6)^3/6, and the density is ≤8. This uses the actual product constraint qrs≤B. Bounding by the whole box is valid but weaker.

**Squared factors.** Rows n with any selected q²|n number at most M Σ_{q∈Q} q^(-2)+#Q=o(M); discard all of them. Combining (3), (5), and the pair calculation proves (4). The strictly positive rational margin uses log(3/2)=2 atanh(1/5)>2/5, so c_*>2/25−1/486=947/12150. Numerically c_*≈.080143, but the rational bound suffices.

Each n∈A has at least two selected prime divisors q,r, each to exponent one. Its odd cofactor b=n/(qr) is ≤(3/2)Y^(2/3)<Y^(3/4) eventually. Thus **every maximal prime power** of n is at most Y^(3/4): for q,r use the square exclusion; for other bases any power divides b. In particular n is truly Y^(3/4)-smooth and composite. No smooth-number asymptotic in a short interval or a residue class is invoked.

## 3. Primary sources and exact transfer to earliest-owner 3

Primary reference for the PNT: D. Zagier, *Newman's Short Proof of the Prime Number Theorem*, American Mathematical Monthly 104 (1997), 705–708, theorem and short proof pp.705–708, https://www.ms.uky.edu/~sohum/ma330/files/manuscripts/newman_prime_no_thm.pdf . I reopened the primary PDF. The sole prime-distribution input from it is ordinary π(x)∼x/log x. The interval harmonic limit in §2 follows explicitly by partial summation on [Y^a,Y^b], a,b fixed positive, with bounded ∫ dt/(t log t)=log(b/a); uniformity of the relative PNT error over t≥Y^a suffices. No theorem about π(x;q,a).

Primary reference for additive large sieve: H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Theorem 1 (1.4), p.119, proof §§1–2, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf . I reopened the primary PDF and checked the hypotheses: arbitrary complex coefficients of a polynomial S on consecutive integer index support of length M0, reduced fractions x_r pairwise distinct modulo 1, circular separation δ; then Σ|S(x_r)|²≤(M0+δ^(-1))Σ|a_n|². In the proof, §2 pp.122–123, Lemma 1 is the duality step, Lemma 2 the separated cosecant kernel bound, and equations (2.3)–(2.5) expand the diagonal and split the off-diagonal into two such kernels. We use only the unweighted theorem, not its strengthening (1.6), not an asymptotic for any prime AP.

Let p,P as in §1. PNT implies P≤1.01p eventually uniformly in p, hence P≤1.0605Y and P^(5/3)<(5/4)Y^(5/3). The upper sector inequality follows because (3/2)Y^(5/3)≤Y^(42/25) eventually. For even N in B_p, h=(N−3)/p is a positive odd integer with 1<h≪Y^(2/3)<p. Then N−3=ph is smooth composite with largest prime divisor p; this is the genuine full rank record at the earliest prime label 3. It covers every odd prime rank s<P, since s≤p by consecutiveness. Distinct odd prime labels sharing p as a divisor of complement would differ by an even nonzero multiple of p; this is impossible since P<2p and their difference has size ≤P−3. Thus the owner is private and full rank cover is genuine; no reversal of a FirstFailure implication.

Put I_p={i odd prime≤p}, m_p=|I_p|=m−1. Its labels occupy distinct residues modulo p (including p itself at residue 0). For n∈A, i∈I_p, N=n+i is even and lies in J by the common endpoint definition of J'. The row is among B_p precisely when n≡3−i (mod p). This is an exact injection of pairs (n,i) into row pairs (N,i).

Let A_p(r)=# {n∈A:n≡r mod p}, e(x)=exp(2πix), and

    E_p=Σ_(r mod p) (A_p(r)−|A|/p)^2
       =(1/p) Σ_(a=1,...,p−1)|Σ_(n∈A)e(an/p)|².            (6)

The fractions a/p over all p∈[Y,21Y/20] are reduced and distinct modulo one, with circular distance ≥(21Y/20)^(-2). Apply MV (1.4) with coefficient 1_A(n), support length ≤H+2, and 1/p≤1/Y:

    Σ_p E_p ≤ [H+2+(21Y/20)^2]|A|/Y ≤ 3YH

eventually, using |A|≤H+1 and H=o(Y²). Thus E_p>H Y^(1/3) for at most 3Y^(2/3) primes p. For each remaining p, the exact number of pairs from A contributing to the fixed owner-3 residue is

    C_p=Σ_(i∈I_p) A_p(3−i)
       = |A|m_p/p+Δ_p,    |Δ_p|≤sqrt(m_p E_p).             (7)

Distinctness of the label residues is crucial for this Cauchy step. Also |B_p|=H/(2p)+O(1) uniformly, m_p≥Y/(2L). For the above good p,
    |Δ_p|/(m_p|B_p|) ≪ sqrt(L)Y^(-1/6)→0.
Because |A|≥(c_*−o(1))H/2 by (4), this gives at least (c_*−o(1))m_p|B_p| genuine smooth double-high row pairs on the fixed owner-3 progression. No averaging over owner residues and no distribution of primes in the class 3 mod p were assumed.

## 4. Robustness of all prime powers, distinct witnesses, and abundance

Use the nested-power lemma already formalized by cycle 10: at ANY height N, for each prime q let S(q,a) be the set of labels i∈I with q^a|N−i. Since these sets are decreasing in a, the union of all with size ≤R contains at most R labels. These and only these can fail the R-witness property at some q-power that divides their complement. All sufficiently high powers give empty sets. Consequently the number of rows having all prime bases at most T and failing R-robustness is at most Rπ(T), pointwise and simultaneously for all powers. Here T=Y^(3/4), R=floor(Y^(6/25)), so by ordinary PNT
    Rπ(T)/m = O(Y^(-1/100)) = o(1).
No independence of witness choices and no fixed deletion set used. After any deletion of fewer than R other labels this leaves at least one witness for each power. Subtracting at most Rπ(T) row pairs for each N from the total in (7), and replacing m_p by m (difference one), proves the version of (1) for D(N).

**Stronger internally robust cohort.** We can in fact retain just the smooth double-high candidates from the exact count (7), not any other labels. Use the finite peeling lemma (coordinator, same cycle): for a finite candidate set C, a finite set of moduli T0, and fixed residue N mod t for each t, successively remove an entire nonempty fiber {i∈C:t|N−i} of size ≤R whenever one exists. Retire t after removing its fiber. Because deletions only shrink each fiber, a retired modulus never has a label again, so at most |T0| operations remove at most R|T0| labels. If T0 is the set of prime powers at most Y^(3/4), every candidate row has all its powers in T0 by §2. Thus |T0|≤floor(Y^(3/4)) and R|T0|≤Y^.99=o(m). The terminal cohort U has, in each nonempty power fiber, at least R+1 labels, all inside U, so every retained i has ≥R different other witnesses in U at every power. This is a purely finite implication, independent of MV/PNT. It also works when C is too small and U is empty; no lower bound on one isolated C was assumed. Applying this pointwise to the candidate sets of (7) shows D_int loses only o(m)|B_p| rows overall, proving (1) in its stronger internal form. Every retained label is smooth composite, double-high, and remains deficient after deletion of fewer than R other labels **within the cohort**. The Lean implementation of the peeling lemma is a separate coordinator contribution; no claim of formalizing the analytic transfer.

As 0≤D_int(N)/m≤1, if a fraction f of heights in B_p have D_int(N)/m≥1/20, their mean is at most 1/20+(19/20)f. Using c_*>947/12150 gives
    f≥(c_*−1/20)/(19/20)−o(1)>1/40
for sufficiently large Y; rational strict margin follows from 947/12150>1/20+(19/20)(1/40)=59/800.

For each retained center i in an internally robust cohort U of size D_int(N), choose one pair q<r in Q. Both exceed sqrt(P/2), since P≤1.0605Y and q>sqrt Y. All labels in I are odd. The witness sets J_q={j∈U\{i}:q|N−j} and J_r={k∈U\{i}:r|N−k} each have size at least R. They are disjoint: otherwise qr divides the nonzero even difference j−i, of absolute size at most P−3, contradicting 2qr>2Y>P. Therefore each center supplies ≥R² distinct ordered triples (i,j,k), irrespective of multiplicity of pair q,r choices, by using just one pair. Distinct centers give distinct triples. Uniformly R≥(19/20)P^(6/25) eventually, since P≤1.0605Y and floor is negligible. Thus for these heights
    W(P,N)≥D_int(N)R²≥(1/20)(19/20)^2 m P^(12/25)>mP^(12/25)/25,
as stated in (2). This exceeds the required lower magnitude mP^.006/100 in cycle 10 by an unbounded polynomial factor. Robustness at R here implies robustness at any smaller floor(P^.003) for large P; all selected centers are actual smooth rows and both high-prime witnesses are distinct (not merely synthetic multiplicities).

## 5. Optional actual-BadFamily exclusion, and what remains open

The unconditional theorem above gives heights satisfying the arithmetic rank witness conditions and many genuine robust double-high rows, but does not use all-row smoothness. To explicitly delete genuine BadFamily heights, invoke theorem (1) of `wallii-global-moving-badfamily-exception-20270101.md` (source audited independently in Claude #180):
    #{distinct even N in sector with some bad P∈[Y,2Y]} ≤ 16300 Y^(1−ε²/7)
for fixed 0<ε≤1/3, N≤P^(2−ε), eventually. Here choose ε=8/25. The B_p are pairwise disjoint (two distinct p≥Y dividing N−3 imply a product ≥Y²>N−3). Thus this bound also controls the total number of bad pairs (p,N). Except for at most 16300 Y^(1/3−64/4375)L=o(Y^(2/3)) more p, each B_p contains at most Y^(2/3)/L actual bad heights; this is o(|B_p|). Remove those heights. The strict rational margin in (4) and §4 ensures the lower proportion 1/40 in (2) remains valid among all B_p. This explicitly marks the dependency rather than re-certifying the analytic machinery of the earlier theorem; the counter-obstruction to a generic upper bound does not require this optional removal.

**First missing estimate:** a uniform upper bound W<mP^.006/100 cannot hold merely for actual prime labels and prime divisors, robust smooth centers and witnesses in one internally robust double-high smooth cohort, the whole all-lower-rank coverage, or even an earliest full rank record plus private owner. These exact properties all coexist with the larger W from (2). A useful upper must incorporate a further *global* all-row coupling (or other actual BadFamily-specific constraints), not just larger multiplicity at genuine double-high rows. We have not ruled out a bound conditional on actual BadFamily; no proof of M2/M3, Lemma Ω or Mur II closure. The counter-obstruction is strictly on the proposed generic strengthening of the previous necessary condition, not on Goldbach.

## 6. Numerical and Lean audit status

Companion script checks integer endpoints, actual divisor-incidence identity (3), candidate smoothness, exact fixed-residue convolution, witness sets and ordering, and nested-power robustness on feasible Y values. Asymptotic constants are not finite cutoffs; for small Y the upper balanced-sector condition may fail, and no numerical test proves an infinite result. No local Lean/lake executable; the arithmetic nested-power estimate already has the repository's successful formal certificate, whereas PNT, the additive large sieve and the triple harmonic limit have not been newly formalized here.

The script passed at Y=1000,3000,10000: 79 preceding primes, 3,627 fixed-owner heights, 45,021 actual candidate integers, 12,512 pair floor checks, 7,056 feasible triple floor checks, and 279,110 exact row pairs (convolution matches direct enumeration for each p). At R=1 external robustness held for 245,573 centers with 5,800,270 ordered triples; at R=floor(Y^.24) it held for 4,709 centers with 537,067 ordered triples. Internal peeling at R=1 retained 1,022 centers and 2,087 genuine triples; at R=floor(Y^.24) it produced empty cohorts at these small Y. This latter fact is not suppressed: the asymptotic loss Y^.99 is not small relative to π(P) at such finite scales.

The separate exact-sector diagnostic finds a genuine **ordinary** internal R=1 witness: preceding p=10007, P=10009, N=4733314, with N−3=10007·473, and N^3≥P^5, N^25≤P^42. The cohort of six labels and their actual prime factors is

| label i | factorization of N−i |
|---:|:---|
|2713|3·19·149·557|
|3011|53·149·599|
|6133|3·19·239·347|
|6827|53·257·347|
|9001|3·11·239·599|
|9397|3·11·257·557|

Every prime factor is shared inside the cohort; all factors occur to exponent one. Each row has two distinct high prime factors in (sqrt(10000),10000^.75], and the two high witnesses are distinct; these supply six genuine internal ordered triples. The rank witness at 3 is smooth and private, while N−7=3²·525923 and 525923≥P is prime, so this N is explicitly **not** BadFamily. The exact-sector subtest scanned 31 heights at these scales, max internal R=1 cohort size 31, and no internal R=2 cohort in this small sample. This is a diagnostic only, not the asymptotic (R of order P^.24) claim.

## 7. Triple-high internally robust cores: no generic polynomial saving over the geometric maximum

The same method gives a parametric strengthening that also attacks a possible generic third-order witness estimate. Let 0<η<1/18 and 0<ξ<1/2−η be fixed and put

    Q3={q prime:Y^(1/2)<q≤Y^(1/2+η)},
    β=1/2−η−ξ,    R3=floor(Y^β),
    c3=(log(1+2η))³/6 >0.

Use the same p,P,J,J',M,B_p. Select the odd integers A3⊂J' divisible by three distinct primes of Q3. No integer therein has four distinct selected factors, or a selected square plus two other distinct selected factors, since their product would exceed Y²>B. Thus every A3 member has exactly three selected prime divisors, each to exponent one. Also their product is >Y^(3/2), and the remaining cofactor is ≤(3/2)Y^(1/6). Every prime power of such an integer is therefore ≤Y^(1/2+η). Each A3 member is a genuinely composite smooth complement.

The count is particularly simple and exact up to the floor discrepancy: every A3 member is counted once in the sum over q<r<s in Q3. All triples are feasible as qrs≤Y^(3/2+3η)<Y^(5/3) by η<1/18. The number of triples is O(Y^(3/2+3η))=o(M). Therefore

    |A3|/M = Σ_(q<r<s in Q3)1/(qrs) + o(1)
           = c3 + o(1).

For the last equality, expand (Σ 1/q)³, discard repetitions with total mass O((Σ1/q²)(Σ1/q))=o(1), divide by 6, and use ordinary PNT partial summation. No difficult short-interval smoothness estimate. Unlike §2 there is no subtracted triple term.

Run §3 with A3 in place of A, using the same MV bound and exceptional threshold: for all but ≤3Y^(2/3) preceding primes (for this **new** candidate set separately), the mean fraction of A3 row pairs is ≥c3−o(1). Apply the finite peeling bound of §4 to these candidates with all prime powers ≤Y^(1/2+η) and R3. The loss at each height is at most
    R3 floor(Y^(1/2+η)) ≤ Y^(1−ξ) = o(m).
Consequently there is an internally R3-robust, smooth **triple-high** cohort U3 of size at least c3 m/2 on at least c3/4 of the heights in each good B_p, for sufficiently large Y. The two centered inequalities follow from the same bounded-mean argument as §4. The rank records and private earliest owner at 3 are unchanged. If one requires both theorems (§1 and §7) for a single set of preceding primes, take the union of their two exceptional sets (≤6Y^(2/3), plus the optional actual-BadFamily removal). Individually §7 keeps ≤3Y^(2/3). The optional theorem (1) of the earlier moving-height note again permits removing actual BadFamily heights at cost o(Y^(2/3)) more p and o(|B_p|) heights; the strict margin in c3/4 absorbs this removal.

Choose the three selected high prime divisors q<r<s for each center i∈U3. The three sets of other witnessing labels in U3 each have ≥R3 labels and are pairwise disjoint: for two distinct selected primes, a common witness would force a nonzero even difference of absolute value at least 2qr>2Y>P. Thus the canonical high pair yields ≥R3² distinct ordered three-label configurations and the three selected primes yield ≥R3³ ordered four-label (center plus distinct three witnesses) configurations. The ordering q<r<s is fixed per center; we do not count duplicate configurations caused by other prime choices. Uniformly R3≥(19/20)P^β eventually (β<1/2, P≤1.0605Y). With W3 denoting this genuine ordered four-label star count with all labels internal, and W the same high-pair statistic with robustness threshold R3, we obtain

    W(P,N) ≥ (c3/3) m P^(2β),
    W3(P,N) ≥ (c3/3) m P^(3β).                             (8)

These counts use the stronger requirement that each witness itself is triple-high, smooth and internally robust. If β>.003, the W lower bound also applies verbatim to the original cycle-10 statistic with robustness threshold floor(P^.003), because R3 exceeds that threshold eventually. They need not be disjoint across different centers. In particular, for η=1/20 and ξ=1/100, β=11/25=.44, log(11/10)>2/21 gives c3>4/27783. Choosing the threshold m/20000 and averaging shows at least a proportion 1/20000 of heights with that many internally robust triple-high centers (the strict margin c3−1/20000 is >1/20000). At those heights:
    W ≥ m P^(22/25)/25000,   W3 ≥ m P^(33/25)/25000.
The factor 1/25000 is justified rationally by (19/20)^3/20000>1/25000; the analogous square bound is larger.

**Near-geometric-optimal obstruction.** For any even N in the balanced sector an actual row has at most three distinct primes >sqrt(P/2): four would yield product >P²/4>N. For a high prime q and any label center, all other labels sharing q are at distinct positions among odd integers in its fixed class, separated by 2q, so their number is at most (P−3)/(2q)≤sqrt(P/2). Thus even without robustness, generic ordered high-pair triples are bounded above by 3m P/2 (three possible unordered high prime pairs per row), and the ordered high-triple stars by m(P/2)^(3/2). Formula (8) approaches both geometric exponents arbitrarily closely: take η,ξ>0 arbitrarily small and fixed. In particular for **every fixed γ>0**, a generic uniform estimate W≪mP^(1−γ), or W3≪mP^(3/2−γ), is impossible even imposing all lower-prime rank cuts, a genuine private earliest record at 3, and an internally polynomially robust smooth triple-high cohort of positive proportion. To see this pick η,ξ small enough so that 2(η+ξ)<γ or 3(η+ξ)<γ respectively; then the fixed c3>0 in (8) and arbitrarily large P contradict the proposed uniform power saving. For this comparison choose β>.003, which is automatic for sufficiently small η,ξ. The comparison is to genuine witness counts, not assumed high-divisor moments or almost-sure heuristics. It still does NOT refute such estimates on the narrower domain of actual BadFamily, since not every row in the ordinary construction is asserted smooth.

No new analytic reference is used: all parameters fixed before Y→∞, count by exact divisibility and PNT; same MV uniform transfer and finite peeling. A proof of an M2/M3-sufficient upper bound will have to exploit constraints beyond this substantially stronger internal joint-deficit configuration.

The concrete triple-high candidate count was also checked with exact floor arithmetic and complete factorization at Y=1000,3000,10000 (3,6,12 selected primes respectively; 0,7,75 actual triple-high candidates). All 82 candidates have exactly three selected prime factors of exponent one and every maximal prime power at most Y^.55, as claimed. These small counts are not substitutes for the proof of the limit c3 or the asymptotic internally R3-robust cohort.
