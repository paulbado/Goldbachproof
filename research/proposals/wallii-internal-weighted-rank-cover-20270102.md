# Wall II — internal owner-weight obstruction on a fixed genuine earliest-owner progression

- **PI / lane:** Idriss Olivier Bado / harmonic–polymath transfer; 2027-01-02, 12 UTC cycle.
- **Source commit:** PR #121, `c1191345d2b4d39374ab131052c15c4fca84fc66`; main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Status:** unconditional asymptotic paper counter-obstruction, on actual arithmetic rows and actual internal owner multiplicities, to a generic upper bound on normalized two-factor owner-weight mass derived solely from full earliest-owner rank cover plus internal smooth robustness. Not an actual BadFamily or FirstFailure example; no assertion about Goldbach, or any upper bound restricted to the actual BadFamily domain. No Lean certification of the analytic estimates; the already verified finite peeling theorem is the combinatorial component. No effective numerical starting threshold; no API spend.
- **Novelty:** cycle 11 established large raw wedges even in an internal smooth cohort at genuine full-rank heights. This cycle controls the *loss of normalized weights* when discarding all nonsmooth rows and peeling scarce fibers, not just the number of remaining rows. We get internally weighted mass >.16m on a positive fraction of heights for almost every preceding prime in a fixed narrow interval. This exceeds even the improved necessary weighted BadFamily lower bound .15245479m reported by the sieve lane this cycle; that comparison concerns the direction of a proposed *generic upper bound*, not a contradiction to the necessary lower bound.
- **Dependencies:** cycle 11 `wallii-exact-double-wedge-obstruction-20270101.md` §1 and `wallii-internal-wedge-obstruction-20270101.md` §3 for the exact-double reciprocal density (reproved below); cycle 11 fixed earliest-owner transfer and finite peeling (Lean `M23PeelingCore.peel_core`, CI run 53289861257, job 165031615643, standard axioms only as audited in that cycle). Unweighted additive large sieve and ordinary PNT only. No Hughes mobile-target extension, no F, no distribution theorem for primes in an AP. The present proof independently estimates the loss under actual arithmetic deletion.

## 1. Exact asymptotic statement and dictionary

Let Y→∞ be real, L=log Y, I0={odd prime i≤Y}, m0=|I0|=π(Y)−1. Choose preceding primes p∈[Y,1.001Y] and let P be the next prime after p, m=π(P)−1. By ordinary PNT, P≤1.002Y uniformly eventually. Set

    J=[1.25Y^(5/3),1.5Y^(5/3)], H=Y^(5/3)/4,
    B_p={even N∈J : N≡3 mod p},
    U=Y/L^5, Q={prime q : sqrt(Y)<q≤U}, R=floor(L²).

All inequalities below hold for sufficiently large Y, in particular U>sqrt Y. At N∈B_p let S(N) be the subset of I0 whose complements N−i have *every prime power* at most U, not merely their prime bases. Construct C(N) from S(N) by successively deleting every nonempty prime-power fiber of size ≤R (always using the current cohort, with the order arbitrary) until no such fiber remains. Every retained row then has at least R other prime labels inside C(N) at every power of its complement.

For q∈Q denote the total and internal owner counts by

    n_q=|{j∈I0:q|N−j}|, n_q^C=|{j∈C(N):q|N−j}|, b_q=n_q−n_q^C.

Let G_N be the retained labels i∈C(N) whose complements have exactly two distinct selected prime divisors q_i<r_i from Q, neither squared, with both full counts n_q,n_r satisfying the typical-residue test

    |n_s−m0/s|≤.01 m0/s, s=q_i or r_i.

For each i∈G_N define normalized genuine *internal* owner weights
    x'_q(P) = q(log P/P)(n_q^C−1), x'_r(P)=r(log P/P)(n_r^C−1).
The weighted two-factor mass is

    V_P(N)= Σ_{i∈G_N} x'_q(P) x'_r(P).                    (1)

There is exactly one selected pair per center; thus no multiplicity from arbitrary selection of pairs. The owner counts are not the number of all integers in an AP, nor full-label counts with the missing cohort simply ignored. They count actual remaining labels, excluding the center. In particular each factor has ≥R other owners in C(N), and their two sets of other owners are disjoint (see §7).

**Theorem.** For all sufficiently large Y, for all but O(Y^(2/3)+Y/L²)=o(Y/L) preceding primes p∈[Y,1.001Y],

    (1/|B_p|) Σ_{N∈B_p} V_P(N)/m > .166,                (2)
    |{N∈B_p: V_P(N)>.16m}| ≥ |B_p|/200.               (3)

Every height in (3) obeys the full arithmetic lower-prime rank cover (private earliest owner 3 with largest prime p), and the sector P^(5/3)≤N≤P^(42/25), as below. Notice we select just a subset of eligible centers G_N, so a nonnegative mass summing over additional centers cannot be smaller, provided the same pair is chosen on G_N. The theorem makes no claim that C(N) is near-full, that every row has a complement with these factors, or that a terminal block satisfies all the additional real BadFamily hypotheses.

## 2. A common interval of exact double-high candidates

Let J'=[1.25Y^(5/3),1.5Y^(5/3)−ceil Y] and M=#odd n∈J'=H/2+O(Y). Define k_Q(n)=#{q∈Q:q|n}. For positive n≤1.5Y^(5/3) we have k_Q(n)≤3: four distinct selected primes have product >Y². Therefore

    1_{k_Q(n)=2}=binom(k_Q(n),2)−3binom(k_Q(n),3).       (4)

Let A⊆J' consist of odd n with exactly two selected prime divisors q,r, neither squared. The exact floor count for odd n divisible by an odd integer d in J' is M/d+O(1) (error at most 1). In counting either pairs or triples restrict to products ≤B=1.5Y^(5/3); tuples with larger product cannot divide positive n in J'. For feasible products the number of unordered tuples is O(B/L): fix all but the last prime, use ordinary PNT π(B/d)≪B/(dL) when B/d≥sqrt Y, and then sum over the fixed primes using Σ_{q∈Q}1/q=O(1). The floor errors are thus o(M). The reciprocal pair sum is
    C2+o(1), C2=(1/2)∫_{[1/2,1]^2, a+b≤5/3} da db/(ab).
Indeed the finite measures Σ_{q∈Q}(1/q)δ_{log q/L} converge weakly to dt/t on [1/2,1] by PNT partial summation, since log U/L→1. Passing to product measures follows by approximation with rectangles of fixed mesh; diagonal pairs have mass o(1), and boundaries of the bounded simplex have limiting measure zero. The same argument for triples gives an upper bound C3+o(1) with
    C3=(1/6)∫_{[1/2,1]^3, Σa≤5/3} ∏da/a ≤1/972.
For the last inequality the simplex shifted by (1/2,1/2,1/2) has volume (1/6)^3/6; the integrand is at most 8, and symmetry supplies 1/6. Removing squares costs at most MΣ_{q≥sqrt Y}1/q²+#Q=o(M).

For an independent rational check, partition [1/2,1] into cells ((i−1)/600,i/600], i=301,...,600. Keep all pairs of cells with i+j≤1000. Integrand ≥360000/(ij) there and cell area 1/360000. Round 10^12/(ij) down in each cell. The exact integer sum of rounded numerators is 407848111127; hence
    C2 ≥407848111127/(2·10^12),
    C2−3C3 ≥32535697001287/162000000000000 >.2008.       (5)
Thus |A|≥(.2008+δ)M eventually for some fixed δ>0, e.g. δ=.00001. This last strict margin absorbs every o(1) in the transfer. Every n∈A is composite and has every prime power ≤U: q and r each have exponent one, and the residual n/(qr) ≤1.5Y^(2/3)<U eventually, bounding every other power. We have not used any independence model for the factors.

## 3. The mean number of selected-factor incidences lost by imposing true smoothness

Use the expanded candidate interval J_ext=[1.25Y^(5/3)−ceil Y,1.5Y^(5/3)] with M_ext=#odd n=H/2+O(Y). It contains every N−i for N∈J, i∈I0. On its odd n put

    f(n)= k_Q(n)·1_{some prime power dividing n is >U}.

This bounded function satisfies 0≤f≤3. We claim

    Σ_{n odd in J_ext} f(n) ≤ (1/36+o(1))M_ext.          (6)

If n has a prime s>U, f(n) is bounded by the number of pairs q∈Q, s>U, qs|n, except for the prime-power-only bad cases handled next. All pairs are distinct automatically, and must have qs≤B. Fixing q, ordinary PNT gives O(B/(q L)) choices for s≤B/q if any exist (since B/q≥U); hence total O(B/L) pairs and floor error o(M_ext). By the same rectangular-measure limit as §2, with a=log q/L and b=log s/L, the limsup of their reciprocal sum is at most

    J0=∫_{a≥1/2,b≥1,a+b≤5/3} da db/(ab) ≤ 1/36.        (7)

Here the finite supports lie in a fixed compact set, and the b-cutoff log U/L tends to 1. The triangle has legs 1/6, area 1/72, and density at most 2. Boundary measure zero justifies moving power cutoffs. This product constraint is essential: replacing it by a rectangular bound is too weak.

For the remaining cases n is divisible by some s^a>U with a≥2 and s^a≤B. Their total incidence count, weighted by f≤3, is at most
    3M_ext Σ_{prime s, a≥2, s^a>U}1/s^a + O(#{s^a≤B:a≥2}).
The reciprocal tail tends to zero: the full series Σ_s 1/(s(s−1)) converges by comparison to the integers. The power count is O(sqrt B log B)=o(H). This proves (6), including a row with a huge power but no prime exceeding U.

## 4. Both densities transferred to the same fixed earliest-owner progression

Primary sources, audited in the earlier fixed-owner cycle:
* D. Zagier, *Newman's Short Proof of the Prime Number Theorem*, AMM 104 (1997) 705–708, theorem/proof pp.705–708, https://www.ms.uky.edu/~sohum/ma330/files/manuscripts/newman_prime_no_thm.pdf . Use only π(x)∼x/log x, with partial summation yielding Σ_{Y^a≤q≤Y^b}1/q→log(b/a) for fixed positive a<b. Its uniform relative error for x≥Y^a also gives P≤1.002Y eventually for p in the specified narrow interval.
* H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973) 119–134, Theorem 1 (1.4), p.119, proof §§1–2 pp.122–123, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf . For any coefficients of a trigonometric polynomial supported on consecutive integer-index interval of length M0, and frequencies pairwise δ-separated modulo one, the sum of squared values is ≤(M0+δ^(-1)) times coefficient square-sum. The proof uses the duality step (Lemma 1), separated cosecant kernel bound (Lemma 2), and equations (2.3)–(2.5) for diagonal/off-diagonal decomposition. We use only the unweighted theorem; absolute implied constants suffice.

For either g=1_A or g=f, take g extended by zero to all integer indices. Define
    G_p(r)=Σ_{n≡r mod p}g(n), E_p(g)=Σ_{r mod p}|G_p(r)−Σg/p|².
Orthogonality gives the exact equality
    E_p(g)=(1/p)Σ_{a=1}^{p−1}|Σ_n g(n)e(an/p)|².        (8)
The support interval has length O(H), g is bounded by 3, Σg²=O(H), and all reduced nonzero fractions a/p across p in the preceding-prime interval are separated by δ≥(1.001Y)^(-2). By (1.4) and 1/p≤1/Y,
    Σ_p E_p(g)≪ YH.
Except for O(Y^(2/3)) primes p, simultaneously for the two g's, E_p(g)≤HY^(1/3). The labels i∈I0 have distinct residues mod p, including the possible label p at zero. Thus for these good p,

    Σ_{i∈I0}G_p(3−i)=m0Σg/p+O(sqrt(m0 E_p(g))).        (9)

Since |B_p|=H/(2p)+O(1), m0∼Y/L, dividing the error by m0|B_p| makes it O(sqrt(L)Y^(-1/6))=o(1). For g=1_A each contributing pair (n,i) maps to (N,i) with N=n+i∈B_p, by the endpoint choice in J'. For g=f≥0, all pairs (N,i) with N∈B_p and each i∈I0 occur in the sum, possibly along with extra N outside J, which only increases the upper bound. Combining (5),(6),(9), uniformly for the same good p,

    avg_{N∈B_p} #{i∈I0:N−i∈A} ≥(.2008+δ−o(1))m0,      (10)
    avg_{N∈B_p} Σ_{i∈I0} f(N−i) ≤(1/36+o(1))m0.        (11)

In (11) f is defined for all complements in J_ext. These are not prime AP asymptotics, nor estimates from averaging over owner residues. The residue 3 mod p is fixed.

## 5. Typical full owner counts at ordinary heights, before peeling

This section averages *deterministically over integers N* and then transfers by disjointness of the owner progressions, not by a probabilistic prime model. For each q∈Q and residue a modulo q let n_q(a)=#{i∈I0:i≡a mod q} and

    D_q=Σ_a(n_q(a)−m0/q)²=(1/q)Σ_{a=1}^{q−1}|Σ_{i∈I0}e(ai/q)|². (12)

Apply MV's theorem (1.4) to the indicator coefficients of I0 on [1,ceil Y]. In a dyadic band v<q≤2v, restricted to Q, summation yields
    Σ_q D_q ≤ (ceil Y+4v²)m0/v.
Sum the dyadic bounds starting from sqrt Y, using a final truncated band if necessary. The geometric sums show
    Σ_{q∈Q} D_q ≪m0(sqrt Y+U)=O(m0 U).                (13)

Fix ε=.01. Call a residue atypical when |n_q(a)−m0/q|>εm0/q. Chebyshev's deterministic counting bound and the inequality |d|≤d²/(εm0/q) for atypical deviations d imply the following *owner-incidence* bound, rather than merely a bound on atypical residue cardinality:

    Σ_{a atypical} n_q(a)
      ≤ (m0/q) · D_q/(εm0/q)² + D_q/(εm0/q)
      = (ε^(-2)+ε^(-1))D_q q/m0.                   (14)

The estimate handles both upper and lower deviations; neither is thrown away. For even N in J, each residue modulo odd q has frequency ≤1/q+O(1/H) by exact floor counting. Thus if A_bad(N)=Σ_{q∈Q, N mod q atypical} n_q(N mod q), (13),(14) imply

    avg_{even N∈J} A_bad(N) = O_ε(U),              (15)

since q≤U=o(H). Declare a height poor if A_bad(N)>m0/L. Counting from (15) gives at most O(H U L/m0)=O(H/L³) poor heights. The sets B_p are pairwise disjoint: a common height N would have pp'|N−3, impossible for distinct p,p'≥Y since 0<N−3<Y². Also |B_p|≥H/(3Y) for large Y. Therefore, apart from O(Y/L²) preceding primes p, poor heights form at most |B_p|/L of B_p. For such p use the trivial A_bad(N)≤3m0 (each N−i has at most three selected factors), to obtain

    avg_{N∈B_p} A_bad(N) ≤ m0/L+3m0/L = o(m0).       (16)

We retain exactly these primes together with the common good primes in §4. By ordinary PNT the preceding-prime interval contains (0.001+o(1))Y/L primes, and the combined exclusions O(Y^(2/3)+Y/L²) are o(Y/L). In particular the theorem is not vacuous.

For a typical q residue, set x_q=(L/Y)q(n_q−1); q n_q L/Y is within 1% of m0 L/Y→1, and the subtraction q L/Y≤L^(-4). Uniformly for all sufficiently large Y,

    .989 ≤ x_q ≤ (L/Y)q n_q ≤ 1.012.                 (17)

All normalizations here are based on the common labels I0, with conversion to P in §7.

## 6. Peeling and weighted deletion accounting — finite inequality

At any N, S(N) has every row power in T={prime powers ≤U}. Delete successively a nonempty power fiber of size ≤R within the current cohort, retire its indexing power, and stop when no such fiber remains. Every retired fiber stays empty under further deletions, so there are at most |T|≤floor U operations. At most RU≤Y/L³=o(m0) labels are deleted in total. Every retained label has ≥R other labels in C(N) at every dividing power. This does not require a lower bound on every individual starting set S(N); it works even if the final cohort is empty. The finite implication is the same peeling lemma formalized and audited in the prior cycle.

Every center from (10) belongs to S(N). At most RU of these can be lost by peeling. At most A_bad(N) further centers can have a selected atypical residue (one bad incidence suffices to count a lost center). Using (10),(16) then proves

    avg_{N∈B_p} |G_N| ≥.2008m0                      (18)

eventually, by the strict margin δ. The total selected-power missing-owner incidence sum satisfies the exact finite accounting bound

    Σ_{q∈Q} b_q = Σ_{j∈I0\C(N)} k_Q(N−j)
      ≤ Σ_{i∈I0} f(N−i) + 3RU.                    (19)

The equality follows by incidence reversal. Labels outside S(N) contribute exactly the first sum, and those peeled from S(N) each contribute at most three. Hence (11) gives

    avg_{N∈B_p} Σ_q b_q ≤ (1/36+o(1))m0.           (20)

For q selected by a retained center let d_q=(L/Y)q b_q≥0. Its internal other-owner count satisfies x'_q(Y)=(L/Y)q(n_q^C−1)=x_q−d_q≥0. Consequently its product with the paired r satisfies

    (x_q−d_q)(x_r−d_r) ≥ x_q x_r−x_r d_q−x_q d_r.   (21)

This follows by expanding and dropping d_q d_r≥0; no independence or sign cancellation is assumed. Group the two loss terms over all selected q factors in (21). If a center selects q, it belongs to the full owner fiber of q, so the number of such centers is at most n_q, regardless of its paired factor. If q is selected at all it is typical; the paired factor is typical too, so x_r≤1.012 by (17). In that case

    n_q d_q = (L/Y)q n_q b_q ≤1.012 b_q.

It follows that V_Y(N), defined as in (1) but normalized by Y,L, obeys the following pointwise finite inequality and upper bound:

    V_Y(N) ≥ .989² |G_N| − 1.012² Σ_{q∈Q} b_q,
    0≤V_Y(N)≤1.012² m0.                           (22)

This is the essential weighted transfer: it bounds the harm of losing actual nonsmooth owners and peeling, not merely the number of centers removed. The hypothesis needed on typical owner weights is the *upper bound on q n_q L/Y*, not just on q(n_q−1)L/Y; (17) supplies both. The inequality is valid at all heights N and for any order of peeling, even if the RHS is negative. Internal other-owner weights are by definition at most the corresponding full weights. Combining (18),(20),(22) gives

    avg_{N∈B_p} V_Y(N)/m0
       ≥ .989²·.2008−1.012²/36−o(1)
       = 1889530339/11250000000−o(1)
       > .1679−o(1).                             (23)

## 7. Conversion, sector, privacy and genuine wedges

Exactly V_P(N)=(Y log P/(P L))² V_Y(N). Since P∈[Y,1.002Y], uniformly log P/L≥1, and m0/m≥1/1.002−o(1) by ordinary PNT. For the lower bound in (23) we may therefore use

    avg V_P(N)/m ≥ .1679/(1.002)^3−o(1)>.166,
    V_P(N)/m ≤1.027

eventually (using 1.012²=1.024144, m0/m≤1 and log P/L=1+o(1) for the upper bound). If a fraction θ of B_p has V_P>.16m, its mean is at most .16+(1.027−.16)θ. The strictly greater mean .166 forces θ>.006/.867>1/200. The inequality is strict and independent of choice of peeling order. This proves (2),(3).

For actual sector and full rank cover, N∈J and P≤1.002Y imply P^(5/3)≤N≤P^(42/25) for large Y. For every N∈B_p, h=(N−3)/p is a positive odd integer with 1<h<p: indeed h≪Y^(2/3). Thus N−3=ph is composite smooth with largest prime factor p, and the actual label 3 is a full earliest-owner record for every odd prime rank s<P, since s≤p and 3≤s. Modulus p is private in the full label set I={odd primes i≤P}: two different such labels have even nonzero difference, so sharing p would force a difference at least 2p>P. The factor row at 3 is not part of S(N), since p>U. No conclusion from the existence of this rank record to actual FirstFailure is taken. This deliberately separates the earliest-owner rank constraint from the other real constraints imposed by BadFamily.

For each i∈G_N, q_i,r_i>sqrt(Y)>sqrt(P/2); the sets of other owners in C(N) at these primes are disjoint: otherwise q_i r_i divides the even nonzero difference i−j, so |i−j|≥2q_ir_i>2Y>P. Thus each product of the internal other-owner counts describes actual ordered distinct-label witnesses, not an overcount from using the same witness twice. All are in the same internally robust smooth cohort, and all prime-power fibers of each row there have ≥R other labels in that cohort. The full-label normalization m and P in (1) is genuine, even though the cohort is a subset of I0⊆I.

## 8. Scope, first surviving lock, Lean and references

This supplies a strict obstruction to upper bounds ≤.16m on (1) over the domain satisfying the full earliest-owner rank cover and permitting any internally smooth deletion-robust cohort. In particular, the current sieve lane's necessary bound >.15245479m cannot be contradicted by such a generic upper bound merely from the above rank and robustness restrictions. It remains possible that a stronger restriction peculiar to a genuine BadFamily forces a different estimate; the present theorem does not assert that any of our heights satisfy that restriction. In particular the whole internal cohort was not proved near-full: requiring *near-full smooth coverage across every real label*, or an explicit global coupling of deficits to private witnesses, is the first surviving lock on this direction. No proof of Goldbach or hypothesis-free bound on the actual BadFamily domain is claimed. Nor does this prove anything about Lemma Ω.

The finite inequalities (19),(21),(22) reduce to counting and real arithmetic; (19) requires exact incidence accounting and actual removal. Existing prior-cycle Lean peeling supplies only the core lemma, not the analytic ingredients. A future Lean task can formalize weighted deletion via finite sums and grouping by selected prime, before connecting MV (whose formalization is not claimed here). The companion numerical checker verifies the finite arithmetic inequalities and rational constants, and uses relaxed small test parameters because asymptotic U=Y/log^5Y is below sqrt(Y) at ordinary computable Y. It does not certify the asymptotic theorem or provide its starting threshold. All mathematical references and hypotheses are explicit above; no cited recent preprint is a dependency.

**Bibliographic coverage matrix:** ordinary PNT/reciprocal weights (Zagier; §2 and §4 proof), unweighted additive large sieve (Montgomery–Vaughan, exact separation/support hypotheses, §§4–5), finite core peeling (prior Lean and §6), weighted incidence deletion (new §6), full rank/private earliest row (previous cycle and §7). No moving-target Hughes theorem, EH, AP asymptotic, or synthetic random model. Remaining: near-full smooth coverage or a cross-row coupling using actual BadFamily/FirstFailure semantics; requiring these is not implied by the rank-cover theorem.

**Numerical checker result (2027-01-02):** `python goldbach_poly12_check.py` completed with exit 0. Exact grid numerator 407848111127, certified reciprocal lower .20083763581041358, weighted coefficient .16795825235555556. Actual prime labels and owner-3 heights with relaxed U=Y/2 and R=1,2: Y=1000, 12 sampled heights (cores with double-high centers empty); Y=3000, 26 heights, 15 nonempty weighted checks, 180 centers; Y=10000, 58 heights, 58 nonempty weighted checks, 3599 centers. All 73 nonempty weighted checks had actual positive full-to-internal weight loss and passed the exact integer incidence, disjointness, peeling and product-deletion inequalities. At these finite scales we deliberately use the actual minimum and maximum integer-scaled owner weights rather than asymptotic constants.
