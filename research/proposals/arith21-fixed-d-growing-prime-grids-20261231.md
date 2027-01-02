# Mur II — recurrent growing grids actually occur with canonical marks and any fixed growing prime residual

- **Author (lane):** ChatGPT arithmetic/combinatorics for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 21 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 head at cycle start 294d1aa02d15b06848aa3d87d70928c82425c2db. Read issue #1 latest 8264629442 and Claude #172/#173.
- **Task ID:** issue #1 / saturation-conditioned recurrence, follow arith18/19/20.
- **Status:** PROVED unconditional counter-obstruction to a generic fixed-shape upper on the count of genuinely prime, canonically marked, growing grids; NOT a counterexample to saturation-dependent estimates or Goldbach. No paid API/rerun/main modification.
- **Assumptions:** PNT only analytic theorem: A. Selberg, *An elementary proof of the prime-number theorem*, Annals 50 (1949), 305–313, [primary PDF](https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf), §1 Eqs. (1.1)–(1.2), limiting theorem in §4. Partial summation and uniform fixed-dilation PNT consequences are spelled out. Selberg square and Kővári–Sós–Turán counting inequality rederived fully below, no large-dimension sieve theorem.
- **Dependencies:** arith18 13b1601cc4ae58f1a3956cc5ba7721177717fa3b (genuine cycles, not growing grids); arith19 243a8f8b8e0b60e5c09e8dd693b1adaa562c8c90 (conditional short-bin packing); arith20 294d1aa02d15b06848aa3d87d70928c82425c2db (only local CRT survivors, not primality/canonical marks); sieve20 cc05fee6335c9145276dd3dc9e60b8d6f79edd0e (fixed-pattern Bonferroni upper). Does not use harmonic PD or deficit assumptions.

## Statement

Let P→∞ through odd primes, L=log P, gamma=4·10^(−22), fix gamma<beta<=.001 and any fixed t in [.82,.94], u=1.6−t. Put X=P^(5/3), R=P^t, r=s=floor(L^(1/3)), k=rs. Define B=ceil(L^3), A=ceil(L^(s+1)(log L)^s). For EVERY sufficiently large P and EVERY prime d in (P^beta,2P^beta], define U=P/(dR). Such d exist by PNT.

There is an even N∈[X,2X] and a fixed pattern of r left offsets h_i, 0=h_1<...<h_r<=A, and s distinct right primes R<v_1<...<v_s<=2R with v_s−v_1<=B such that at least

    U exp(−(1+o(1)) k log L) = P^(1−t−beta−o(1))

distinct integer anchors x realize all k simultaneous PRIME labels

    ell_ij(x)=N−d (x+h_i) v_j,  3<=ell_ij(x)<=P,

and each edge is a genuine exact double row with canonical top12 marks:
- x+h_i=q_i M_i, where P^u<q_i<=P^(u+.0001) is prime, M_i product of twelve prime factors (multiplicity allowed) all in (P^.0048,P^.0063] and >d;
- N−ell=q_i v_j · (d M_i) has exactly two distinct high prime factors >sqrt P; the top12 factors of cofactor dM_i are exactly M_i, residual d as prescribed;
- .0004<=log_P(d M_i)<=.147, P^gamma<d<=(d M_i)^.025, each canonical mark >P^gamma, v_j<=P^.945 eventually.
- All labels in each grid, and across anchors, are distinct; q_i distinct within each grid. gcd(N,d prod v_j)=1.

The anchors lie in an interval of length <=2U+O(1). The o(1) constants are uniform in d in its specified dyad (t,beta fixed). This has the exact geometry needed in arith19, with even tighter left diameter A <= L^(2s+1)+1 eventually. In particular t=.94,beta=.001 gives recurrence exponent .059, above each of the arith19 required exponents .001325,.046325,.051325. No saturation is hypothesized or inferred.

## Proof or derivation

### 1. Many genuine rows with prescribed d in one right dyad

For every q prime in (P^u,P^(u+.0001)], v prime in (R,2R], and ordered 11-tuple of primes z_i in (P^.00550,P^.00551], put M_0=prod z_i, T=X/(d q v M_0). Choose p_* prime in (T,(2−P/X)T]. Then n=dqvM_0p_*∈(X,2X−P], all odd.

The lower and upper limiting exponents for T are, respectively,
    5/3−.001−(u+.0001)−t−11*.00551=.004956666...,
    5/3−u−t−11*.00550=.006166666....
Factors 2 in d and v cost O(1/L) in these exponents. Thus uniformly T≥P^.0048 and p_*<=P^.0063 for all large P. All twelve canonical marks exceed d (beta<=.001), and q<v since u+.0001<t throughout the stated range. Cofactor w=log_P(n/(q v)) lies in [.0665666...−log_P 2,.0666666...+log_P 2], strictly inside (.0004,.147); .025w>.001+log_P2 eventually. All high and roughness cutoffs follow.

PNT for prime counting on a fixed dilation gives #p_*≥T/(4L) uniformly: multiplier 2−P/X≥1.9 eventually, T≥P^.0048, log T<=L, so pi(1.9T)−pi(T)≥T/(4L) eventually with a threshold independent of T in that range. PNT and partial summation yield fixed power-band reciprocal limits log(b/a). In particular for q sum 1/q≥1/20000 eventually (min lower limit log(.7801/.78)>1/20000), and for each mark sum>=1/1200 (limit log(.00551/.00550)>1/1200). For the single ordinary v-dyad, PNT supplies #≥R/(2L), since t<=.94, hence sum 1/v≥1/(4L). No short-interval AP or moving N theorem used.

The number of tuples (q,v,z_1,...,z_11,p_*) is therefore at least X/(16d L²·20000·1200^11). Their resulting n have unique high primes q,v and residual d, and the twelve marks may be ordered at most 12! ways, so the set S of DISTINCT n satisfies

    |S|>=c0 X/(d L²),   c0=1/(16·20000·1200^11·12!).

For each n∈S and each odd prime ell<=P, N=n+ell is even and in [X,2X]. There are m>=P/(2L) such labels eventually and <=X even heights. Distinct n give distinct ell at a fixed height; each n has unique canonical representation, regardless of ordering of small marks. Averaging thus gives N at which the number of genuine rows e is

    e>=c0 P/(2d L³).                              (1)

Compared with arith18, one reciprocal dyadic cost L^(-1) has been deliberately paid for the right-cluster geometry; no positive density of N is asserted.

### 2. Elementary uniform bound on rough left integers

For an interval of H consecutive integers, set z=floor(P^gamma). The count of integers coprime to all primes <=z is O_gamma(H/L)+O(z^4), uniformly in interval location. Here is a self-contained Selberg square proof. Put G=sum_{n<=z}mu(n)^2/phi(n). For squarefree r<=z let y_r=mu(r)/(phi(r)G), and choose lambda_d=d sum_{d|r<=z}mu(r/d)y_r (only squarefree d). Möbius inversion gives y_r=sum_{r|d}lambda_d/d and lambda_1=sum mu(r)y_r=1. The square dominates the rough indicator (nonnegative elsewhere), and |lambda_d|<=z from |y_r|<=1. Summing gives
    rough count <= H sum_{d,e}lambda_d lambda_e/[d,e]+(sum|lambda_d|)^2
                = H/G + O(z^4),
using gcd(d,e)=sum_{r|d,e}phi(r). The squarefree count Q(x)>=floor(x)−sum_{b>=2}x/b²>=x/4−1 because sum_{b>=2}1/b²<=.75 (integral). Partial summation yields G>=sum mu²(n)/n >= (1/4)log z−O(1), proving the bound. This avoids unverified growing sieve dimension, or any short-interval prime theorem.

### 3. Growing genuine grids in much shorter boxes than earlier arith19

For the selected height make a simple bipartite graph of left a=q M, right primes v, edge n=N−ell=d a v. Distinct edges have distinct ell because d and canonical (q,v,M) are unique. Partition right dyad (R,2R] into integer bins of width B. In a bin starting b~R, possible left integers are in an interval of length
    <= P/(dR) + N B/(dR²)+O(1) <=2U+O(1)
since N<=2X, X B/(P R)=O(P^(2/3−t)L³)=o(1). Partition this left interval into subbins of width A. Let C_j denote number of rough left integers in subbin j (we only upper bound total over whole polynomial interval, not each short subbin). Since U>=P^(1−t−beta)/2, exponent at least .059, z^4=o(U/L). Section 2 gives sum C_j<<_gamma U/L; number of subbins O(U/A), U/A→∞ since log A=O(s log L)=o(L). Hölder gives
    sum_j C_j^(1−1/s) <<_gamma U/[A^(1/s) L^(1−1/s)].
Constants are uniform in s because exponents sum to one.

Within a box with C left and D right vertices and NO K_{r,s} (r=s), count s-element subsets of neighbors of the left vertices: sum binomial(deg,s)<=(r−1)binomial(D,s). For deg>=2s use binomial(deg,s)>=(deg/2)^s/s!, giving sum over such deg of deg^s<=2^s(r−1)D^s. Hölder proves
    e_free<=2s C+2(r−1)^(1/s) D C^(1−1/s).
This is the exact extremal count needed here, standard Kővári–Sós–Turán method. Primary reference: Kővári–Sós–Turán, [On a problem of K. Zarankiewicz](https://real.mtak.hu/110431/1/cm3110.pdf), Colloq. Math. 3 (1954), pp.50–57, Eq.(1.5) and §4 (square matrices; our rectangular inequality with explicit uniform constants is rederived). No dependence on fixed r,s assumed. Greedily remove all copies of K_{r,s} separately in each right-bin/left-subbin box until no copies remain.

Sum the first bound over O(R/B) right bins and all left subbins (per bin rough total O(U/L)). For the second bound sum D over right bins, at most pi(2R)<<R/L by PNT, then use Hölder as above. Since only ONE right dyad and ONE d, unlike original arith19, the total remainder is
    O_gamma(s P/(d B L) + (r−1)^(1/s) P/[d A^(1/s) L^(2−1/s)])
    = O_gamma(P/(d L^(11/3)) + P/(d L³ log L))
    = o(P/(d L³)).
Here A=L^(s+1)(log L)^s rounded up is sufficient, not L^(2s+1). By (1) at least e/2 edges eventually are removed into genuine edge-disjoint growing grids; their number >= c0 P/(4d L³ k). Every left a is within the same subbin, so left offsets <=A=P^o(1). If two a shared the same high q>sqrt P their difference would be a nonzero multiple of q, impossible. Each grid's all labels prime and distinct by edge construction. Other residual/exponent cuts verified in Section 1. Since every right prime occurs in a column of >=2 distinct labels, v cannot divide N; similarly d cannot divide N.

### 4. Pigeonhole yields almost independent-scale prime recurrence with canonical marks

A fixed right pattern is determined by smallest right prime (at most 3R choices) and s−1 integer offsets in [0,B]. Left relative offsets in [0,A] use r−1 choices. d is fixed, so inventory <=3R(B+1)^(s−1)(A+1)^(r−1). Thus some pattern occurs at least
    c0 U/[12 L³ k (B+1)^(s−1)(A+1)^(r−1)]
times. Identical anchor x would give identical edges, impossible by edge-disjointness. All labels across these grids are also distinct. Given the fixed v_1 and h_1=0, all anchors even lie in [(N−P)/(d v_1),(N−3)/(d v_1)] of length <=U. This is independent of the left subbin.

Finally (s−1)log(B+1)=O(s log L)=o(k log L), whereas
    (r−1)log(A+1)=(s−1)[(s+1)log L+s log log L+o(1)]
                  =(1+o(1)) k log L,
and log(L³k)=o(k log L). This proves the stated recurrence lower bound. The *coefficient 1* is new; fixed d and right dyad plus the tighter box size eliminate the old coefficient 2 in the shape inflation. Since k~L^(2/3), this is close to the independent-prime log-density scale in this growing regime, though the argument uses no heuristic independence.

## First unsupported estimate / gaps

None in the elementary conditional-free existence statement; thresholds not made effective and Lean unavailable. Selection of N by averaging has no link to the simultaneous saturation inequalities E log_P D>=K−.5−o(1) and b<=.31, and (1) may deliver only a vanishing fraction of prime labels. We must not infer that a saturated N exists. Our d is freely prescribed per experiment, not a distributional hypothesis on a saturated row cohort.

## Quantitative gain (or quantified obstruction)

For every fixed epsilon>0, a uniform generic upper O(U P^(−epsilon)) on recurrent grids is FALSE even if imposed on this exact geometry with growing r=s and with the full twelve canonical prime marks. In fact a claimed O(U exp(−(1+epsilon)k log L)) is also false. Existing sieve20 upper 6U exp(−(1/3+o(1))k log L) is consistent; positive improvement past coefficient 1 cannot be uniform without additional information. The 20 UTC local CRT obstruction is upgraded to genuinely prime labels and genuine canonical factorization simultaneously; arith18 only supplied repeated equal-residual cycles of bounded length. A fixed pattern U P^(-eps) contradiction route aimed at arith19's polynomial recurrence cannot close by canonical marks alone.

## Next action

Need an upper using actual global saturation deficits, not just admissibility, roughness, or existence of huge recurrent grids. Alternatively bound aggregate mass of prescribed d and all shapes under saturation or derive coupled constraints across inequivalent d/height profiles. This obstruction leaves room for a pattern-count gain between coefficient 1/3 and 1 and for stronger saturation-conditioned estimates; it does not exclude all sieves. Distinct-height PM/AM sprint profiles not identified with this single-height construction.

### Finite regression / source coverage

Ran exact Python rational exponent checks, 120 interval checks on the Selberg square identity (z=2..25, five positions), 127 randomly generated K_{s,s}-free finite graphs checking the precise KST bound. Found an actual canonical 12-mark 2×2 prime-label grid (toy deliberately outside asymptotic exponent cuts):
    P=10000000000000000000000
    N=7324219640871491179138427823682, d=3, M_1=M_2=5^12
    q=(100000000817,100000000819), v=(100000011341,100000011343)
    labels=(392968767812500089307,246484391615722745557,
            246484376199707120557,100000000000000089307).
All factors and labels certified prime by 64 recursively checked Lucas full-factorization certificates: for each p, verified p−1=prod q^e with earlier certified q, a^(p−1)=1 mod p and gcd(a^((p−1)/q)−1,p)=1 for every q, which forces order p−1 mod any prime divisor of p. SymPy only discovers factors and candidates; the exact integer checks certify primality. Factorint also gives 3·5^12·q·v, q,v>sqrt P and q<v. Finite toy verifies actual label/canonical identities, not the quantitative asymptotic statement or primality of P (P is a toy cutoff). Lean/lake absent. Primary PNT source §1 Eqs.1.1–1.2 and mathematical consequences audited. Rough counting and extremal graph methods derived here, not attributed to an unverified recent preprint.

