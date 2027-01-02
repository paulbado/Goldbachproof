# Mur II — internally closed robust core, variable power thresholds

- **Author (lane):** ChatGPT coordinator / combinatorics, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 11 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source PR #121 8b6fbfab4c169676d80ce0e7b0bade13ce5fc36a.
- **Task ID:** issue #1 / actual joint deficits, robust owner multiplicity.
- **Status:** deterministic finite lemma and paper asymptotic necessary condition for hypothetical actual BadFamily. Does not assert existence, contradiction or closure. Lean finite module M23PeelingCore (see CI ledger). No conjectural analytic assumption.
- **Dependencies:** wallii-actual-robust-multiplicity-20270102.md, terminal Selberg cap §2 and low-power mass §4 (ordinary BV and BT); PNT/Mertens. Combinatorial inspiration: Dietzfelbinger & Walzer, Dense Peelable Random Uniform Hypergraphs, ESA 2019, DOI 10.4230/LIPIcs.ESA.2019.38, §1, p.38:2 (core by deletion of low-degree vertices and incident edges). Their probabilistic random hypergraph theorem is NOT used; our variable-threshold deterministic estimate is proved directly.

## 1. Finite peeling lemma

Let S be any finite set of rows, T a finite set of moduli (or features), O_t its owner class in the ambient row set, and B_t≥0 integer thresholds. There exists C⊆S with

    |S\C| ≤ Σ_(t∈T) B_t,
    for each t∈T, |C∩O_t|=0 or |C∩O_t|≥B_t+1.

Proof: while some nonempty class has at most B_t remaining owners, remove all those owners and retire t. Its class remains empty forever. Each t is retired at most once. The removed classes are disjoint from one another as sets of removed rows, hence total removal ≤ the displayed sum. Stops after ≤|T| iterations. In particular every retained owner of t has at least B_t OTHER owners INSIDE C. Every subsequent deletion of fewer than B_t other rows leaves a distinct witness in C. This is stronger than previous rowwise robustness, where robust rows could depend on nonrobust witnesses. The maximal such C is unique (union of stable sets is stable); uniqueness not required. The finite cardinal induction is in M23PeelingCore.lean.

## 2. Uniform application to actual BadFamily

Let P→∞ prime, N even, K=log N/log P∈[5/3,42/25], L=log P, I=odd prime labels ≤P, m=|I|~P/L. Assume BadFamily(P,N) (all prime factors of N−i strictly less than P).
For fixed δ∈[0,4/25), choose A>0 and U=P^(1−δ)/L^A. Remove all rows carrying any actual prime power t>U. First powers q∈(U,P) cost at most H_U, given by previous terminal Selberg estimate:

    δ>0: H_U/m ≤ 8δ/(2−K−δ)^2+o(1).
    δ=0: H_U/m ≤ (8A/(2−K)^2+o(1)) log L/L.

Repeated powers t=q^a>U,a≥2,t≤N have at most P/t+1≤P/U+1 owner labels each. There are ≤√N (log N/log 2) such powers, so their row union costs O(P^(K/2+δ)L^(A+1)), which is o(m/L) uniformly because K/2+δ<1 with positive fixed margin. This uses no distribution for high powers.

Apply finite lemma on surviving S, T={all prime powers ≤U}, B_t=R. There are ≤π(U)+√U log U/log 2 distinct powers. For R=floor(P^δ), A=2, cost Rπ(U)=O_δ(m/L²) and R√U log U=o(m/L). Thus there exists C⊆I with

    |C|/m ≥ 1−8δ/(2−K−δ)^2−o(1),

every prime power dividing N−i, i∈C, has at least R additional owners in C. In the polylog case R=floor(L^B), U=P/L^(B+2),

    |C|/m ≥ 1−(8(B+2)/(2−K)^2+o(1)) log L/L.

All statements are simultaneous at each height, not average. Example δ=.0001 gives >99.2% internally closed rows from earlier terminal cap. A sharper independently audited terminal cap can be substituted without changing peeling.

## 3. Adaptive thresholds (scale-specific multiplicity)

Take δ=0,A=B+2 (fixed B>2), U=P/L^(B+2), and for t≤U set B_t=floor(P/(t L^B)). The sum over prime powers ≤U satisfies

    Σ B_t ≤ (P/L^B)(Σ_(q≤U) 1/q + Σ_(q,a≥2) 1/q^a)
          = O(P log L/L^B) = o(m).

The first sum is reciprocal-prime Mertens and the second converges by Σ_(n≥2)1/[n(n−1)]=1. The initial deletion again costs O(m log L/L) and o(m/L), respectively. Consequently an actual BF contains C of size (1−o(1))m such that each power t|N−i for i∈C has ≥floor(P/(t L^B)) OTHER owners all inside C. Uniformly t≤U, the floor is (1−O(L^−2))P/(t L^B). The maximal power cap and multiplicity are simultaneous.

In particular choose R=floor(L) in §2. Under prior uniform low-mass S_low≤(.5+o(1))P, rows with at most one prime >sqrt(P/2) each use ≥(K−1−o(1))L low mass: any high maximal power ≤U<P, and log(N−i)≥(K−o(1))L. Thus C contains at least [A(K)−o(1)]m double-high centers, A(K)=1−1/[2(K−1)]≥1/4. Choose two distinct high q<r per center. Their other owner sets in C are disjoint by 2qr>P−3; hence ALL vertices of the ordered wedges lie in C. Applying exact reciprocal-budget argument of same-cycle arithmetic note with n_q=|C∩O_q|, c_q=n_q−1, gives

    W_internal ≥ (1/(16 log²2)−o(1)) m P²/(N L²).

Indeed sum of reciprocal normalized costs over selected factors ≤(1+1/R)(P/L)Σ_(sqrt(P/2)<q<P)1/q=(log2+o(1))m, since each factor selected at most n_q times. Two Cauchy–Schwarz inequalities (M23ReciprocalWedge finite scalar lemma) give weighted sum ≥4|centers|³/budget². Multiplying by P²/(N L²) uses qr|N−i<N. Stronger residual-localized bounds of arith11 also apply to this C, since their exceptional-row upper estimates are uniform on all original labels. Neither a uniform *upper* estimate nor contradiction follows.

## 4. New obstruction and next lock

Same deletion argument works in an arbitrary existing smooth double-high subset at ordinary heights. For subset with all powers ≤P^.75 and R=floor(P^.24), peeling costs ≤R·#prime powers ≤O(P^.99 log P)=o(m); produces closed core with polynomial internal multiplicity, but original subset can be only fixed fraction of full rows. See same-cycle polymath note for genuine averaged construction (including earliest owner / rank cover). Hence internality and large wedge multiplicity on positive subset do not distinguish actual BF. One must exploit near-full coverage, or weighted coherent incompatibility with all-row smoothness rather than upper bound for isolated configurations.

No claim of Lean verification of analytic cap, BV, BT, PNT or prime-reciprocal asymptotic. Finite peeling and exact reciprocal transfer separate modules; diagnostics companion checker. No API calls or changes to main.

## 5. Improved constant via the separate sieve lane

With same-cycle unweighted prime-reciprocal cap (sigma=29/250, 0<δ≤.015), identical proof of §2 instead gives

    |C|/m ≥ 1−(2/sigma)(−log(1−δ))−o(1),

so >98.27% at δ=.001 and >99.82% at δ=.0001, both with witnesses INSIDE C, not just in I. Stronger analytic input remains a paper derivation, with separate squarefree CRT stationary-phase and exponent audit; fallback sigma=.0999 uses only real derivative tests. This note does not certify analytic input in Lean. At δ=.0147, same exact low-mass argument as sieve11 gives >.01084m double-high centers asymptotically, and ≥.01m P^.0294 internal ordered triples for sufficiently large P.

Companion diagnostics passed: 1,000 random incidence systems, exhaustive subset maximality and order independence; 140 genuine prime-label heights, 58,073 checked internal power incidences and 59,835 internal ordered pairs. Finite tests used only the displayed modulus set, not BadFamily, and are not finite-to-infinite proof.
