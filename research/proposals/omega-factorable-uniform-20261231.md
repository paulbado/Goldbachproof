# Lemma Ω: factorable-tail improvement and a simultaneous moving-cutoff exceptional set

- **Author (lane):** ChatGPT analytical/harmonic, PI Idriss Olivier Bado. Independent from sprint paid lanes.
- **Date:** 31 December 2026 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Task ID:** issue #1 / Lemma Ω / large-modulus prime incidence. Existing sprint research branch, since the previous local Ω note is there. Latest relevant sources: `24a15570d104e3f465c115c1d6c56f4355d83747`, `3c67c599581516b28da683e6ef2a929962356265`, `d064488ee4a50143489b4349c3a786313fb71173`, main Proposition F v3 `1189a8bfe1d13819d3fd810ac5a9c125089bd5db` (PR #6). Searches for simultaneous-cutoff / factorable-tail Ω results found no corresponding recent note. Coordinator reviewed issue #1 and current sprint workflow separately.
- **Status:** proved partial asymptotic result, not pointwise Ω, not Mur II or Goldbach closure. Independent recalculation/audit of Proposition F in the high-tail regime only; NEW application of its stronger profile to Ω, and a simultaneous exceptional set for all cutoffs P (rather than one exceptional set per P). No claim for unreviewed ranges of F.
- **Assumptions/dependencies:** Iwaniec 1980 Theorem 1, Mertens and PNT, Poisson summation and Mellin separation, Weil–Estermann and second-derivative exponential integral estimate as in audited H++ (§§2–4,9 of main docs/hooley-large-residue.md), endpoint switch in d064488e (for q→P), Montgomery–Vaughan 1973 additive large sieve in dual and forward forms (Thm 1 Eq 1.4 and §2). All asymptotic; no effective threshold computed. No fixed-residue or fixed-shift theorem transplanted to moving N.

## Statement

Write L=log P, K=log_P N, m=pi(P)-1 and n_N(q)=#{odd primes ell<=P:q|(N-ell)}. For theta in (.5,1), put

    R_theta(P,N)=sum_(sqrt(P)<q<=P^theta, q prime) log q n_N(q),
    R_1(P,N)=sum_(sqrt(P)<q<=P, q prime) log q n_N(q).

For every fixed 0<epsilon<=1/3, uniformly over eligible even N, 5/3<=K<=2-epsilon:

1. The sufficient target for Ω with eta=.002 improves from R_.911<=.412P to

       R_.9076(P,N) <= .4086 P.                                    (A)

   More generally the following height-adaptive cutoffs suffice with R_theta<=(theta-.5+.001)P:

| K band | theta | certified lower G_F | local power 2theta−1 |
|---|---:|---:|---:|
| [5/3,1.7] | .9076 | .00353193 | .8152 |
| [1.7,1.75] | .9052 | .00343171 | .8104 |
| [1.75,1.85] | .9021 | .00374183 | .8042 |
| [1.85,1.9] | .8974 | .00392332 | .7948 |
| [1.9,1.95] | .8958 | .00369581 | .7916 |
| [1.95,2] | .8948 | .00395878 | .7896 |

   The last column gives a new scale for the fixed-P local almost-all theorem (interval length at least P^(2theta−1) log^(2+B)P for each fixed B>0), improving .822 at the first band and .800 at the last band.

2. **A common exceptional set across all P.** Let X tend to infinity, and I be an arbitrary interval of M consecutive even heights inside [X,2X]. There exists E_X(I), independent of the choice of P, with

       #E_X(I) <<_epsilon ( M X^(-1/(2-epsilon)) + X^.48912 ) (log X)^2,   (B)

   such that for every even N in I outside E_X(I) and **every real P** with N^(1/(2-epsilon))<=P<=N^(3/5),

       R_1(P,N) <= (K−.5−.002) P .                                  (C)

   Thus (C) holds simultaneously for all admissible prime cutoffs too. In every such I with M>=X^.48912(log X)^(2+B), the exceptional *fraction* tends to zero with O((log X)^(-B)). Across the full dyadic height interval the count is O((X^(1−1/(2−epsilon))+X^.48912)log²X), in particular O(X^.5 log²X). This is not a bound on the number of counterexamples to binary Goldbach; it is a bound for failures of a specific weighted incidence estimate in the specified height band. It does not say the exceptional set is empty.

## Proof or derivation

### 1. Primary-source check and explicit re-derivation of the factorable tail

Iwaniec, *A new form of the error term in the linear sieve*, Acta Arith. 37 (1980), 307–320, DOI 10.4064/aa-37-1-307-320, [primary scan, pp.308–309](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=2). Theorem 1, (7)–(9), actually allows arbitrary M,N>1 with D=MN and z<=sqrt(D), finitely many separated coefficient pairs bounded by 1, independent of A, and the additional support mn squarefree and dividing the sifting primorial. The error tends to O(sieve-epsilon) as D→infty at fixed sieve-epsilon and dimension constants. The linear sieve function at s=log D/log z=2 is e^gamma. Read also its factorization step in §2, Lemma 1 p.312 ([primary scan](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=4)): the inductive partition of an admissible tuple uses D_1...D_(j−1)D_j²<=D, hence one of the two products can accommodate D_j. This is the source of the arbitrarily prescribed support product, not an assumed decomposition of an arbitrary Selberg weight. Theorem 1 already incorporates the small-level rescaling in its proof, so no D^(1+o(1)) inflation is to be added.

Our dictionary: their M,N are here R,S, NOT the moving even height N. For each prime q~Q=P^t, omit q|N at total weight <=log N. Sift the finite sets of odd integers ell≡N mod q inside level intervals of a smooth unimodal W(ell/P)>=1_[0,1], integral <=1+delta_w. For d odd with all factors <=z=sqrt D<Q, density omega(d)=1; more generally choose omega(p^a)=1 for every odd p. The dimension-1 condition (1) follows uniformly from Mertens, and the prime-power condition (2) follows from sum_(p>=w)1/(p(p−1))<=1/(ceil(w)−1)≪1/log(3w). Uniformity in N, q and the choice/position of level intervals follows from exact CRT. One can take X_y=(length of level interval)/(2q) for each; the remainder formula is exact. Layer cake with the *same* Iwaniec coefficients on every level interval gives a smooth remainder for W, and main term 2 integral(W) P/(q log D). Its sieve-epsilon error has the same order of limits as Theorem 1; first P→∞, then sieve-epsilon, delta_w→0. The discarded actual prime labels ell<=z contribute <=z log N after summing over q, not Qz. The weighted dyadic main sum is (2/lambda+o(1))P log 2/L if D=P^lambda.

Write R=P^rho, S=P^sigma, rho+sigma=lambda. Each separated coefficient pair is supported on r<=R, s<=S, with rs odd squarefree. Their remainders split into r~R0,s~S0, E=R0 S0, and truncated 0<|h|<=H=O(E Q P^(xi−1)), discarding negligible blocks as in H++ §§2,9. CRT gives the exact phase (-1)^h e(h n inverse(rs)/q), where n=N/2. The Mellin weight in h,rs,q splits into twists in h,r,s,q; its L1 factor is O(P/EQ) times P^(O(xi)) uniformly. All log and divisor factors below absorbed into P^(o(1)+O(xi)).

For each separated dyadic term use Cauchy–Schwarz over (q,s):

    T=sum_(q,s) beta_q delta_s X_(q,s),
    X_(q,s)=1_((q,s)=1) sum_(r,(r,qs)=1) gamma_r sum_h nu_h e(hn inverse(rs)/q).
    |T|² <= O(Q S0 L²) sum_(q,s) w(q/Q) 1_(s~S0) |X_(q,s)|².

Extending q from primes to all positive integers in this nonnegative square loses no phase condition. Expand. Write r1=gu,r2=gv, m=guv, k=h1 v−h2 u, M0=ms. Since (s,r1r2)=1 and r_i are squarefree, M0 is squarefree. The phase reduces to e(nk inverse(M0)/q), with (q,M0)=1. The number of diagonal k=0 tuples is O(R0 H log P): for each g, u,v comparable to R0/g, the h solutions are h1=u j, h2=v j with at most O(Hg/R0) nonzero integers j. The q,s sum for a diagonal tuple is O(Q S0).

Off-diagonal reciprocity gives phase e(−nk inverse(q)/M0 + nk/(M0 q)). For fixed s define V=1+|nk|/(M0 Q). If 2rho+sigma+t<K by a fixed margin, V is a positive power uniformly for every k≠0, since M0<=8R0²S0. In the Poisson completion modulo M0 of the q-sum, the zero frequency is O_A(Q V^(-A)) before the factor of the Ramanujan sum/M0. The phase has no stationary point there. Nonzero frequencies |j|<=J=O(M0 V/Q) are the only significant ones (arbitrary integration by parts outside; can enlarge by fixed constants since V exceeds P^xi). The uniform second derivative bound for the archimedean transform is O(Q V^(-1/2)). The Weil–Estermann bound and the exact inequality

    sum_(1<=j<=J) sqrt((nk,j,M0))
      <= sum_(d|(nk,M0)) sqrt(d) floor(J/d) <= J tau(M0)

give a total O(P^o(1) sqrt(M0 V)), including the case floor(J)=0 (no nonzero terms). This is O(P^o(1) sqrt(n |k|/Q)). Unlike a bound which replaces gcd by (nk,M0) before summing j, no additional gcd factor remains. Because |k|<=O(H R0/g)<=O(H R0), the q-sum is at most O(P^o(1) sqrt(N H R0/Q)). Sum over s trivially (factor S0), and over O(R0²H²) tuples.

Multiplying the resulting CS estimates by P/(EQ), inserting H=O(EQP^(xi−1)), gives the two block terms

    P^(o(1)+O(xi)) ( P^(1/2) Q^(1/2) S0^(1/2)
                         + Q^(1/2) E^(5/4) R0^(1/4) (N/P)^(1/4) ).

They increase with R0,S0, so the same global R,S work for every dyad. This explicitly checks the coprimality and diagonal and off-diagonal steps of F in the tail; the h cutoff H may be <1 only in already negligible blocks.

For t in any compact subset of [.8948,1), choose

    lambda=(6−K−3t)/6 − tau,  sigma=1−t−tau,  rho=lambda−sigma,

where tau>0 smaller than the distance to t=1 and fixed while P→∞. Then rho=t/2−K/6>0, sigma>0; the diagonal power is 1−tau/2, and the off-diagonal power is 1−5tau/4, since 5lambda+rho=5−K−2t−5tau. The completed zero-frequency condition has margin

    K−(2rho+sigma+t)=4K/3−1−t+tau>=2/9.

Thus the remainders have a uniform power saving for t,K in compact ranges, with xi sufficiently small. This independently checks the F profile actually needed here, with no need for its other piece. Letting tau decrease after the P limit yields

    C_F(K,t)=12/(6−K−3t)

as the integrated weighted single-high density upper bound on compact subintervals. More precisely, sum the dyadic estimates for t in [theta,1−xi0] with these uniform margins (or finite parameter rectangles as in d064488e); then let tau→0 and xi0→0. The earlier q→P endpoint switch in d064488e, involving v=(N−ell)/q and two-form Selberg with level P^(epsilon/8), is unchanged: its remainder is O(P^(1−5epsilon/8)log^C P) for xi0<=epsilon/8 and its main term is O_epsilon(xi0 P)+o(P) in weighted normalization. It does not depend on F. Therefore for theta>=.8948,

    sum_(P^theta<q<=P) log q n_N(q)
       <= [ integral_theta^1 C_F(K,t) dt + o_epsilon(1)] P
       = [ 4 log((6−K−3theta)/(3−K)) + o_epsilon(1)] P.          (1)

The o(1) is uniform over all eligible heights; formally use epsilon0 tolerances and the sequence of compact and endpoint limits as in d064488e. All lengths P in the argument may be real, since labels use ell<=floor(P) and the dyadic analytic scales and weights depend only on real P. No assertion of fixed P pointwise R_theta is inferred from (1).

### 2. Exact cutoff computations

For each fixed theta, write G_F(K)=K−theta−4log[(6−K−3theta)/(3−K)]. Its derivative is 1−12(1−theta)/[(3−K)(6−K−3theta)], decreasing as K increases on [5/3,2]. Hence G_F is concave; to lower bound on a closed band suffice to check both endpoint values. With x=3(1−theta)/(3−K) in (0,1), upper bound log(1+x) by its seven-term alternating partial sum. Every lower bound in the table is thereby a rational inequality (see companion code); at fixed theta=.9076 the full interval minimum exceeds .0035, certified from K=5/3 and K=2. Combining (1) with R_theta<=(theta−.5+.001)P gives a strict asymptotic surplus beyond eta=.002. The fixed-P dual additive LS in 3c67c599, with cutoff theta in place of .911, supplies exceptional count O((M+P^(2theta))L²/P) and hence the stated local scales. This alone is not a simultaneous-in-P result.

### 3. A single exceptional set handles all P — new grid lemma

Choose theta=.9076 and delta=1/10000 (fixed). Across X<=N<=2X all eligible P lie inside

    U=X^(1/(2−epsilon)),  V=(2X)^(3/5).

Take geometric grid P_j=U(1+delta)^j for every j>=0 with P_j<=V, and P'_j=(1+delta)P_j. Define the *enlarged* comparison sum

    T_j(N)=sum_(sqrt(P_j)<q<=(P'_j)^theta, q prime) log q
                      #{odd prime ell<=P'_j:q|(N−ell)}.

For every real P with P_j<=P<=P'_j, positivity gives R_theta(P,N)<=T_j(N): lower q endpoint is decreased, upper q endpoint and the full prime-label set are increased. This does not assume any continuity in N or P, or small prime gaps. If R_theta(P,N)>(theta−.5+.001)P, then

    T_j(N)>(theta−.5+.001)P_j,
    (theta−.5+.001)/(1+delta)−(theta−.5) > .0009.             (2)

Now T_j has the same Fourier identity as in 3c67c599. With m_j=pi(P'_j)−1, its constant mode is

    mu_j=m_j sum_(sqrt(P_j)<q<=(P'_j)^theta) log q/q
        = (theta−.5+o(1)) P'_j,

uniform as U→∞, by PNT and sum_(q<=y)log q/q=log y+O(1), since log(P'_j/P_j)=log(1+delta) is fixed. Equations (2) and this asymptotic imply for all sufficiently large X that a failure in a grid cell forces |T_j−mu_j|>.0005 P'_j.

For any I of M consecutive even heights, the nonconstant Fourier frequencies 2a/q are reduced, distinct, circularly spaced by at least (P'_j)^(-2theta); additive LS dual gives M+(P'_j)^(2theta) times coefficient energy. To bound the latter split q into dyadic blocks (Q,2Q] with Q>=sqrt(P_j); forward additive LS on the odd-prime row coefficients gives sum|F(a/q)|²<=(P'_j+4Q²)m_j. Multiply by (log P'_j)^2/Q² to obtain <=(5+delta)m_j(log P'_j)^2 per dyad. Sum the O(log P'_j) dyads; dual LS and Chebyshev therefore give

    #{N in I: |T_j−mu_j|>.0005P'_j}
       << (M+(P'_j)^(2theta)) (log P'_j)^2/P'_j.            (3)

Only prime labels <=P'_j and odd height indexing were used. This also works for grid cell endpoints whose K is outside the eligible band, since (3) is a Fourier statement with no height restrictions; (1) is applied only to the actual admissible pair.

Define E_X(I) as the union of the exceptional sets in (3). **Do not multiply the worst bound by the number of grid points.** Sum the geometric series directly:

    sum_j M/P'_j <<_delta M/U,
    sum_j (P'_j)^(2theta−1) <<_(delta,theta) V^(2theta−1).

Since 2theta−1=.8152>0 and .8152*(3/5)=.48912, and logs are at most O(log X), this proves (B). Outside this single union, for every eligible P its corresponding cell has no violation, so (A) holds for all of them, and (1) transports to (C). The statement for intervals of length at least the displayed scale follows by division by M; first term U^-1(log X)^2 decays faster than every fixed log power. No independence between grid exceptions is assumed. No possibility of persistent exceptional heights is excluded.

## Verification and source map

- Iwaniec primary proof audit in §1 above; the crucial dependence of the separated weights on M,N,epsilon only and squarefree support (9) are explicitly used for the layer-cake and CS. The argument is a fresh tail-only derivation and transfer of Claude F, not an independent new claim of F as a whole.
- Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, DOI 10.1112/S0025579300004708, [primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Theorem 1 (1.4), §2 (2.3), duality. The maximum-frequency separation is for actual real Fourier fractions; not a max-residue BV assertion. Theorem and §2 duality/expansion (2.3), (2.5) were reopened in this cycle, confirming the interval-start-uniform bound. Dependencies as audited in 3c67c599.
- Endpoint switch depends on the explicit uniform-in-moving-N argument in d064488e, not merely the integrability of the profile. No transfer from Hughes fixed shifts, Elliott–Halberstam, or conjectured asymptotics.
- Companion `omega-factorable-uniform-20261231.py` (commit `d812fcbf7b1b4ed68c4c71bdd882041cded5029a`) checks all rational endpoint margins, exact power constraints on a dense rational mesh (proof algebraic for the whole interval), 2000 randomized CRT phase trials, and finite enlarged-grid inclusions on actual prime labels. Finite tests are consistency checks only. Lean/lake unavailable; no Lean certification.
- Coverage: sieve/factorable tail and harmonic maximal-in-cutoff transfer covered; complement high-pair deficit, joint low factorial constraints, pointwise dispersion and removal of the remaining exceptional set are still separate unresolved locks. No paid API calls, reruns, workflow/limits changes, or main edits.

## First unsupported estimate / gaps and next action

The first unsupported estimate is now the pointwise R_.9076<=.4086P uniformly at *every* admissible N,P, or an arithmetic argument proving that potential Mur II bad heights cannot belong to E_X(I). The new common exceptional set is substantially stronger in quantifier order than one-P-at-a-time almost-all estimates, but it can contain isolated heights for all X. No reasoning from low density, finite verification, or agreement of model lanes can remove them.

## Addendum: every prescribed polynomial-step progression, and prior-prime residue progressions

Source for this extension: `50f1a73faffbf99a466d36d3f79d3fd2c6f79220` (same cycle). The preceding dual-LS estimates extend to every prescribed progression N=N0+2bn, n in an interval of M consecutive integers, with b positive and <=P^C for fixed C in the fixed-P theorem, or <=X^C for fixed C in (B). They are uniform in b and N0 with those restrictions; there is no union across all progressions.

Indeed first remove prime q dividing b. Their total contribution to either R_theta or a grid-enlarged T_j is bounded, pointwise independently of N0, by

    sum_(q|b, q>sqrt(P_j)) log q (P'_j/q+1)
       <= (P'_j/sqrt(P_j)+1) log b
       <<_C sqrt(P'_j) log P'_j = o(P'_j).

The fixed-P version takes P'_j=P_j=P. Their removed constant mode is also o(P'_j) by the same bound. For all remaining q, the Fourier frequencies 2b a/q are still reduced and distinct modulo 1 (because q is odd and q does not divide b), so retain the very same circular spacing lower bound. Constant factors e(aN0/q) in the coefficient do not affect its energy. The proof of (3) now applies, with the removed terms absorbed in the fixed positive threshold margin (2). For fixed-P R_theta use its original margin .001 before the tail transfer. Summing the identical geometric series in (B) gives that bound for M consecutive **progression terms** inside [X,2X]; no factor b appears on the right. The common exception set remains common to all eligible P on that prescribed progression.

For a concrete application, fix a prime p comparable to P (in particular the preceding prime, when P is prime). Every residue a mod p selects one progression of even N with step 2p, and on an interval of physical length comparable to P^K it contains Theta(P^(K−1)) terms. Suppose its height range is wholly in an eligible K band (or in a fixed-ratio interval with limiting height exponent in the interior of that band). Fixed-P adaptive bound from the table makes its exceptional fraction

    O( log² P (P^(-1) + P^(2theta−K)) ),

uniformly in the choice of a. In the third band theta=.9021, K>1.8042 by a fixed margin suffices; all later bands satisfy K>2theta as well. The smaller-K bands have no such guarantee from this calculation. For each fixed K0>1.8042 and K1<=2−epsilon, confinement to K in [K0,K1] yields some uniform power saving (using the table's finitely many bands; if a fixed-ratio interval straddles a band boundary, split it into the band subintervals, sum their exceptional counts, and use the global K0 margin). This supplies an actual-prime Ω almost-all statement in **every** specified preceding-prime residue at high height; it still does not eliminate any particular exceptional height. In the common-set version, arbitrary b<=X^C is allowed, but the theorem is about simultaneous cutoffs for one prescribed progression, not simultaneous progressions.

Exact frequency-spacing test in companion revision `2e6003c9af8157b77050f6be8ea95b94894ef6c8` passed for several nontrivial composite steps and prime denominator blocks, including steps divisible by denominators (removed before the test). The proof above is deterministic, not the finite test.
