# Mur II: deterministic spectral parity packing of dominant residual primes

- Author (lane): ChatGPT harmonic/spectral + polymath specialist for PI Idriss Olivier Bado (no paid lane).
- Date: 2026-12-31 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint base beca88a3468b2506106cef089c173f434657570e (cross-lane referee), branch head 6b224689f6a4d3680605bcf3a7c0fcd2122a9fd5 rechecked before writing.
- Task: issue #1 / Wall II / actual short-path dependencies in complementary groups 10–12.
- Status: proved uniform deterministic spectral bound on parity-even closed walks, plus edge-disjoint packing of parity-odd genuine arithmetic cycles on the dominant-marked subset. Not an upper bound on actual marked edge mass, not closure of Omega or Wall II; no statistical independence of prime positions assumed.
- Dependencies: 54b48b960ce18eaacf363aba66efc1484e0b50e6 (high-groups short-cycle compression and PD(A) region mass); 322c6ec5c9194fb41b247755e3b1e6ad006cc4bd (complement groups); 919c5493060d11137aaa5b6a784070420e7f9a5d (PD residual factorial law); previous adaptive-cycle-gcd packing (only D, longer unequal products; we prove the different odd-valuation-marked constraint). Basic PNT only to compare exceptional o(P/log P) edges; spectral calculation is finite elementary.

## 1. Statement

Let P prime, N even, K=log_P N in [5/3,42/25], m=pi(P)-1. Use the high groups 10–12 of 54b48b9 with s=u+t>1.4925, t<=.9991, s<=K-delta, delta=1/3000, q,r distinct primes sqrt(P)<q<r<=P, u=log_P q,t=log_P r. In particular qr>P and each high incidence q*r|(N-ell), ell prime in [3,P], is unique per row and per edge. Edges have actual positive integer cofactors v=(N-ell)/(qr). We may include the narrow s gap omitted in the earlier spanner theorem; no use of that theorem's short-girth bound in the new packing.

Split into dyads Q<=q<2Q, R<=r<2R, Q,R powers of two, Q<=R. Put
    s0=log_P(QR), t0=log_P R, W=K-s0>=delta,
    alpha=4W/5, beta=min(alpha,1-t0), eps=1/10^6.
Retain ONLY edges with a prime p>P^alpha dividing v. Since v<=P^W and 2alpha>W, such p is unique and has valuation one; call it the dominant color of that edge.

For any subgraph of these genuine marked edges in a dyad, E positive edge count, let H_{2k} be the number of ordered closed walks of length 2k (including immediate backtracks), and H_{2k}^{even} the number with even total occurrences of every dominant color. For every integer k>=2,
    H_{2k}^{even}/H_{2k}
       <= (2k-1)!! * 4^(k-1) * QR * E^(1-2k) * P^((2-beta)(k-1)).       (1)
In particular, when E>=P^(1-eps),
    H_{2k}^{even}/H_{2k}
       <= (2k-1)!! * 4^(k-1)
          * P^[s0-1-(k-1)beta+(2k-1)eps].                             (2)

Choose k=1+max(1,ceil((s0-1+.005)/(beta-2eps))). Since beta>=4/15000, k<=2590. At the explicit astronomical threshold P>=2^(10^7), (2) is at most P^(-.0005). Hence more than 1-P^(-.0005) of ALL ordered closed walks of adaptive length 2k exhibit some dominant color with odd multiplicity. This proportion is in a single given actual graph, not a postulated law of row labels, and it is uniform over N and all subgraphs satisfying the edge threshold.

There exists a packing of edge-disjoint genuine simple cycles of lengths at most 5180 covering all but
    P^(999999/1000000) * (1+floor(log_2 P))^2 = o(m)                    (3)
of the marked edges in the high groups. Every packed cycle has at least one prime p>P^(.8W) with odd total valuation in its cofactor product. In particular its two alternating cofactor products differ, and its valuation mismatch D_C (sum of absolute prime-valuation differences weighted by log p) exceeds .8W log P. Thus a model in which only o(m) marked edges need deletion to realize even-cycle parity balance at these adaptive lengths is impossible whenever the marked actual field is of positive density.

In comparison with the earlier 14–52-cycle packing on the narrower D band, this covers the full retained high-group geometry but only the dominant-marked subset; it has longer adaptive cycle limits and a different quantitative property (spectral walk fraction and actual odd prime-valuation mismatch). At K=5/3 the limiting PD(A) expected mass of these marked edges is >.04875, certified below. This is a model mass, not a genuine arithmetic lower bound.

## 2. Arithmetic and spectral proof

### 2a. Local color degree bound (no prime asymptotic)

For a vertex a equal to q or r, each incident edge gives a distinct row ell in [3,P] with ell=N mod a. This gives total degree <=P/a+1. With dominant color p fixed, the same rows satisfy ell=N mod a*p, so the same-color degree is <=P/(a p)+1. The mark p is distinct from both q,r since W<.5 at the displayed threshold (indeed s>1.4925 gives W<=1.68-1.4925+log_P 4). Thus these are genuine integer divisibility constraints. Because a>=Q or R, beta<=alpha and beta<=1-t0, the total degrees are bounded by D_q=2P/Q, D_r=2P/R, and same-color degrees by D_{q,p}<=2P/(Q P^beta), D_{r,p}<=2P/(R P^beta). The +1 errors are included using both Q,R<=P^(1-beta). This floor is essential; cannot replace beta by alpha if t0+alpha>1.

Let B_p be the 0-1 rectangular adjacency matrix of the p-marked edges in the dyad; B=sum B_p. Use symmetric dilation
    A_p = [[0,B_p],[B_p^T,0]], A=sum A_p, V=sum A_p^2.
The row sum of V at a q-vertex is sum over its incident edges (q,r) of the p-color degree of r where p is that edge's mark. It is at most D_q*max_p D_{r,p}. Similarly for the r-side, so by nonnegativity and symmetry
    ||V||_op <= 4 P^2/(QR P^beta), tr V=2E.                            (4)
No randomness in B_p, V, or primes.

### 2b. Independent signs as a counting device, with self-contained moment argument

For independent symmetric +/-1 signs sigma_p, expectation of tr(sum sigma_p A_p)^(2k) is precisely H_{2k}^{even} by trace expansion, since any sign with odd multiplicity has expectation zero. Every coefficient tr(A_{p1}...A_{p_{2k}}) is nonnegative. Replace the signs by independent standard real Gaussians g_p (only an auxiliary exact average). Gaussian odd moments vanish and Gaussian even moments are >=1; consequently the Gaussian trace expectation is an upper bound.

Write X=sum g_p A_p. Gaussian integration by parts, valid for these polynomial functions, gives
    E_G tr(X^(2k))
      = sum_p sum_{j=0}^{2k-2} E_G tr(A_p X^j A_p X^(2k-2-j)).
For k>=2 diagonalize any fixed real symmetric X. The trace term is sum_i,l (A_p)_{i,l}^2 lambda_i^j lambda_l^(2k-2-j) in that eigenbasis. Its absolute value is bounded by sum_i,l (A_p)_{i,l}^2 [j/(2k-2) |lambda_i|^(2k-2) + (1-j/(2k-2)) |lambda_l|^(2k-2)] by weighted AM-GM, with endpoint terms interpreted directly. By symmetry of A_p this equals tr(A_p^2 X^(2k-2)). Thus
    E_G tr(X^(2k))
      <= (2k-1)||V||_op E_G tr(X^(2k-2)).
The base E_G tr X^2=tr V. Induction yields
    H_{2k}^{even} <= (2k-1)!! ||V||_op^(k-1) * 2E.                     (5)
This elementary matrix Gaussian moment argument (cf. Tropp, cited below) needs no matrix concentration hypotheses on the arithmetic.

Ordinary closed walks satisfy H_{2k}=tr(A^(2k))=2 tr((B B^T)^k). If the dyad has L left and M right vertices, ||B||_op>=E/sqrt(LM) by the all-ones vectors. Integer vertex counts L<=Q, M<=R give H_{2k}>=2(E^2/(QR))^k. Combine with (4),(5) to get (1), and use E>=P^(1-eps) for (2). All formulas count walks with multiplicity, not just injective cycles, so no inference from asymptotic homomorphism count to injective count is made.

### 2c. Effectivity and genuine cycle packing

The selected dyad has s0<=K-delta, t0<=.9991, W>=delta. Therefore beta>=min(.8/3000,.0009)=4/15000, and the chosen k satisfies 2<=k<=1+ceil(.685/(4/15000-2eps))=2590. The exponent in (2) is s0-1-(k-1)(beta-2eps)+eps<=-.004999.

For k<=2590, log((2k-1)!!*4^(k-1))<11*2590=28490, using log(5180)<9 and log4<2. At P>=2^(10^7), logP>(2/3)*10^7, hence .004499 logP>28490. The ratio is strictly less than P^(-.0005). This is a conservative sufficient threshold, no finite bridge.

A closed walk with at least one odd color count decomposes into simple cycles and length-two backtracks (split recursively at repeated vertices). Parity is additive over this decomposition; immediate backtracks contribute zero to each color parity. Therefore at least one simple cycle has an odd color count. For any color p>P^(.8W) its valuation on a marked edge is exactly the indicator of that edge's color, by uniqueness of the dominant prime and v<=P^W. Thus on that simple cycle the two alternating cofactor products have different p-valuation (their difference in valuations is odd), giving the stated log mismatch. In particular partitioning walks into simple cycles here does not depend on an assumption that random graph walks are usually simple.

Delete the edges of such a cycle and repeat in each dyad until E<P^(1-eps). Every step uses the same bound for the new subgraph and the fixed dyad beta/k. The remainder across at most (1+floor(log_2P))^2 dyads proves (3). Any deletion set meeting every eligible parity-odd simple cycle must remove at least E_initial minus the same bound, by applying the argument to its surviving graph; this is not a claimed equality of the packing number and transversal number.

## 3. Marked mass in the existing PD(A) model

At K=5/3 the verified complete interior cells of 54b48b9 have mass at least 21850566349422/10^14 with w=K-s>=delta. Given pair (u,t), the residual law in that abstract model is PD(w). By its first factorial measure dx/x on (0,w), the number of parts exceeding .8w (at most one) has expectation log(5/4), exactly its probability. Dyad-dependent W differs from w by at most log_P 4, uniformly; since w>=delta, the threshold .8W/w tends uniformly to .8, so the limiting probability of the mark is unchanged. Consequently the retained model marked mass is at least
    (21850566349422/10^14) log(5/4) > .04875.
The rational lower enclosure for log(5/4) uses four terms of 2*sum_{j>=0} (1/9)^(2j+1)/(2j+1). This is a direct first-marginal use of PD; no assumed common coloring model or arithmetic realization.

## 4. Precise barrier to short-cycle closure

The above estimate cannot establish o(m) by itself on automatically balanced cycles, even if spectral constants are optimized. The automatic integer criterion in a dyad, j P^[1-K+jW]<1, holds for fixed j with jW<K-1 (and enough P). If all genuine simple cycles through length 2k balance, then every closed walk of length 2k is color parity even, and (1) only yields
    E^(2k-1) <= (2k-1)!!*4^(k-1) P^[s0+(2-beta)(k-1)].
The resulting exponent is larger than 1 whenever kW<K-1, since
    s0-1-(k-1)beta >= K-1-kW >0
(using beta<=W). Even ideal beta=W cannot beat this strict automatic-balance threshold through this estimate. For actual beta<=.8W the exponent defect has an extra .2(k-1)W. Additionally beta is capped by 1-t0, a severe loss at the outer high-t boundary. Therefore one must not present this direct spectral noncommutative moment counting as a proof of the desired upper mass estimate. It does deliver a long-cycle odd-prime necessary condition without any graph-conditioned independence; to combine with the earlier short-cycle compression needs a new count of balanced/odd-color nonbacktracking paths or a power improvement in (5) that removes the backtrack/variance floor. The finite parity-even but multiplicatively unequal tuple (101,101,303,101) with V=303 and dominant p=101 (101^5>303^4) also shows parity-even is not sufficient for balance, even with a unique dominant mark; this tuple is an algebraic illustration, not a genuine prime-row graph.

## 5. Proof-oriented bibliography and coverage

- J. A. Tropp, [Second-order matrix concentration inequalities](https://tropp.caltech.edu/papers/Tro16-Second-Order-Matrix-preprint.pdf), Proposition 2.3 and proof of Lemma 6.1/§6 pp.12–14 (Gaussian trace differentiation); [Introduction to matrix concentration inequalities](https://users.cms.caltech.edu/~jtropp/books/Tro14-Introduction-Matrix-FnTML-rev.pdf), Eq. 4.7.1 p.56, exact Rademacher trace constant (2k)!/(2^k k!). These primary sources inspected. The transfer above uses only the finite Gaussian integration-by-parts identity and AM-GM, supplying its own complete proof and bounds, not a claim of probabilistic prime independence.
- O. Janzer, [Rainbow Turán number of even cycles, repeated patterns and blow-ups of cycles](https://arxiv.org/pdf/2006.01062) v3, Lemmas 2.3,2.5 pp.5–7 and their dyadic walk-count proof inspected. The conflict relation “same dominant mark” has local parameters D_{q,p},D_{r,p} and M=max(D_q D_{r,p},D_r D_{q,p}) bounded by (4). Direct rainbow-cycle estimates still incur the +1 cap on beta and the trace interpolation cost. We therefore use exact parity counting instead of importing a rainbow cycle theorem for proper edge colorings (which is not proper on both sides). The same issue arises in Janzer–Sudakov [On the Turán number of the hypercube](https://people.math.ethz.ch/~sudakovb/turan-for-hypercube-rainbow-cycles.pdf), Lemmas 3.4–3.7 pp.15–16 (weighted walk collision argument); the proper coloring hypothesis of Lemma 3.6 fails on general q/r sides, so not used.
- Hughes Theorem 12 arXiv:2612.15815v1 was audited in the source 54b48b9; no new uniform moving N dispersion follows here. No stronger reflected-target result imported.

## 6. First remaining lock and verification

To close the complement inequality e.g. J10+J11+J12<.149 and V_(16,rest)^+<=.296 still requires a uniform actual bound on high-group density sensitive to shared path labels. The new spectral walk bound is a necessary odd-mark coupling restriction over a substantially enlarged geometry, not a contradiction with the old short-path covariance result (lengths differ). It does not assert any upper bound for the mass of its genuine marked edges. In particular no theorem that PD(A) necessarily satisfies parity-even long cycles is given.

Companion verifier checks constants and rational exponent inequalities, the PD marked mass, and direct equality of sign-trace averages with parity-state walk counts on 100 random small colored bipartite graphs at 3 walk lengths; tests the algebraic parity-even unequal tuple. Lean/lake executables unavailable. No new paid API call, rerun, workflow/budget change, or main modification. No Goldbach, Mur II, or Lemma Omega closure.
