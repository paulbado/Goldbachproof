# Ω: cycle-spanner compression and forced cross-row marked covariance

- **Author (lane):** ChatGPT arithmetic/combinatorics specialist for PI Idriss Olivier Bado; independent of paid lanes.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint a34197046a248dc80f67abe679416f5fb7d208c0.
- **Task ID:** issue #1 / Wall II / Ω / arithmetic transfer of marked residuals.
- **Status:** proved necessary cofactor relations and quantitative obstruction to conditionally independent (even pairwise-uncorrelated) PD completion on a fixed labelled graph. Not a refutation of the one-row PD law, Ω or Goldbach. No smaller scalar Ω budget claimed.
- **Assumptions:** elementary divisibility, graph paths and covariance; PNT only for comparing the explicit spanner count to m=pi(P)-1; PD factorial formula proved in 919c549.
- **Dependencies:** 919c549 and a341970 (PD and marked upper estimate); f948a53 (AM determinant-shell and 4-cycle audit); docs/residual-region.md §7.11. This is a new long-cycle reconstruction, distinct from prior 4-cycle grouping. No direct Hughes Theorem 12 transfer: arXiv:2612.15815v1 uses fixed nu, ah−nu in [x,2x] and almost-all h; moving-height reflection already fails the singleton test in the 30 Dec audit. The graph geometry below is deterministic, independent of that preprint.

## Statement

Let P tend to infinity, N even, K=log_P N in [5/3,42/25]. Consider the high-asymmetric region

    D={79/50 <= s=u+t <= 41/25, 21/25 <= t <= 19/20}
      ={1.58 <= s <= 1.64, .84 <= t <= .95}.

Thus .63<=u<=.80, u<t, s+.5>K, residual exponent w=K-s in [2/75,1/10]. Form a bipartite graph G on actual prime labels q,r of exponents u,t, with an edge for prime ell in [3,P] and qr | N-ell if the pair lies in D. The cofactor v_e=(N-ell)/(qr) is a positive integer. At most one ell per edge (qr>P); at most one D-edge per row (a third high factor would exceed N). Put E=|G|<=m.

**Deterministic theorem.** There exists S subset G, depending only on the labelled graph (not cofactor labels), of size

    |S| <= 56 P^(143/150)(1+floor(log_2 P))^2 = o(m),

such that v_e for every omitted e is an alternating product/quotient of cofactor labels on a simple path of length <=11 in S. In particular for any prime set B(P) the mark count M_e=sum_(p in B(P)) v_p(v_e), with multiplicity, satisfies

    M_e=M_(f_1)-M_(f_2)+...+M_(f_l),   l odd <=11.             (R)

This holds uniformly in N as soon as P>=6^13. Region D lies above the critical product slab endpoint 1.414; no inference to that slab without a new derivation.

**Conditional lifting obstruction.** Consider a candidate joint completion on a fixed labelled high-pair graph G with E>=m/50, whose individual conditional residual marginals are the PD law of mass w_e=K-s_e from 919c549. Take B to be exponents (.01,.02], its analogous PD count M_e being the number of parts in that band. Each marginal has maximum atom <=7/10, variance >=253/2000>1/8 and variance <=119/100. Then:

1. Independent residual sampling conditional on G has probability at most (7/10)^(E-|S|) of satisfying (R), exponentially small in m.
2. Any coupling supported on (R) and preserving the same conditional marginals must, for each omitted e, have at least one f_i on its path with |Cov(M_e,M_(f_i)|G)|>=1/88. These give at least E-|S| distinct unordered correlated pairs. Even pairwise-uncorrelated conditional completion is impossible.
3. The conditional covariance matrix Sigma satisfies rank(Sigma)<=|S| and

    sum_(e!=f) Cov(M_e,M_f|G)^2
       >= E^2/(64|S|) - (119/100)^2 E.                       (C)

The latter two bounds require no independence. The old one-row PD construction has normalized D mass >=99/4000>1/50, so this is a definite positive-mass test of a proposed *joint* lift. It does not assert that the one-row law originally claimed independence between different rows.

## Proof or derivation

### 1. Every arithmetic cycle of length at most 12 balances

For a simple alternating cycle of length 2j, 2<=j<=6, write A,B for its two alternating edge sets of size j. Each vertex is used once on either matching, hence prod_A q_e r_e = prod_B q_e r_e >= P^(j*79/50). Since each N-ell lies in [N-P,N-3],

    |prod_A v_e - prod_B v_e|
      <= [N^j-(N-P)^j]/P^(j*79/50)
      <= j P^[1-K+j(K-79/50)] <=6 P^(-2/25)<1.

Exponent affine increasing in K, largest at K=42/25 and j=6 where it is -2/25. P>=6^13 suffices since P^(2/25)>6. Left side integer, hence zero. Ordinary prime valuations give exact alternating sum zero, even for repeated small primes. This uses neither primality distribution nor asymptotic coprimality.

### 2. Sparse bipartite spanner with explicit bound

Partition both prime axes into half-open dyads [2^i,2^(i+1)). Retain only D edges in each box. Starting empty in lexicographic edge order, keep e if no path of length <=11 currently connects its endpoints. Skipped edge has a simple kept path of odd length <=11. Kept graph has no cycle of length <=12: its last edge would have been skipped. This is the unweighted case of Althöfer-Das-Dobkin-Joseph-Soares, *On sparse spanners of weighted graphs*, DCG 9 (1993), pp.84–85, Algorithm SPANNER and Lemmas 1–2 ([primary PDF](https://link.springer.com/content/pdf/10.1007/BF02189308.pdf), algorithm and proof read).

We need an asymmetric bound, proved directly. Let L,R (>0) be part sizes and z the number of kept edges. If z<=8(L+R), done. Otherwise iteratively remove vertices of degree <z/(4L) on left or <z/(4R) on right. At most z/2 edges removed, so some graph remains with minimum degrees >=z/(4L),z/(4R)>2. From any left vertex the number of non-backtracking walks of length 6 is >=(z/(8L))^3(z/(8R))^3. They are simple (there is no cycle <=6); two distinct such paths cannot share endpoint (would create a cycle <=12). Endpoints lie on left, so their count <=L. Thus

    z <= 8(L+R+sqrt(LR) L^(1/6)).                           (S)

This is an elementary asymmetric Moore bound. Related primary source: S. Hoory, *The size of bipartite graphs with a given girth*, JCTB 86 (2002), pp.215–220, Thm 1 / Cor 1 p.216 ([PDF](https://www.sciencedirect.com/science/article/pii/S0095895602921234/pdf), read); it requires degree hypotheses, whereas pruning above proves (S) directly.

For each nonempty dyad pick one actual edge. The dyad upper endpoints are <=2 times its q,r, hence L<=2P^.80, R<=2P^.95 and LR<=4P^1.64 even for boxes crossing D boundary. Therefore

    sqrt(LR) L^(1/6) <=2^(7/6)P^(41/50+2/15)<3P^(143/150),
    L+R<=4P^(143/150).

This gives z<=56P^(143/150) per dyad; there are <=(1+floor(log_2 P))^2 dyadic boxes. Union S of kept graphs has stated size, o(m) by PNT. For each omitted e, its associated path lies wholly in one box and adding e closes a cycle of length <=12. Section 1 gives the exact cofactor product equality, so v_e=prod(v_odd)/prod(v_even), and prime valuations yield (R). This individually reconstructs omitted edges, unlike merely counting K_(2,k) groups in the earlier rectangle audit.

### 3. Conditional PD lift: forced cross-row correlation

The old one-row PD pair density from 919c549 §3 is

    H(u,t)=[u g(u)+t g(t)]/(ut),
    g(x)=1/(2-K) on [K-1,1], zero elsewhere,
    .5<u<t<1, s<K.

Throughout D, t>=.84>K-1 and u<=.80, so H>=g(t)/u>=3/.80. Coordinate change (u,t)->(s,t) has unit Jacobian. Integral_D H >= (.06)(.11)3/.80=99/4000. A joint realization of this limiting field has E>=m/50 for large P.

Given a high pair the one-row PD residual law (919c549 eq.4) has ordered factorial densities 1_(sum b_i<w)/prod b_i. For B=(.01,.02], w>=2/75>.02, first mark moment is lambda=log 2 and second factorial moment <=lambda^2. Use 2/3<lambda<7/10 (atanh series at 1/3 yields lower 2/3, upper 25/36). For X equal to residual mark count,

    P(X>=1) <= lambda <.7,
    P(X>=1) >= E[X]-E[X(X-1)]/2 >= 2/3-49/200=253/600.

Hence P(X=0)<=347/600<.7 and >=.3. Every nonzero atom <=.7. For independent copy X', Var X=E[(X-X')^2]/2>=P(X=0)P(X>=1)>=253/2000>1/8, and Var X<=E[X^2]<=lambda+lambda^2<=119/100.

Given G, S and its paths are deterministic. Under independent residual sampling condition on all M_f, f in S; (R) requires one specific integer at each omitted edge, probability <=.7 each independently. Integrate the conditioning to obtain the stated probability. It generalizes to sequential conditional anti-concentration <=.7 for omitted edges. There are at most 11^|S| compatible mark vectors because each M_f<=10 (w<=.1, each mark>.01). Thus conditional entropy of compatible marks <=|S|log 11=o(E), whereas independent sampling has entropy >=E*(-log .7). A dependent coupling can have tiny entropy, so this is not an obstruction to all one-row completions.

For any coupling supported on (R), center about conditional means and take covariance with M_e:

    Var(M_e|G)=sum_(i=1)^l (-1)^(i-1) Cov(M_e,M_(f_i)|G).

At least one f_i in S has absolute covariance >=Var(M_e)/l>=1/88. Chosen unordered pairs are distinct for distinct e outside S. The full mark vector is a deterministic linear transform of its |S| coordinates; Sigma has rank <=|S|. Nonnegative eigenvalues give (tr Sigma)^2<=|S| tr(Sigma^2). Since tr Sigma>=E/8 and each diagonal <=119/100, subtract diagonal squares to get (C).

The new split-anchor mixture in 1b7ebb8a1d4ef154ebec3d48f1f12f0a99694df3 (coordinator), retaining 11/20 of the old law, has at least (11/20)*(99/4000)=1089/80000 old-law mass on this strip; if it retains the same conditional PD residual marginals on D, all these statements apply with any fixed E/m lower threshold less than 1089/80000 (for example 1/100 instead of 1/50). No independent assertion on its other regions.

## First unsupported estimate / gaps

There is no proof every graph with E>=m/50 is impossible. Mark potential assignments can be highly correlated (if all mark counts equal one common random variable, (R) holds). Conditioning on the shared graph may also change the one-row marginals; unconditional PD alone does not imply the above conditional margins. The earlier one-row PD countermodel never specified common arithmetic labels nor claimed independence across actual rows. Thus the full Ω interface remains open. This is an explicit new cross-row test: a positive-density completion of the old D profile cannot simultaneously retain its one-row conditional PD residual marginals given the common graph and have asymptotically decorrelated marks along these paths. Otherwise one needs quantitative estimates on the conditional margin changes. The first analytic bottleneck is a joint arithmetic cofactor-mark estimate involving common q/r labels along short paths, not yet another list of one-row BV factorial moments. No bound V_(16,rest)^+<=.296 or new global 7/6 closing cost follows.

## Quantitative gain / verification

New uniform cycle identities hold up to length 12 in the high-asymmetric strip, and a sublinear set of edges reconstructs every cofactor. At least .02475 old PD mass lies in D; conditional forced covariance 1/88 is independent of P,K. This is a conditional-lift obstruction with deterministic necessary identities, not analytic closure.

Companion exact script verifies rational power margins, PD atom/variance constants, 201 finite spanners (including length 12), 12,819 exact path reconstructions and detection of corruptions, and finds an actual 4-cycle of prime positions:

    P=1000003, N=10119771550,
    q=(28097,28099), r=(120047,120049), v_ij=3,
    ell=(889873,721291,169591,997) (row-major).

K and band inequalities tested by integer powers, factorizations and product equality exactly. Example below the conservative P>=6^13 sufficient threshold; finite tests are checks only. Lean/lake not executable.

## Next action

Seek usable two-row marked inequalities along deterministic short paths, perhaps grouping on the shared q/r vertex and using valuation profiles rather than only cofactor sizes. A one-edge marked upper sieve cannot directly bound these conditional correlations. Independent referee should audit whether an actual arithmetic distribution theorem is available conditional on the shared graph; none is asserted here. No paid calls, reruns, main/workflow/cap changes. Campaign costs remain separately tracked by the coordinator.
