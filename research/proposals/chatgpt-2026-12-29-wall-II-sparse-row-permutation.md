# Wall II: a sparse residue-preserving row permutation defeats the quadratic height averages

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** 4e5b2066477465d9225944b6459c83bdfba1176e (PR #121)
- **Task ID:** issue #1 / Wall II / from height-average concentration to a uniform bound
- **Status:** proved obstruction in a precisely specified relaxation, not a counterexample to an arithmetic statement. A single actual previous-rank-eligible height can be made to violate the uniform coarse quadratic targets by permuting only O(pi(P)) actual high-factor rows. The permutation preserves residue-class multisets, product-capacity, the entire lower-strip incidence sequence, full-core logarithmic concentration, and the H++ dyadic marginal upper envelope at that selected height. It does NOT preserve divisibility at the new positions, nor every fixed-height per-prime bound. No improvement to the unconditional sieve cost and no closure of Wall II.
- **Assumptions:** PNT and reciprocal-prime Mertens, classical additive large sieve (Montgomery–Vaughan mean-square inequality), multiplicative Parseval, Burgess's classical character sum theorem for primitive characters of cubefree modulus (Treviño, [The Burgess inequality and the least k-th power non-residue](https://campus.lakeforest.edu/trevino/Burgess.pdf), introduction, Theorem (Burgess), pp. 1–2; not the restricted explicit constants). The transfer of full-core concentration for the genuine array uses exactly source 4e5b206, Theorem A and its analytic dependencies. The obstruction itself and the lower-strip selection only need its elementary Theorem B. The H++ envelope refers to the project's audited [docs/hooley-large-residue.md §9](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md).
- **Dependencies:** [4e5b206 core second moment](https://github.com/paulbado/Goldbachproof/blob/4e5b2066477465d9225944b6459c83bdfba1176e/research/proposals/chatgpt-2026-12-29-wall-II-core-mean-square.md), [a09d78d grouped thresholds](https://github.com/paulbado/Goldbachproof/blob/a09d78da9426a62b25f0212d32ae35d73a8247c4/research/proposals/chatgpt-2026-12-29-wall-II-coarse-quadratic.md), [ee250c7 prior-residue means](https://github.com/paulbado/Goldbachproof/blob/ee250c7f33c101d36f6a04e9fcee902fd0aa31ca/research/proposals/chatgpt-2026-12-29-wall-II-residue-exception-power.md). Unlike the earlier fixed-height clique/CRT-count relaxations, the model is a single integer-valued row field used for EVERY height and the original prime labels; its perturbation energy and all prior-residue means are controlled simultaneously.

## Statement

Let P tend to infinity through primes, p=prevprime(P), L=log P, X=P^(5/3), I=odd primes <=P, m=|I|. Denote the genuine high-factor row by G(n)={prime q:sqrt(P)<q<=P, q|n} for positive odd n. Let B_i=(Q_i,2Q_i] intersect (sqrt(P),P], Q_i=2^i sqrt(P), A_i=sum_(q in B_i)1/q, mu_ij=A_i A_j, and f_ij(n)=# ordered distinct q,r in G(n), q in B_i,r in B_j. Use the genuine prime convolution J_ij(N)=sum_(l in I) f_ij(N-l). Put D=P^(37/30), the low-strip cutoff of 4e5b206 at kappa=.1.

There exist an even N0 in [1.01X,1.04X] with N0 mod p in the odd-prime residues <=p, and a permutation of the rows G(n) on at most 2m positive odd positions in [X,1.7X], each transposition preserving n mod p, such that, writing the relaxed rows as Gtilde(n):

1. Each affected row contains at most three genuine high primes and the product of its distinct marks is <= its new position n. Every prime and pair count over all rows in each residue class mod p is preserved exactly. The row field agrees with G everywhere outside the swapped positions.
2. For all n and all ij with Q_i Q_j<=D, ftilde_ij(n)=f_ij(n). Thus *every* low-strip prime-label convolution is literally unchanged, not just its mean.
3. At N0, more than .94m rows have exactly two high marks with log_P(qr)=1.38+o(1); all their pairs belong to the moving core for any fixed 0<delta<.2. The relaxed normalized total high-factor mass exceeds 1.29 (equivalently relaxed Sigma_large>1.28P eventually). This exceeds K0-.5 with K0=log_P N0=5/3+o(1). The same genuine-label coarse statistics of a09d78d, computed from the relaxed array, satisfy V_0^+(N0), V_16^+(N0), V_32^+(N0)>3.9, versus targets .60,.48,.54.
4. At N0 every full original dyad that receives new marks satisfies the unweighted count bound (8.07+o(1))m log(2)/L, below the H++ envelope after converting log-weighted counts. For all other dyads its single-mark count is at most the actual count at N0. This comparison is for the aligned dyads of the statistic and for this selected height; no all-interval or all-height pointwise theorem is asserted for the modified array.
5. The full-core exceptional-height estimate of 4e5b206 remains valid for the modified field, with the same arbitrary logarithmic powers, in [X,2X]. Quantitatively the additional squared-error budget is O(P^(1/6)m), uniformly for any core selection. The mean in ANY previous-prime progression on ANY interval of length H>=X exp(-L^eta) (fixed 0<eta<1) changes by O(p/H) for bounded row scores and any fixed subset of original prime labels, even for the exceptionally small subsets. The low-strip power estimate is unchanged exactly.

This shows that the previous first and second moments, the prime convolution structure, the aligned H++ dyadic marginal envelope at the selected height, and the lower-strip incidence field alone cannot eliminate a single exceptional height in this relaxation. The precise missing condition is positional divisibility, not another global mean-square calculation. In particular this is not a counterexample to Lemma Omega for real integers.

## Proof or derivation

### 1. Select an eligible genuine height with few low-pair rows and normal single marginals

The previous-prime condition is just the residue in I_p (odd primes <=p, including p as zero), see PreviousRankConditions in Goldbach/WilliamsonMurII.lean. In [1.01X,1.04X] there are asymptotically .03 X |I_p|/(2p) >> X/L such even heights. By 4e5b206B the number in all [X,2X] with V_low^+>10^(-6) is O(X P^(-1/5)L^6)=o(X/L). For the low strip, reciprocal-prime Mertens and the exponent mesh log 2/L give

    M_low=sum_(Q_i Q_j<=D) mu_ij
       <= 4 area{t,u>=.5, t+u<=37/30}+o(1)
       = 49/450+o(1).

The density of the limiting measure is dt du/(tu)<=4. By Cauchy on the positive deviations the total normalized ordered low incidences is at most M_low+sqrt(10^(-6) M_low)<.110 for large P. A row with any low pair contributes at least two ordered incidences. Hence fewer than .055m such rows need to be left unchanged.

We also select a height with each genuine dyadic single count n_i(N)=sum_(l in I) # (G(N-l) intersect B_i) satisfying

    |n_i(N)/m-A_i| <= L^(-2).                                  (1)

Here is an elementary proof that almost all eligible heights still remain. For a fixed box expand n_i(N)-m A_i as a sum of reduced additive fractions a/q, prime q in B_i, nonzero a, with coefficient S(-a/q)/q where S(alpha)=sum_(l in I)e(alpha*l). All fractions are distinct and q<=P. The first large sieve on S gives sum of squared coefficients O(m) because Q_i>=sqrt P and q lies in a single dyad. The dual large sieve on N gives sum_(N in [X,2X]) |n_i(N)-m A_i|^2 << (X+P^2)m. Markov and O(L) boxes show that the number violating (1) in any box is O((X+P^2)L^5/m)=O(P L^6)=o(X/L). Thus one may select N0 simultaneously satisfying (1), the low criterion, and prior-rank eligibility. This selection is of a genuinely arithmetical N0, not an assumption about bad families.

Skip target positions n=N0-l with a mark in a box with A_i<P^(-1/12). Full dyads have A_i >>1/L uniformly by PNT; only the top clipped box could qualify. Each q in it exceeds P/2 and hits at most two labels at any height; its prime count is <=P A_i<P^(11/12). Hence o(m) additional positions are lost. Also skip residue zero. The target residues mod p are distinct: two different odd labels differ by an even integer of absolute value <P<2p, so cannot be congruent mod the odd p.

### 2. Genuine donor supply in each prescribed pair of dyads

Put Delta=log(2)/L. Take every full lower-edge t_i=log_P Q_i in [.510,.675], and match it to an upper dyad j(i) with t_i+t_j=1.38+O(Delta): take i+j=floor(.38/Delta). The upper edges t_j lie in [.705-O(Delta),.870], and for large P the ranges are disjoint, j distinct, and all boxes full. There are M=(.165+o(1))/Delta matched pairs. Products in these pairs satisfy Q_i Q_j=P^(1.38+O(Delta)), strictly above D and strictly inside the moving core for delta<.2.

For each matched pair let Q=Q_i,R=Q_j,V=X/(QR), and consider actual odd donor integers

    n=q r v, q prime in (Q,1.1Q], r prime in (R,1.1R],
         v odd in (1.15V,1.4V].                                (2)

They lie in [1.15X,1.694X]. They have exactly two high prime factors because v<=1.4V<sqrt(P) for large P; q and r are distinct and below p. The representations in (2) are unique by factorization. Also V=P^(5/3-1.38+o(1))=P^(.286666...+o(1)), and v<p.

We prove that all but O(p L^2 P^(-.0014)) residues have at least one donor in EACH fixed rectangle (before union). Let A(s)=#qr=s mod p for q,r in the rectangle, s!=0; B(chi)=sum_v chi(v). Distinct products qr lie below 1.21QR and each residue has at most 1+1.21QR/p representatives. PNT gives sum_s A(s)~c QR/L^2 with c uniformly bounded above and below by positive constants. Hence

    sum_s A(s)^2 << (QR)^2/(p L^2).

For nonprincipal chi, apply Burgess with r=20 and epsilon=.0002. The odd interval is the difference of an ordinary interval and chi(2) times its halved interval; both have length >=P^.285 for sufficiently large P. The normalized saving exponent is at least .285/20-21/(4*20^2)-.0002=.000925>.0007. Thus |B(chi)|<<V P^(-.0007), uniformly in every rectangle. Use multiplicative orthogonality for the convolution of qr and v and Parseval:

    sum_(s!=0) |D_s-Dbar|^2
       <= max_(chi!=1)|B(chi)|^2 sum_s A(s)^2
       << X^2 P^(-.0014)/(p L^2),

where D_s is the number of donors of residue s and Dbar=(#q #r #v)/(p-1)>> X/(p L^2). Chebyshev at Dbar/2 gives the asserted bound, indeed Dbar tends to infinity. The O(L) rectangles have at most O(p L^3 P^(-.0014)) bad residues in union, which is o(m). No prime distribution in progressions mod p for q or r was assumed; the only character cancellation is in the actual cofactor v. Every unexcluded target residue has a donor in *any* matched pair.

### 3. Perform balanced transpositions

There remain more than (1-.055-o(1))m>.94m targets n=N0-l. Distribute all of them arbitrarily and as equally as possible among the M matched pairs: each receives at most m/M+1=(1/.165+o(1))m Delta. For each target take one donor from its assigned rectangle in its own residue. No donor can be used twice because target residues are distinct. Targets lie below 1.04X, donors above 1.15X. Exchange the entire high-factor sets at the two positions. All target rows had no low pair and every donor has precisely its two factors of product P^(1.38+o(1))>4D. The donor's high product is <X and the target's original high product divides its original integer and hence is smaller than the donor position. Thus each swapped row retains the high-product capacity and all low-pair entries are unaffected. At most three distinct high marks occur anywhere in the relevant height band since (sqrt P)^4=P^2>2X. Each transposition leaves the full row multiset in its residue unchanged.

At N0 the inserted marks in each matched dyad are <=(1/.165+o(1))m Delta. By (1) and PNT/Mertens, the entire original count in that dyad was <=(1/.510+o(1))m Delta. In particular its retained count is bounded by the same. The sum of coefficients is 1/.165+1/.510=8.02139...<8.07. The H++ profile on the affected compact exponent range gives a permissible count coefficient 12/[t(5-K0-2t)] up to o(1), with K0=5/3+o(1). Indeed min_t 12/[t(10/3-2t)]=216/25=8.64 by completing the square, and replacing t by t+Delta only affects the log conversion by o(1). There is strict margin, even taking fixed slack in the H++ level. Other dyads receive no new marks at N0; their modified counts and weighted counts only drop. This does not preserve individual-prime divisor capacities, all alternative stronger marginal profiles, or the H++ inequalities on every shifted dyad or at every other height.

The donor pairs at N0 have positive clipped weight (.93 cap does not clip them), and contribute >1.88m ordered incidences to every relevant full or grouped core. Its total model mass is at most (sum_i A_i)^2=(log 2+o(1))^2<.49. For any of the three statistics, sum of positive discrepancies in the charged groups is >1.88-.49, in normalized units. By weighted Cauchy the statistic is > (1.88-.49)^2/.49 >3.9. Also sum of marked log-exponents per original row, averaged at N0, is >.94(1.38+o(1))>1.29. All of these claims concern only the permuted field.

### 4. Preserve quantitative mean-square bounds and prior-rank progression means

Let d_ij(n)=ftilde_ij(n)-f_ij(n) and define d_ij outside the swapped positions as zero. For each affected n the sums of the two ordered row-count vectors are <=6 each, so sum_ij |d_ij(n)|<=12. Every changed entry has A_i,A_j>=P^(-1/12), by the skip rule and the fact that donor boxes are full. Therefore

    sum_n sum_(ij:mu_ij>0) d_ij(n)^2/mu_ij <= 288 m P^(1/6).    (3)

This is exact apart from the already specified floor on A_i. The critical point is that the same modified row field is used for all N; no independent choice of synthetic rows at each N is made. The true prime-label convolution is retained:

    (Jtilde_ij(N)-J_ij(N))/m=(1/m) sum_(l in I) d_ij(N-l).

Jensen applied at each N and translation invariance of the sum over all integer N give

    sum_N sum_(ij:mu_ij>0) |(Jtilde_ij(N)-J_ij(N))/m|^2/mu_ij
       <= 288 m P^(1/6).                                     (4)

In particular (4) holds after restricting to ANY varying core or even heights. Since (x+y)_+<=x_++|y|, the squared one-sided budget of the modified field is at most twice the genuine budget plus twice the squared perturbation at each height. For any fixed eta>0 its exceptional count is bounded by the original count at eta/4 and O_eta(m P^(1/6))=o(X/L^A) for every fixed A. Thus Theorem A of 4e5b206, if used as input for the genuine field, is inherited with every log power; the lower-strip Theorem B is inherited identically without this argument. In particular an arbitrary improvement in the log exponent A would not suffice to exclude this obstruction. In terms of the unweighted row perturbation alone Jensen even gives O(m) instead of (4).

For a bounded row score F(G(n),n) of maximum absolute value C (it may have additional dependence on n, but not on individual labels), the change in a single previous-residue mean on any interval of length H can be bounded without any Fourier estimates. At most two changed positions lie in each residue class mod p. For each label l in ANY nonempty fixed subset of I, only positions n≡a-l mod p can contribute to heights N≡a mod p, and there are at most two changed positions in this class, including endpoints. The unnormalized sum changes by at most 4C per label. Divide by the number of labels and by H/(2p)+O(1) eligible even heights in that progression: the difference is O(C p/H), uniformly over the subset and the residue. For a score determined by the row alone, the complete residue sums of row scores themselves are exactly unchanged by construction. On the windows H>=X exp(-L^eta) this perturbation of the height means is polynomially vanishing, smaller than every log power. The prior-residue conclusions of ee250c7 and aab28df for bounded clipped-pair scores therefore do not by themselves exclude this permutation. This includes their power exceptional-residue conclusions with t fixed or larger than O(p/H).

## First unsupported estimate / gaps

The synthetic row Gtilde(n) need not consist of factors of n. It generally violates the exact relation q|n and can violate individual-prime capacities (and some marginal bounds other than the aligned H++ dyad bound at N0). It does NOT refute actual pointwise AP2, Lemma Omega, or the Goldbach conjecture. Nor does it show that the moment estimates, together with all arithmetic constraints already known in the project, are insufficient. It gives a precise robustness failure of the specific mean-square/prior-residue mechanism in a single genuine-label convolution field, even retaining row product size and the whole low-strip field.

The next target needs a genuinely position-sensitive estimate on the core products beyond P^(37/30): for example, a uniform bound on the positive discrepancies of the grouped J_g(N) that is not invariant under these sparse residue-preserving swaps. In this direction a stronger logarithmic exceptional count or an improvement only for the exactly preserved lower strip will not close the gap. One must use the true residue identities q r | N-l at the exceptional N itself (or a uniform analytic estimate that actually detects the altered positions). No pointwise bound claimed here for genuine prime incidences.

## Quantitative gain (or quantified obstruction)

- The obstruction affects just O(P/log P) rows, even keeping exact counts of every mark and pair when summed over an entire previous-prime residue class. Its additional full-core weighted square mass is O(P^(7/6)/log P), a power smaller than X=P^(5/3). The lower strip is unchanged for ALL heights and every label, while V_16 and V_32 at a selected previous-rank-eligible height jump far above their sufficient budgets. The H++ aligned dyadic marginal count allowance is respected there. This differs from the earlier freely assembled fixed-height countermodels.
- Finite exploratory script: a simpler broad-band donor choice (q exponent in [.62,.64], r in [.64,.66]), rather than the balanced asymptotic construction, checks exact low-pair preservation, residue, and product capacity for each swap. It does not impose the asymptotic small-A skip, normal marginals, or H++ balance. It is deliberately a diagnostic of the surgery, not a numerical check of all asymptotic claims. At P=100003, 500009, 1000003 the swaps numbered 3837, 4546, 53352, respectively. At P=1000003, the relaxed V16 at the selected even eligible height 10001050004 goes from .002064 to 49.534, while row product and low-strip incidence equalities hold exactly. These are NOT arithmetic counterexamples. Quadratic statistics use float only for this diagnostic; all asymptotic inequalities above follow analytically.
- Lean/lake unavailable locally; no Lean validation asserted.

## Next action

Return to the actual fixed-height residue identities and derive a signed grouped estimate that explicitly couples the prime labels with q r v=N-l in the higher-product core; test any proposed deduction against (3)-(4) before spending another cycle on averages. In particular the known Burgess supply argument here is a donor-existence argument, not a proof of pointwise dispersion in the true sequence. Main unmodified.

Repository review this cycle: main 6ecb2d8; PR #121 parent 4e5b206; #138 head 5a97a45 unchanged; latest Claude PR #152 head 8b0f887, issue #1 last comment 2026-12-29 08:16:31, no new scientific head since preceding cycle. Latest scheduled API run 52471891072 succeeded, artifact is listed; earlier cycle's inspected estimate $1.640718 (not a live billing balance). No new paid API call or rerun. Latest Build & verify run 52509482040 succeeded, not a verification of the present analytic note.
