# Mur II: exact common-height column/divisor counts and CRT pair uniqueness do not break the relaxed high-band saturation

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research PR #121 parent `3991106299e18f2431bc676086370a5a6c4e5b15`.
- **Task ID:** issue #1 / Mur II / cross-row arithmetic information after the integer clique-compatible model.
- **Status:** new deterministic-existence rounding theorem conditional only on the numerical/analytic fractional interface listed below (the previous Part A). The rounding proof is elementary, independently auditable, and accompanied by exact finite checks. The parent analytic transport is not independently certified. This is a quantified obstruction to an enlarged relaxation, NOT a counterexample to actual Lemma Ω or a proof of Goldbach.
- **Assumptions:** the previous Part A, with its PNT, classical zero-free-region Mobius bound, short-interval PNT at exponent .6 (Huxley's 7/12+epsilon result, references therein), two-moment construction and certified rational cell profile. For the rounding argument alone: PNT/Mertens for reciprocal prime sums, the usual maximal-order divisor bound, independent bounded-row concentration (Hoeffding/bounded differences, justified below), elementary finite quantile coupling and sampling without replacement. No new conjectural distribution estimate, no MR or EH, and no inference about the probability of Goldbach.
- **Dependencies:** [3991106, Part A, (1)–(4), (8)](https://github.com/paulbado/Goldbachproof/blob/3991106299e18f2431bc676086370a5a6c4e5b15/research/proposals/chatgpt-2026-12-29-wall-II-clique-compatible-countermodel.md); the [common-factor norm](https://github.com/paulbado/Goldbachproof/blob/683f932222b410bdb40b169b1a3b228ea0a35ea6/research/proposals/chatgpt-2026-12-28-wall-II-shared-prime-completion.md) and signed-coefficient quantifier. The previous integer Part B was not assumed; it is replaced by the new rounding. [#134](https://github.com/paulbado/Goldbachproof/pull/134) motivates the pair uniqueness condition but its correlation estimate is not used.

## Statement

Let P grow through primes, L=log P, and let N be even with 5/3 <= log_P N <= 1.667. Let J denote the primes sqrt(P)<q<=P, q not dividing N; I denotes the odd labels 1<=ell<=P. Fix any 0<sigma<1. Assume the uniform fractional construction of 3991106 Part A. Then there exists a deterministic array A(q,ell) in {0,1}, with the following simultaneous properties.

1. **Prime mass and row capacity.** Every row in I has at most two distinct selected primes, with product <=P^1.665<N-ell. The prime mass divided by P tends to 7/6-2sigma/3. The numerical per-q prime Brun--Titchmarsh caps still hold.
2. **Exact column and divisor occupancy, including actual macroblock locations.** Partition (0,P] into M=floor(sqrt(L)) consecutive macroblocks, formed from whole bins of the parent's construction (J0=ceil(P^.1) bins of length P/J0), with the numbers of bins in the M groups differing by at most one. Choose any odd positive integer U0<=L^(1/5). For a growing explicit family one may take U0=lcm of all odd d<=z, with z=floor(.18 log L) (empty lcm=1): log U0<=psi(z)=(1+o(1))z by PNT, so U0<=L^(1/5) for large P. For every divisor g|U0 form the cell X=(B,g) of odd labels in B with gcd(ell,U0)=g. For each q in J and every X,

       sum_(ell in X) A(q,ell)
         = #{ell in X: ell = N (mod q)}.                    (10)

   In particular the column count and the count of q-incidences with d|ell for EVERY d|U0 are EXACTLY those of the genuine common-height progression, globally and on each macroblock. In this explicit lcm choice every fixed odd d is covered eventually; simultaneous q-by-q full-interval counts hold at least for odd d<=.18 log log P, including prime powers. All q have the same actual target height N. At any macroblock boundary these cumulative column/divisor counts are exact. This includes the top dyads: only the **prime** labels in the extreme top dyads will be deleted, and all missing cell-column mass there and elsewhere is restored with composite labels in the SAME gcd class.
3. **Pair uniqueness.** For every distinct q,r in J,

       sum_(ell in I) A(q,ell) A(r,ell) <= 1.                 (11)

   Thus the array obeys the actual CRT pair-intersection inequality (qr>P) in addition to the single-row product cutoff. This was not obtained by the previous antitone quantile rounding: identical rows could concentrate on the same pair of atoms.
4. **High-band signed norms.** The parent high-band common-factor remainder remains valid, with precisely the same exponent and diagonal term. Namely, for a full dyad q~Q with t=log_P Q>=.667 on the parent's high-band supports, any fixed smooth compactly supported W, any fixed j, and |beta_q|<=log q,

       sum_(d<=D',odd) tau_j(d)
          |sum_(q~Q) beta_q R_C^A(d,q)|
       <= P^o(1) [sqrt(PQ/C)
             + C^(1/4)(D')^(3/2) Q^(1/2)(N/P)^(1/4)],       (12)

   with the parent's definition of R_C (replace the divisibility indicator by A), the same restrictions on C,d,q, and the same uniformity in the even height. A single array works for all fixed W and j (as P tends to infinity); the labels outside I, if required by W, may be extended as in the parent. We do **not** assert the full low-strip per-q absolute divisor remainder at general d or arbitrary short endpoints; (10) supplies it for d|U0 at the macroblock boundaries only.

Equation (10) is an arithmetic constraint on the column totals, not a claim that the selected positions themselves lie in the indicated progression. Indeed, ordering both lists of labels within each X gives a bijection from selected labels to actual labels congruent to N modulo q with the SAME gcd class, moving each position by at most the macroblock length H_max~P/sqrt(L). Consequently for any d|U0 and any interval U subset [1,P], the difference between its column count restricted by d|ell and the genuine progression count with d|ell is in absolute value at most 2(H_max/(2qd)+1): complete macroblocks cancel, at most two partial blocks remain, and summing exact gcd-class counts gives the full block count with d|ell. Here (q,d)=1 for large P. This quantifies the location and divisor resolution of the new model.

The conclusion is stronger than a model that only matches aggregated divisor moments, row capacities, and total prime mass. In particular at the lower endpoint K tending to 5/3 the exact column/divisor counts, pair uniqueness and the high-band norm (12) still do not imply any fixed gap below 7/6 in the prime mass within this relaxation.

## Proof or derivation

### 1. Isolate the fractional inputs and their quantifiers

Use f(q,ell) from Part A of 3991106 prior to any top-dyad deletion. Set a=.667 and K0=1.665. We use the following explicit interfaces, all supplied by that construction:

- 0<=f<=1, f(q,ell)<<L/q uniformly (P^o(1)/q would suffice except in the low-low collision estimate).
- For any q belonging to a dyad with t<a, f(q,ell)=1/q. The same constant model holds outside the active exponent strip [.667,.9999]. On other labels outside I the fractional extension is 1/q.
- Every row has total count <=1.981+o(1), and for K0/2<=u<=1 its two strict tails at u,K0-u have sum <=1.981+o(1). For all large P use the common bound 1.99. These are the rational uniform caps (4), with the shifted threshold K0/2, not .832 itself.
- In each active microbin the zeroth odd-label mass on e|ell of f(q,ell) equals |bin|/(2eq) by (8), for every odd e<=P^B(t), including nonsquarefree e. For large P the entire U0 (not just z) is <=P^B(t) on the active strip: U0<=L^(1/5), and min B(t)>.22. Inactive bins are the ordinary constant weight and form an initial segment. Write H_B for the length of B, rho_g=phi(U0/g)/U0 and H_X=H_B rho_g for X=(B,g). By finite Mobius inversion of the gcd condition,

       sum_(ell in X) f(q,ell) = H_X/(2q) + O(U0/q).        (13)

  Indeed 1_(gcd(ell,U0)=g)=sum_(k|U0/g) mu(k) 1_(gk|ell), and sum mu(k)/(gk)=rho_g. Inactive labels in B form a single interval, so each divisor test has O(1/q) error. There are <=tau(U0)<=U0 terms. Off-strip f=1/q gives the same conclusion. Uniformly rho_g>=1/U0, H_X >> P/L^(.7), and the number of cells R0=M tau(U0)<=L^(.7). The distinction H_X (effective length) versus H_B (geometric length) is used in the capping and filling below.
- The fractional prime mass has the limit (1). The prime column mean is <=(C(t)+o(1))P/(q L) with strict uniform numerical Brun--Titchmarsh slack on the strip, and C(t)=1 elsewhere. In particular the total expected prime log mass is O(P), including the endpoint dyads. The fractional norm (12) holds on the parent high-band supports.

All o(1) and implied constants are uniform in N. We work with these hypotheses as numerical interfaces. The proof in this note does not re-prove the carrier density or the parent's two-moment inversion. For reference, (13) is the feature of that inversion material for exact block counts.

### 2. Diffuse coupling with a strict quantile slack

Fix one row and put its atoms f(q,ell) at x_q=log_P q, with the remaining mass at 0 to make total mass 2. Write F(s) for its left generalized quantile, 0<s<2 (endpoints are null events). The previous construction took F(s),F(2-s), which can repeatedly pair the same two primes. We exploit the **strict** tail-slack of the new profile instead.

Put h=1/200=.005. Choose one of the 200 equal blocks (u,u+h) of (0,1), uniformly. Conditional on that block, take s uniform on (u,u+h) and independently take z uniform on (2-u-h,2-u). Output F(s),F(z). The expected multiplicity of every atom is exactly its original mass: s is uniform on (0,1), z on (1,2). Also s+z<=2+h. If x=F(s),y=F(z) and x+y>K0, neither is dummy and x,y<=1. Choose v between K0-x and y, so v and K0-v lie in [K0-1,1]. Their tails would have total mass strictly greater than 4-s-z>=2-h=1.995, contradicting the assumed 1.99 (use symmetry if v<K0/2). Thus every sampled pair is feasible. Notice that this argument requires the same strict slack uniformly on **all** mixed thresholds, not just one clique.

For distinct real atoms q,r, the probability that their unordered pair is drawn is at most

       2 h^(-1) f(q,ell) f(r,ell).                            (14)

Indeed each rank atom is an interval of length f; summing products of the intersected lengths on the lower/upper blocks and dividing by h bounds either orientation by f(q)f(r)/h. The same bound is valid for a repeated real atom. Delete one copy when both atoms are the same prime. The expected total downward marginal loss per row is <=2h^(-1) sum_q f(q,ell)^2 << P^(-.5+o(1)). After deletion the selected set Z_ell has <=2 distinct primes, product <=P^K0, and (14) still bounds the probability of a genuine pair. On labels outside I use a single-prime/dummy coupling for the constant model (total count <1). Independently sample all rows, with support [-PL,PL] on odd labels as in the previous proof. All later corrections below act only in I.

The same signed-coefficient Hoeffding proof as §6 of 3991106 now applies to these independent rows: for each C,D',q dyad and coefficient corner, the row summand is bounded by L times a fixed divisor power, hence P^o(1). The number of rows multiple of C in a prefix is O(PL/C+1). Union over exp(O(Q+D')) sign corners, all prefixes, and polynomially many other choices gives error P^o(1) sqrt(PQ/C), because D'<=2Q and C<q<=2Q. Maximize over d signs and use partial summation for W. The duplicate bias just bounded costs P^(.5+o(1))/C (or an additional P^o term for a short prefix), absorbed in the same diagonal. We can use j<=sqrt(log log P), since the maximal-order divisor bound keeps the row coefficients P^o(1); thus fixed j and fixed W do not require different limiting arrays. This is the initial raw array Z; its scaled prime sum converges to 7/6-2sigma/3 with probability tending to one, by independent-row concentration (total row log mass <=K0 L).

### 3. Remove all repeated pairs; the high-band diagonal pays the actual collision cost

Call a row repeated if its two distinct selected primes occur together on any other row of I. Use this test on the original independent Z, not on a column-truncated distribution. For a dyad Q and integer C<=P let Y_C(Q) count repeated rows multiple of C in I whose pair has at least one prime q~Q (odd C is enough for application).

By (14) and independence across different rows, for t>=a,

       E Y_C(Q)
       <= (P/C) P^(1+o(1)) sum_(q~Q) sum_(r>sqrt(P),r!=q) 1/(q^2 r^2)
       << P^(3/2+o(1))/(C Q).                               (15)

Here we used only the upper bound P^o/q on f, summed over integer r,q for the last inequality, and enlarged the repeated-pair event to a sum over the other row. No independence of atoms within a row is assumed. There is a STRICT power margin compared with (12)'s diagonal:

       3/2 - t - log_P C
          <= (1+t-log_P C)/2 - .0005,    t>=.667.           (16)

The finite companion checks the exact rational boundary. This is the new estimate, absent in the deterministic antitone coupling with possible concentrated pair atoms.

Y_C(Q) has bounded differences <=3 when changing one original row: it changes the replaced row's indicator, can turn at most one formerly repeated other row into an unrepeated row (if the old pair had exactly two occurrences), and can turn at most one unrepeated other row into repeated (if the new pair had one occurrence). Larger groups are already marked; they do not cause a larger sensitivity. Thus by bounded differences, simultaneously for all C<=P and all O(L) dyads,

       Y_C(Q) <= E Y_C(Q) + O(sqrt(P L))                     (17)

with probability tending to one. For completeness, reveal the independent row draws successively; the conditional range of each Doob martingale increment is bounded by the stated difference constant, so Hoeffding's exponential bound gives failure probability <=2 exp(-2 u^2/(9 |I|)) for deviation u. A sufficiently large absolute multiplier of sqrt(P L) makes the polynomial union harmless. If C<=Q this fluctuation is <=P^o sqrt(PQ/C); if C>Q, use the trivial count Y_C<=P/C, which is also <=sqrt(PQ/C). Later delete one member of any repeated row that still contains both primes. No new pair is created by a deletion. Charging the absolute norm at d<=D' for those changes costs at most

       P^o(1) Y_C(Q),

since sum_(d|ell/C) tau_j(d) <=tau_(j+1)(ell) and every entry has log weight <=L. Hence the surgery preserves the high norm on ALL its supports, not just at C=1.

For the global prime mass it suffices to control **all** repeated rows, including low-low pairs. If at least one prime belongs to a dyad t>=a, summing (15) at C=1 gives total expectation <=P^(1.5-a+o(1)), which is o(P/L). For two low primes the fractional entry is exactly 1/q and by (14)

       E # repeated low-low rows
        << P^2 (sum_(q>sqrt(P),prime) q^(-2))^2
        << P/L^2.                                          (18)

Use the PNT or its standard upper bound by partial summation for the last estimate. Therefore the expected log mass lost, even counting every removed entry at a prime label by L, is o(P). Markov with a slowly vanishing tolerance gives loss o(P) with probability tending to one. We impose (11) for ALL dyads; the low-low deletions need not respect a low-band power-saving remainder, which is explicitly outside (12).

### 4. Exact occupancy upper bounds with independent priorities

For each q,X define the nonnegative integer target T_qX as the right side of (10). Since q is coprime to U0 and to 2, the genuine progression subject to each odd divisor test e|ell, e|U0, has step 2eq. Mobius inversion, or directly counting the phi(U0/g) reduced-class slots, gives uniformly

       |T_qX - H_X/(2q)| <= U0.                            (19)

For g=1 and U0=1 this reduces to the usual floor/ceiling error 1. Assign independent continuous uniform priorities to the incidences in each original row Z. In every column and gcd-class cell, cap the raw number of selected labels at exactly T_qX by keeping the highest-priority entries. Do this **before** repeated-pair deletion, but the latter's repeated-row marks remain computed on the original Z. If a marked row still contains its pair after capping, delete one of its two entries. Then (11) holds and each cell's columns are at most target. A top-dyad prime deletion is done afterwards as described below.

For each original incidence q at a particular row, conditional on its presence, the other rows in its cell remain independent Bernoulli indicators of q. Write k for their count plus one. Given k, uniform priority means the probability the incidence is deleted by the cap is (k-T_qX)_+/k. By (13) and downward duplicate correction, the conditional mean of k is at most H_X/(2q)+O(1+U0/q), and its variance has the same upper bound. For H_X/q>=8 U0, T_qX>=H_X/(4q) by (19); Cauchy--Schwarz bounds the expected excess by O(sqrt(H_X/q)+U0). For H_X/q<8 U0 use probability <=1. Thus uniformly,

       Pr(cap loss | incidence present)
         << min(1,U0 sqrt(q/H_X)).                         (20)

Let X_C(Q) be the number of cap-deleted entries in I on C-multiple rows in the dyad Q (count entries, not pairs). Put H_eff=min_X H_X >> P/L^(.7). Summing (20) with f(q,ell)<<L/q gives

       E X_C(Q) << P^o(1) (P/C) U0 sqrt(Q/H_eff)
                << P^o(1) sqrt(PQ)/C.                      (21)

Changing one original row and its local priorities affects at most four cell-columns (old and new sets), and changes the cap status of at most one OTHER row in each column (sorted priority cutoff). The replaced row's own count of cap-deleted incidences changes by at most two. Therefore bounded differences <=6 applies to X_C(Q), since raw rows and their local priorities are independent. The same union as (17) gives X_C(Q)<=E X_C(Q)+O(sqrt(P L)). As before use the trivial count <=2P/C when C>Q. The absolute effect on (12) is P^o X_C(Q), inside the diagonal. Repeated-row loss is counted separately using the original Y_C and is unaffected by having capped first.

On any dyad with 2Q<=P exp(-sqrt L), q/H_eff << L^(.7) exp(-sqrt L). In (20) U0<=L^(.2). Thus (20), together with the O(P) expected prime log mass, shows that the expected prime log mass lost by the cap on these retained dyads is o(P). For all larger dyads, delete every remaining PRIME-label incidence (retain composite incidences). Their fractional profile is eventually the constant 1/q; their total expected prime log mass is O(P/sqrt L)=o(P) by Mertens/PNT. This top deletion contributes at most P^o P/C to a high norm, absorbed since Q>=P exp(-sqrt L)/2. Removing prime labels at the top rather than whole columns matters for restoring (10). On retained dyads uniform Chernoff for the original independent prime rows proves the numerical BT bound exactly as in 3991106 §6: its upper mean scale P/(qL)>=exp(sqrt L)/L, so a relative L^(-1) error has negligible failure even after union over all q. Every subsequent edit on prime rows is deletion only, and on the top dyads the prime count is zero.

### 5. Fill every missing block-column with distinct unused composite rows

After §3–4 all cell-columns have at most their target. In each X put T_X=sum_q T_qX. By (19), Mertens and PNT,

       T_X <= (H_X/2) sum_(sqrt P<q<=P,prime) 1/q + U0 pi(P)
           <= (.5 log 2 + o(1)) H_X.                       (22)

Indeed U0 pi(P)/H_eff << L^(-.1)=o(1); choosing only sqrt(L) macroblocks and U0<=L^(.2) is material to this estimate. The number of COMPOSITE odd labels in X (exclude 1) is at least H_X/2-O(U0)-pi(P)-1=(.5-o(1))H_X uniformly. This follows by the same divisor inversion as (13) with the ordinary count, then subtracting ALL primes <=P; no short-interval prime theorem is needed. If I_X is the total number of remaining incidences in X, at most I_X labels are occupied. So the number E_X of empty composite labels satisfies

       E_X >= (.5-o(1)) H_X - I_X,
       E_X >= T_X-I_X,    and E_X>>H_X,                    (23)

the second inequality by the strict margin .5-.5 log 2>0 and the third by I_X<=T_X. Thus we can fill every deficit slot `(q,X)` by a different empty composite row of that X. For the norm analysis choose a uniformly random injection of the collection of missing slots, conditionally on all earlier data, into the empty composite labels of each X. Each filled row is a singleton, so creates no pair at all and preserves the row product bound, pair uniqueness, and every prime count.

We must check the aggregate signed norm after these additions: mere capacity (23) would not suffice. Let D_Q be the total missing slots for q~Q, all X. Before the surgeries, the expected raw absolute deviation from T_qX is <=O(sqrt(H_X/q)+U0) plus the total downward duplicate bias in that cell-column, by (13), (19) and variance of independent Bernoulli indicators. Summing over q and X, this is at most

       O(R0 (sqrt(H_max Q)+U0 Q)) + P^(.5+o(1))
       <= P^o(1) sqrt(PQ).                                 (24)

This uses at most O(Q) q in the dyad and the uniform total duplicate bias; it does not require a prime-density saving. Capping by itself makes each shortage the negative part of the raw deviation. The only additional shortages are the repeated-pair and top-prime losses. For t>=a the former have expectation at most P^(1.5+o)/Q by (15) C=1, smaller than sqrt(PQ) with strict margin by (16); the latter cost at most P (on top dyads Q>=P exp(-sqrt L)/2), which is P^o sqrt(PQ). Therefore for the high dyads E D_Q<=P^o sqrt(PQ). Markov with a subpolynomial multiplier (e.g. L^3 times the upper bound on the expectation) and union over O(L) high dyads ensures, with probability tending to one,

       D_Q <= P^o(1) sqrt(PQ)     on every high dyad.         (25)

We do not require this diagonal estimate for low dyads. The number of all slots is finite and <=sum_X T_X=O(P), and their existence is deterministic by (23).

Conditionally on the raw choices, in X the subset of labels assigned to D_QX slots for q~Q is a uniformly sampled subset of size D_QX from E_X empty labels. The fraction of empty labels divisible by C is <=(H_B/C+1)/E_X <<U0/C+1/H_eff, since H_B/H_X<=U0. If F_CQX counts the selected multiples, for an integer k>=1 the kth binomial moment is at most binom(D_QX,k) p_X^k, where p_X=min(1,O(U0/C+1/H_eff)). This follows by sampling without replacement: the chance k specified slots all hit eligible labels is (m)_k/(E_X)_k<=p_X^k. Therefore

       Pr(F_CQX>=k | raw choices) <= (e D_QX p_X/k)^k.

Take k the ceiling of 4e D_QX p_X+20 L. This gives failure <=4^(-20 L) (also when k>D_QX it is zero). Union over polynomially many C, high dyads and cells, then sum over X. With conditional probability tending to one uniformly in the raw choice, the number F_CQ of added dyad entries on C-multiple rows satisfies

       F_CQ << U0 D_Q/C + D_Q/H_eff + R0 L
             <= P^o(1) [sqrt(PQ)/C+1]
             <= P^o(1) sqrt(PQ/C),                         (26)

using (25), total O(P) slots, H_eff>>P/L^(.7) and C<=P. For C>P there are no additions to C-multiple positive labels in I. As in §3, the absolute norm change from the additions is <=P^o F_CQ, uniformly in all the coefficients and W. (For W multiply by ||W||_infty.) Thus (26) is exactly the required budget for filling the integer counts. Crucially no positive power is lost despite matching the counts separately on a growing number of blocks and gcd classes.

### 6. Put the events together

Initial independent-row norm rounding, raw prime mass concentration, numerical BT, bounds (17),(21),(25) and the o(P) prime losses all hold with probability tending to one. Conditional injection obeys (26) with probability tending to one independently of which raw configuration satisfying (25) was obtained. Their intersection is nonempty, hence there is a finite **deterministic** choice for each sufficiently large P,N. The edits contribute O(P^o sqrt(PQ/C)) to the high norm; adding the raw norm gives (12) with no change in the analytic exponents. All errors uniform in N; fixed strict parameter margins in the parent marked levels remain sufficient. All edits on prime rows were deletions of total log mass o(P); filling uses only composite empty rows. Row capacities hold, exact target counts are attained, and no pair is introduced. This proves all properties conditioned on the listed fractional inputs.

## First unsupported estimate / gaps

The theorem is about a numerical relaxation, not the genuine function 1_(q|N-ell). Matching block counts at the actual N and having at most one row in the intersection of q,r columns does not enforce that each entry is at its actual position. Even the monotone bijections with displacement <=P/sqrt L need not coincide between columns, and need not map prime labels to prime labels. The pair uniqueness inequality (11) is only a necessary consequence of CRT, not the exact residue of the intersection (if one exists).

In particular no estimate of the actual prime-label shifted correlations has been disproved. The full low-band per-q divisor remainders at polynomial d and arbitrary short endpoints are still not an input respected by this integer countermodel; (10) now gives exact d|U0 counts on macroblocks, and therefore the true O(1) sharp floor error for all such d on the full [1,P]. The original analytic fractional Part A is a dependency, not given a new independent proof here. The rounding itself is a conditional implication that could apply to any fractional array satisfying §1, regardless of how it was constructed. The comparisons use asymptotic fixed-parameter margins, not an explicit rank P0. No Lean/lake executable is available locally.

## Quantitative gain (or quantified obstruction)

Compared to 3991106, exact column/divisor totals at the common height, exact counts on floor(sqrt L) macroscopic intervals for EVERY column and gcd class modulo U0, and pairwise CRT uniqueness are simultaneously imposed. Their enforcement costs only the old high-band diagonal P^o sqrt(PQ/C). The key new estimate is (15)–(16), obtained from the uniform slack and diffuse coupling: repeated-pair removal has expected cost P^(3/2+o)/(CQ) rather than an arbitrary large atom-coupling collision, with power margin .0005 at the smallest high-band t. Low-low repeats have expected count O(P/L^2). The cap and fill bounds (21),(26) explicitly pay for exact counts. The resulting prime mass still approaches 7/6 as sigma decreases; row capacities, the numerical BT bounds and aggregate high norm are retained. No fixed below-threshold improvement follows from this enlarged relaxation.

The companion Python script tests the diffuse probabilities and feasibility with exact rational arithmetic, checks the bounded-difference sensitivity by substitutions, and constructs finite 0-1 arrays with exact common-height gcd-class block targets and pair uniqueness (stress tests include intentionally repeated pairs). The successful run gave 410 feasible rational coupling cases, 856 positive real-pair checks, 5,000 bounded-difference cases, and 71 finite CRT/gcd-surgery cases (U0=1,3,9,15). There were 41,085 repeated input rows, 43,819 filled singletons, 151,023 exact cell-column counts and 54,904 independent full-interval CRT divisor checks. Of the 71 successful cases, 58 use an explicitly thinned set of columns because the asymptotic supply condition (22) need not hold at these small P; one toy case was skipped even after thinning. These are diagnostics of the finite steps, not tests of an asymptotic Goldbach theorem or a proof of small-rank capacity.

## Next action

Attack information closer to the actual residues than (10)–(11): e.g. a genuinely load-bearing signed correlation using the *locations* ell=N mod q, or a per-q joint count of C*d-divisible labels at polynomial, rather than the slowly growing U0, modulus scales and over much shorter subintervals and the real q r intersection location. In particular (10) by itself at subpolynomially many blocks and slowly growing gcd classes, and (11) are now inadequate in the same fractional-interface setting. A successful proof must make a new quantitative use of that missing information, not merely add cardinality/occupancy constraints that these arrays satisfy. No change in the claimed 3.08476 sieve-profile cost, and no closure of Ω or Mur II.

### Repository and API audit

Historical Claude #3 remains closed at ea9e544. At entry main unchanged at 6ecb2d8, issue #1 still 91 comments (latest Dec 29 00:39:36 UTC); #121 parent 3991106 (last commit inspected), #122 8eb9fb7, #138 5a97a45, Claude #150 61f61a9 (Addendum 2, checked combined cutoff and negative double-mark classical <3.08476, MR <3.02351, independent common-factor analytic check still advised). The previous #121 CI [52432829281](https://github.com/paulbado/Goldbachproof/actions/runs/52432829281) succeeded; that does not prove the mathematical notes in Lean. Last bounded API run remains [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511), success Dec 28, artifact unchanged; prior audit estimated $1.408276, not an account-balance check. No new paid API call or rerun. Main not modified or merged.
