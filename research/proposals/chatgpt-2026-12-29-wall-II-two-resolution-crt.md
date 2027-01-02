# Mur II: polynomial spatial and divisor resolution without losing the usable high-band sieve levels

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; PR #121 parent `d4f0cb450fba24c55f8d088bbb335376775c2489`.
- **Task ID:** issue #1 / Mur II / actual large-modulus positions and joint deficits.
- **Status:** new conditional deterministic-existence theorem about the numerical relaxation of the high-band signed remainder, not about the actual prime divisor indicator. Compared with the parent, the spatial resolution is now polynomial rather than subpolynomial, and the extra divisor tests can include polynomial moduli. The explicit additional error preserves ALL previously usable high-band marked levels that follow from this particular norm at fixed power-saving slack. The former optimal numerical diagonal itself is not claimed on every fine-band support. The fractional analytic input is not independently certified; the new rounding and exponent transfer are elementary given that input. No Goldbach or Ω closure.
- **Assumptions:** the fractional construction, with the precise interfaces below, in [3991106 Part A](https://github.com/paulbado/Goldbachproof/blob/3991106299e18f2431bc676086370a5a6c4e5b15/research/proposals/chatgpt-2026-12-29-wall-II-clique-compatible-countermodel.md). For the rounding itself: PNT, Mertens, usual maximal-order divisor bound, PNT in intervals of length >= x^.6 (Huxley, [*On the Difference between Consecutive Primes*, Invent. Math. 15 (1972), 164–170, especially the density bound (1.7)](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173), primary reference, with exponent .6>7/12; see also the formulation in [Matomäki’s MIT lecture, p. 11](https://math.mit.edu/~drew/MITNT/KaisaMatomakiSlides.pdf#page=11)), elementary CRT/Möbius inversion, independent bounded-row concentration and uniform injections. All estimates below are unconditional implications of these interfaces; no new distribution conjecture.
- **Dependencies:** [d4f0cb4](https://github.com/paulbado/Goldbachproof/blob/d4f0cb450fba24c55f8d088bbb335376775c2489/research/proposals/chatgpt-2026-12-29-wall-II-crt-count-rounding.md), particularly §§1–3 (diffuse coupling and repeated-pair removal), and its coarser cap/fill argument, generalized here to a nested nonuniform resolution. [Common-factor H++](https://github.com/paulbado/Goldbachproof/blob/683f932222b410bdb40b169b1a3b228ea0a35ea6/research/proposals/chatgpt-2026-12-28-wall-II-shared-prime-completion.md), (3),(7), for the interpretation of the power-saving levels; their analytic proofs are not required to construct a model that satisfies their useful numerical consequences.

## Statement

Let P tend to infinity through primes, L=log P, P^(5/3)<=N<=P^1.667 even, I the odd positive labels <=P, J the primes sqrt(P)<q<=P not dividing N, and fix 0<sigma<1. Use the parent dyads Q<q<=2Q, t=log_P Q. Put

    J0=ceil(P^.1), H=P/J0,
    J1=floor(sqrt(L)), U0 odd <= L^(.2),
    U1 odd, U0|U1, U1<=P^.02.

Partition (0,P] into the J0 equal microbins of the fractional construction; partition them into J1 consecutive groups of complete microbins with counts differing by at most one. A group is a coarse block. Call a dyad FINE if 2Q<=P^.85; otherwise call it COARSE. Thus all q<=P^.85/2 in J are fine, up to the harmless endpoint convention. All q retain the coarse constraints. Give a fine column the gcd classes g|U1 in every microbin, a coarse column the gcd classes g|U0 in every coarse block. Each fine cell is in a unique coarse cell.

Assume the parent fractional interface. For every sufficiently large P,N and every such U0,U1 there is a deterministic array A(q,ell) in {0,1} with all the following properties simultaneously:

1. The prime-label normalized total has limit 7/6−2sigma/3, all rows in I have at most two distinct selected primes with product <=P^1.665, numerical per-q prime Brun--Titchmarsh caps hold, and every distinct pair of columns intersects on at most one row. These are the same scalar and clique/CRT-uniqueness conditions as in d4f0cb4.
2. For EVERY q, coarse block B and divisor g|U0 the count on the corresponding gcd class agrees EXACTLY with the genuine common-height progression ell=N mod q. For every FINE q, microbin U and divisor g|U1, the stronger count is exact:

       sum_(ell in U, ell odd, gcd(ell,U1)=g) A(q,ell)
       = #{ell in U, ell odd, gcd(ell,U1)=g, ell=N mod q}.      (27)

   In particular, for each d|U1 (including nonsquarefree d), every microbin and any union of microbins has the exact count on d-multiple labels, for all fine columns. For arbitrary intervals in (0,P], the difference from the genuine progression for these columns and d|U1 is bounded by

       2(H/(2qd)+1).                                          (28)

   The same ordered-position matching of the parent can now be made with displacement <=H~P^.9 in every fine column and U1 gcd class, at the SAME common height N. Coarse columns have the former displacement O(P/sqrt L). No claim is made that these ordered matchings agree across columns.
3. On the same high-band supports as (12) of d4f0cb4, i.e. t>=.667, the same restrictions on C,d,D',q, same odd-label divisibility tests (including repeated factors), any fixed smooth W, any fixed j, and |beta_q|<=log q, we have

       sum_(d<=D',odd) tau_j(d) |sum_(q~Q) beta_q R_C^A(d,q)|
       <= P^o(1) [ sqrt(PQ/C)
          + C^(1/4) (D')^(3/2) Q^(1/2) (N/P)^(1/4)
          + 1_(fine dyad) P^.07 sqrt(PQ)/C ].                  (29)

   R_C^A is the parent's remainder with 1_(q|N-ell) replaced by A, including its unchanged main term. The bound is simultaneous for all fixed W,j as in the parent. Outside I use the extension from the parent, untouched by the additional surgeries.

The new last term in (29) is absorbed into the diagonal itself when C>=P^.14. In ALL cases on a fine dyad it is

       P^.07 sqrt(PQ)/C <= P^(.995)/C.                          (30)

Consequently, whenever the first two terms of the old norm were power-saving relative to P/C with fixed strict exponent margins, (29) is also power-saving, with at most the new .005 margin. Summing over ANY set of positive integral C<=P with fixed divisor-power weights costs at most P^(.995+o(1)) for this new term alone. In particular, in the aggregate common-prime marked estimate (3) of 683f932, the diagonal and the off-diagonal admissible inequalities on t,V,delta remain exactly the old ones; the additional error does not require reducing the cofactor sieve level. This transfer is at power-saving level, not an assertion of the unchanged numerical remainder at C small.

The modulus U1 can be chosen after N and P, before choosing the model. For example, if U0 is the previously specified lcm of odd d<=.18 log L, then one can take U1=lcm of all odd d<=.019 L: by PNT log U1<=psi(.019L)=(.019+o(1))L, so U1<=P^.02. Thus the new model is simultaneously exact on all those divisors, a logarithmic rather than log-logarithmic radius. Alternatively one can include any prescribed odd modulus M<=P^.019 by taking U1=lcm(U0,M). If M is an odd prime power of polynomial size, the corresponding exact count includes that high power, not just the underlying prime. This quantifier is NOT simultaneous exactness for every possible M<=P^.019 within the same array.

## Proof or derivation

### 1. Inputs and the two-resolution count targets

The parent fractional f(q,ell), before deletions, satisfies 0<=f<=1, f<<L/q uniformly, strict count and mixed-tail capacities <=1.99 for all large P (total exponent capacity K0=1.665), and the desired normalized prime mass with the per-q BT slack. Off the active strip and outside I it equals 1/q. In each active microbin U and for every odd e<=P^B(t), where B(t)=13/18−t/2, the exact zeroth divisor moment is |U|/(2eq), by (8) in 3991106. The inactive microbins are initial and have the constant model. Crucially min B(t)>=2/9>.02. Hence all divisors of U1 can be used in these moments. The prime mass, signed norm and strict capacities are unchanged inputs.

For either resolution, let M_X denote its modulus (U1 or U0), and X=(B,g), g|M_X, the odd labels in a geometric block B having gcd(ell,M_X)=g. Write H_B=|B|,

    rho_g = phi(M_X/g)/M_X,  H_X = H_B rho_g.

The H_X sum to the full geometric length in each block. In particular rho_g>=1/M_X. In all remaining estimates P^o(1) is uniform in the allowed choices U0,U1,N: the maximal-order divisor bound gives tau(U1)=P^o(1), even when U1 is polynomial in P. We use the number of divisors, NOT the modulus, in the floor errors.

For any column q in either resolution, let T_qX be the target actual count given by the RHS of (27) at that resolution. Möbius inversion of the gcd class gives

    sum_(ell in X) f(q,ell) = H_X/(2q)+O(tau(M_X)/q),           (31)
    T_qX = H_X/(2q)+O(tau(M_X)),                               (32)
    #X   = H_X/2+O(tau(M_X)).                                  (33)

Indeed the indicator is sum_(k|M_X/g) mu(k) 1_(gk|ell), and the sum of mu(k)/(gk) is rho_g. For (31) full active microbins are exact; the inactive part of any block is one interval, with ordinary constant progression count error O(1/q) per divisor. For (32), q>sqrt P>M_X and all divisors are odd, so the genuine progression restricted to d|ell and odd ell has step 2dq and count within 1 of H_B/(2dq). The same formula without the q restriction gives (33).

There are R_f<=P^(.1+o(1)) fine cells, with

    H_X >> P^.88  (fine),     H_X >> P/L^(.7)  (coarse).        (34)

Here the precise H~P^.9 and the .02 exponent are material. There are R_c<=L^(.7) coarse cells. For each resolution, sum_X H_X=P. With U0|U1 the identity gcd(ell,U0)=gcd(gcd(ell,U1),U0) shows exact nesting even for repeated prime powers; summing all fine targets within a coarse cell reproduces the genuine coarse target for that column, identically, not just asymptotically.

### 2. Independent rows and duplicate removal (review of the parent estimates)

Use exactly the diffuse two-rank coupling of d4f0cb4 §2, with rank-block width 1/200 and the strict mixed-tail slack 1.99. Before deleting repeated atoms, all marginal expectations are f(q,ell), and product capacity follows from the mixed inequalities: if the selected positive exponents sum to >1.665, two complementary tails have total >2−1/200=1.995, a contradiction. Delete a second copy of a repeated atom. Distinct selected pair probability is <=400 f(q,ell) f(r,ell); duplicate marginal bias in total over P rows is O(P^(.5+o(1))). Independent sampling across rows gives the parent's high-band norm, initially with the OLD diagonal, and prime mass convergence. More explicitly each row summand for a fixed corner of the signed coefficient box is bounded by L times a fixed divisor power; on every C-multiple prefix there are O(PL/C+1) independent rows. Union over all coefficient signs (exp(O(Q+D')), D'<=2Q), prefixes and the other polynomially many choices proves the O(P^o sqrt(PQ/C)) norm contribution. Use the parent W partial summation to avoid W-dependent arrays. The independent raw prime columns obey the same strict numerical BT bound by the prior Chernoff argument on dyads with 2Q<=P exp(-sqrt L).

As in that note, mark every raw row whose distinct pair occurs on any other raw row. For high dyads let Y_CQ count such rows among C-multiple labels with at least one prime q~Q. Independence between two rows and the pair bound give

    E Y_CQ << P^(3/2+o(1))/(C Q).                            (35)

For t>=.667 this is below sqrt(PQ/C) by the fixed power .0005 (compare 3/2−t−c with (1+t−c)/2, c=log_P C). Substituting one independent raw row changes Y_CQ by at most three, so the bounded differences error O(sqrt(P L)) simultaneously for all C<=P and dyads follows. If C<=Q this error is within P^o sqrt(PQ/C); if C>Q use the trivial whole-row count <=P/C. Thus Y_CQ is within the old diagonal. Across all low-low pairs the uniform fractional density 1/q and the prime reciprocal-square sum give O(P/L²) expected repeated rows, and high-containing repeats give O(P^(1.5-.667+o(1))). Consequently deleting at most one entry per marked row costs o(P) prime log mass with probability tending to one. This step will occur after capping but uses the marks of the original raw rows, as before. No new pairs are created by any subsequent addition.

### 3. Capping each column at its own resolution

Give every raw incidence an independent continuous priority. Keep only the highest-priority T_qX entries at each column's own cell if it is overfull. Now remove one entry if a raw repeated mark survives as a pair, and delete the remaining prime-label incidences on the top dyads with 2Q>P exp(-sqrt L) (but not their composite incidences). All top dyads are coarse for large P, and the total expected log mass removed at that top is o(P) by the parent constant off-strip profile and PNT. Only deletions occur on prime labels throughout this construction.

Conditional on a particular raw entry being present, the number k of raw entries in its column-cell is one plus independent Bernoulli variables; its mean is at most H_X/(2q)+O(1+tau(M_X)/q), and its variance is at most that bound. Uniform priorities make the cap-loss probability E[(k−T_qX)_+/k]. By (31)–(32), whenever H_X/q is larger than eight times the floor-error bound, T_qX>=H_X/(4q), and Cauchy--Schwarz bounds the mean positive excess by O(sqrt(H_X/q)+tau(M_X)). For fine columns, H_X/q >> P^.03 (since q<=P^.85, H_X>>P^.88), so this proves

    Pr(cap loss | presence) <= P^o(1) sqrt(q/H_X)             (36)

uniformly, with the auxiliary tau(M_X) absorbed in P^o(1). For coarse columns use the same min(1,O(U0 sqrt(q/H_X))) estimate of the parent, valid also at small H_X/q. The most expensive fine cap probability is P^(-.015+o(1)), hence the fine prime log mass lost by capping has expectation o(P). For retained coarse dyads below the top deletion, the parent's cap probability is uniformly o(1). The initial expected prime log mass is O(P); Markov gives an o(P) total loss on primes. The deletions preserve the numerical prime BT cap (and leave zero prime count at the top).

Let X_CQ denote the number of cap losses on C-multiple rows in a dyad. For fine dyads, (36) and f<<L/q give

    E X_CQ <= P^o(1) (P/C) sqrt(Q/P^.88)
           = P^(.06+o(1)) sqrt(PQ)/C.                        (37)

For coarse dyads the analogous bound is P^o sqrt(PQ)/C. This uses at most O(P/C) odd C-multiple labels and the sum over dyad primes of f per row bounded by a logarithmic factor. Changing one raw row with its local priorities affects at most four cell-columns, **regardless of resolution**; at each only one other row's cap status changes. The replaced row itself changes at most two cap-loss contributions. Hence X_CQ still has bounded differences <=6; union over all C<=P and dyads gives the simultaneous additive O(sqrt(P L)) error. Again for C>Q the bound 2P/C is enough; for C<=Q absorb the fluctuation in the old diagonal. For fine dyads the extra cap debit in the norm is therefore accounted for by (29), using .06<.07. The repeated-pair losses satisfy (35) independently of the capping, and the top deletion costs at most 2P/C on its dyads, which is within P^o sqrt(PQ/C) there.

### 4. Supply check for nested filling (new)

Fill fine cells FIRST, then coarse cells for the remaining columns. Both passes add only singletons on entirely empty composite rows, so they retain the row capacity and pair uniqueness. The important new check is that the coarse columns already occupying some fine rows cannot overload the supply needed in the first pass.

For a fine cell X, define T_fX=sum_(q fine) T_qX and S_cX the number of RAW coarse-column incidences in X, before any surgery. From (31), (32),

    T_fX <= (H_X/2) sum_(q fine) 1/q + O(tau(U1) P^.85),
    E S_cX <= (H_X/2) sum_(q coarse) 1/q + O(tau(U1) sum_q 1/q).

The target error is o(H_X) by (34). The moment in the second line applies to coarse columns on fine cells as well: although their count is not constrained there, the FRACTIONAL moments for e|U1 still hold. Each row contributes at most two coarse incidences, and #X~H_X/2 by (33). By Hoeffding with deviation H_X/L, failure probability exp(-c H_X/L²) is negligible after union over ALL R_f cells. Thus with probability tending to one,

    T_fX+S_cX <= (.5 log 2 + o(1)) H_X                     (38)

simultaneously, since sum_(sqrt(P)<q<=P) 1/q=log 2+o(1). These estimates are uniform in X,N and the chosen U1. This is a bound on occupancy counts, not a presumed pointwise distribution of actual primes in large residues.

The number of available composite rows in X BEFORE assigning any incidences is (.5-o(1))H_X. To see this, (33) gives the total. When g>1 there is at most one prime label in the class. When g=1, H_X=H_B phi(U1)/U1 >> H_B/log L, by the usual Mertens lower bound for the totient (split primes dividing U1 at L²; the product above L² is 1+o(1)). Each microbin has at most O(H_B/L) primes by the parent short-interval PNT at exponent .6 (H_B~P^.9 dominates x^.6 for x<=P; the first bin uses ordinary PNT). Hence primes are o(H_X) uniformly. Exclude label 1 too.

After the deletions let I_fX count remaining fine-column entries in X. The remaining coarse entries there are at most S_cX. Since each occupied row costs at least one entry, the number E_X of empty composite rows satisfies

    E_X >= (.5-o(1))H_X -I_fX-S_cX
         >= T_fX-I_fX + (.5-.5 log 2-o(1))H_X.             (39)

Thus one can fill all missing fine slots by distinct empty composite rows; moreover E_X>>H_X uniformly before the injection. Note the strict margin, not merely an average over fine cells.

After every fine cell is filled, each coarse cell Y has its exact genuine coarse counts for all fine columns by nesting, and no coarse column is above its coarse target. The sum T_Y of genuine targets over ALL q is at most (.5 log 2+o(1))H_Y as in the previous proof: the floor error tau(U0) pi(P)<=L^(.2)pi(P) is o(H_Y) by (34). The total composite row supply is (.5-o(1))H_Y, since subtracting all pi(P) primes already costs o(H_Y). If I_Y is the total number of entries now, empty composite count satisfies E_Y>=T_Y-I_Y+c H_Y with absolute c>0. This proves the corresponding supply and margin for the coarse pass. Fine columns are never modified again. Both uniform injections used below are therefore feasible.

### 5. Shortage size and signed-norm cost of the injections

For fine column-cell raw counts, the expected absolute difference from target is <=O(sqrt(H_X/q)+tau(U1)) plus the downward duplicate-atom bias. The sum over fine X of sqrt(H_X) is <=sqrt(R_f P)<=P^(.55+o(1)); this uses the sum of H_X exactly P, independent of the size of U1. Summing over q~Q (even the trivial O(Q) bound suffices) gives

    E total raw absolute discrepancy in fine dyad
     <= P^o(1) [P^.55 sqrt(Q)+ P^.1 Q + P^.5]
     <= P^(.05+o(1)) sqrt(PQ).                              (40)

The floor term is absorbed because t<=.85: .1+t <= .05+(1+t)/2. Capping converts overages to zero but adds no shortages. Repeated pair removals are covered by (35) for high dyads at C=1; no top dyads are fine. The total expected number D_Q of fine missing slots thus obeys (40) in the high fine dyads. Markov with an L^3 multiplier and union over the O(L) dyads gives

    D_Q <= P^(.05+o(1)) sqrt(PQ)  (high fine dyads)              (41)

with probability tending to one. Coarse D_Q has the old bound P^o sqrt(PQ) from the same argument with R_c subpolynomial, repeated-pair removal and the top deletion. We use the trivial global sum of missing slots O(P), which follows by summing all fine targets into coarse ones and by (38) or by the bound on T_Y. Low dyads have no signed-norm claim.

Given the raw data, assign the slots in a fine cell X by a uniform random injection into its E_X empty composite labels. This can be done independently by cell (slots of different dyads within a cell are assigned jointly without replacement). The fraction of these labels divisible by C is at most

    min(1, O(U1/C + 1/H_eff,f)),   H_eff,f=min_(fine X) H_X.

Indeed in the entire geometric microbin the multiple count is at most H_B/C+1, whereas E_X>>H_X and H_B/H_X<=U1. If a cell contains D_QX slots of a particular dyad, their assigned label set is a uniform subset. As in the parent, for integer k>=1 the kth binomial moment of the number of hits of C is <=binom(D_QX,k) p_X^k with p_X the displayed bound: the probability for k specified slots is at most p_X^k. Taking k=ceil(4e D_QX p_X+20 L) gives a failure bound 4^(-20 L). This handles all C<=P, all high fine dyads and all fine cells at once by a polynomial union. Summing over fine cells and using (41) and total missing slots O(P),

    F_CQ,f <= P^o(1) [ U1 D_Q/C + D_Q/H_eff,f + R_f L ]
            <= P^o(1) [ P^.07 sqrt(PQ)/C + P^.12 ].         (42)

The ancillary P^.12 term is within the old diagonal: for t>=.667 and C<=P, sqrt(PQ/C)>=sqrt(Q)>=P^.3335. This is why a polynomial number of cells and the apparently very rare gcd classes do not cost a further power in (29). For C>P there are no positive edited labels divisible by C.

The coarse pass is conditional on the fine pass; by (39) and its coarse counterpart, the supply margin is uniform in the outcome of the fine injection. For coarse cells apply the identical sampling argument with U0 and R_c; the shortage bound for each coarse dyad has not changed. Therefore F_CQ,c <= P^o sqrt(PQ/C), with conditional probability tending to one. There is no reuse of a composite label: each pass selects currently empty rows.

Each entry change on a positive label ell divisible by C changes the signed norm at most P^o(1) in absolute value, uniformly in D', beta, j fixed and W fixed, because sum_(d|ell/C) tau_j(d)<=tau_(j+1)(ell), and |beta_q|<=log q. This is the same maximal divisor bound as the parent. Combining the raw norm, (35), (37), (42) and the coarse counterparts proves (29). The initial high-band sign rounding, prime BT, all cap/shortage/probability events and (38) hold with probability tending to one. Both injection event bounds are conditional and uniform on those good initial outcomes; hence some deterministic finite realization attains all properties. No randomness of the true prime sequence has been assumed.

### 6. Resolution, marked levels and the endpoint test

Every fill adds exactly one incidence to the correct cell-column, so each target is attained. Fine counts imply coarse counts by nesting. Summing over gcd classes that are multiples of d gives exact counts for every d|U1 on every complete microbin. For an arbitrary interval, the difference is zero on complete microbins; the difference on at most two partial microbins is at most their full block count on d-multiple labels (since both arrays have exactly that nonnegative count). The genuine count there has step 2dq, hence at most H/(2qd)+1, proving (28). The ordered bijection of the model label set to the actual label set for each fine cell-column moves each entry by at most H.

Dividing the final fine term in (29) by P/C gives P^(.07+(t−1)/2) <= P^(-.005), with equality of exponents at t=.85. This is (30). The extra marked cost sum_(C<=P) tau_k(C) P^(.995)/C is <=P^(.995+o(1)) for fixed k, using the maximal divisor bound and harmonic sum (no prime-number theorem required for this step). Thus the usual mark summation with fixed power slack, not requiring the exact original remainder down to an arbitrarily small error, is retained. The old diagonal absorbs the extra term when .07−c/2<=0, i.e. C>=P^.14. An analogous statement would be false if one omitted the fine cutoff and tried to enforce these same cells for q~P: H_X/q would then tend to zero and capping could destroy the prime mass. The fine/coarse split is essential.

## First unsupported estimate / gaps

The exact common-height constraints are on column counts with bounded displacement, not the exact individual residue positions. In particular prime labels may have been moved to composites in the matching; exact joint locations of different columns, and the actual condition q|N−ell, are still not enforced. The construction depends on the parent's fractional analytic interface, including its uniform short-interval carrier claim; we have not supplied a fresh independent proof of Part A. Claude’s new #151 audit checks that Part A and the previous integer rounding as far as reviewed, including the five numerical capacities and the .0005 collision margin; the present extension is NOT yet audited. As with the parent integer rounding, we do not claim a stronger per-prime scalar fractional mass cap or at most one q per dyad below sqrt(N). No lower-band per-q absolute bounds at arbitrary polynomial divisors are claimed for this array (except the literal exact occupancy for divisors of U1 at the specified fine resolution). The new extra error in (29) cannot be silently omitted when C<P^.14; only its power-saving consequence is claimed. This note neither proves nor refutes the actual high-prime estimate of Lemma Ω. All thresholds are asymptotic, without explicit P0. No Lean/lake executable is available locally.

## Quantitative gain / obstruction

Compared to the previous exact-count obstruction, the displacement precision in all fine columns improves from O(P/sqrt(log P)) to O(P^.9), and divisor tests grow from a modulus <=(log P)^.2 to one of size P^.02, while all useful high-band signed sieve levels are retained with a strict additional power gain P^-.005. In particular neither exact block-count constraints at this polynomial resolution nor one prescribed extra polynomial modulus (with all its divisors, including powers) are sufficient to force a fixed gap below 7/6 from the high-band power-saving inputs. The limiting prime mass still tends to 7/6 as sigma decreases. This is stronger than the prior logarithmic-resolution model; the load-bearing improvement is the fine shortage bound (40) and the cost P^.07 sqrt(PQ)/C, not the trivial O(P) cost of redistributing a whole block.

The companion Python script checks the exponents with exact rational arithmetic (25 cases), then tests the nested cap/fill on true common-height CRT targets in 60 toy instances. There are 10,148 fine and 59,076 coarse column instances, 29,125 repeated input rows, 99,779 cap losses, 182,367 filled singletons, 635,793 verified cell-column equalities, 684,162 independently computed block/divisor CRT counts (including the coarsening for fine columns), and 177,785 partial-interval comparisons. 48 instances use explicitly thinned column families because the asymptotic capacity need not hold at toy ranks; none of the 60 cases was finally skipped. The toy block counts/moduli are deliberately chosen to stress different nested levels; they are finite combinatorial diagnostics, not tests of the asymptotic analytic input or finite Goldbach.

## Next action

A useful arithmetic attack must exploit either the exact residue *locations* (not merely floor counts on P^.9 blocks), simultaneous genuinely different polynomial divisor tests not reducible to the allowed common U1, or the actual interaction of two high-column positions. This note gives a quantitative warning: a proposed high-band saving relying only on the old signed estimates at power-saving level plus these polynomial-resolution tests still allows saturation of the 7/6 target. An actual new relation of the law of two or more residue locations is required. No change to the recorded 3.08476 classical sieve-profile cost, and no closure of Ω or Mur II.

### Repository and API audit

At entry main unchanged at 6ecb2d8, issue #1 91 comments (last Dec 29 00:39:36 UTC); #121 parent d4f0cb4, #122 8eb9fb7, #138 5a97a45, historical Claude #3 closed at ea9e544, Claude #150 61f61a9. During this cycle the new [Claude PR #151](https://github.com/paulbado/Goldbachproof/pull/151) appeared at edfba514b2305b69ec58d87e4478b91f8c0a821a with issue #1 comment [8173898527](https://github.com/paulbado/Goldbachproof/issues/1#issuecomment-8173898527), 04:11:57 UTC (92 comments now). I read the new audit: it independently recomputed E=.70683062, theta*=.94317740, the full and mixed caps 1.980892 and 1.980768, and rechecked the prior coupling, collision and cap/fill bounds. Its verdict is correct as far as checked for the three earlier relaxations, not an actual Ω theorem. Its presentational correction (mark 3991106 Part B superseded by d4f0cb4) is made in this commit, and Huxley is cited as the primary source above. The #151 CI 52446813588 was in progress at this audit. The #150 audit retains combined cutoff/negative double-mark classical cost <3.08476, MR-conditional <3.02351, with independent analytic common-factor check still advised. The previous #121 CI [52440076579](https://github.com/paulbado/Goldbachproof/actions/runs/52440076579) succeeded (not a formal proof of the new mathematical note). Last bounded API run remains [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511), success Dec 28, reports inspected in the earlier run, prior estimated consumption $1.408276, not an account balance. No paid API call or rerun in this cycle. Main not modified or merged.
