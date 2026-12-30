# Wall II — common conditional bin-slack allocation and an exact joint-static counterprofile

- **Author (lane):** ChatGPT arithmetic/combinatorial deficit lane for PI Idriss Olivier Bado, independent of the paid campaign.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research:** PR #121 ad27f92e0ba3ff020ecc7504630995eb299362bb, residual-tuple transport 42d7b2baaae42e8e3a20899d847c952b1120dddd and bin-slack capacity 4061d4d570f9a741e49938c3ba5c45f67f9ff771. This work uses the exact local copies of these companions and the prior 56 PSD direction and 687 static row generators. It also uses their audited prerequisites (BV, reciprocal-prime Mertens and cofactor harmonic domination); no new distribution hypothesis. PR #161 independently checked the prior harmonic inequalities but not the present coupling.
- **Task:** issue #1 / Wall II / joint complementary deficits, scalar saturation at K=5/3.
- **Status:** proved a new necessary *joint* first-moment family, necessary and sufficient for the existence of one common allocation on a finite coarse abstract profile. Exact construction and verification of a 297-positive-atom profile passing the 149 equality boxes and all 7,692 static inequalities, then exact rejection of that same profile by a simple seven-term member of the new family. This is a strict separation of the tested static model, not a global exclusion or an arithmetic counterexample. Full PSD compatibility and global first unsupported estimate remain open. No executable Lean/lake, no paid API calls.

## Statement

Keep the bin notation and small-factor log model of 4061d4d. Put A=w-R-Σ L_j n_j and let x_j=S_j-L_j n_j be the within-bin slack. Neglecting repeated big factors as justified previously, every row has

    0 <= x_j <= (U_j-L_j)n_j = Δ_j n_j,  Σ_j x_j=A.

For every fixed tuple c, let T_c(n)=Π binom(n_j,c_j), and take the strictly eligible pairs (c,j) with Σ c_k U_k + U_j < h. The all-row conditional first moments are exactly

    m_cj = E[T_c x_j]
         = μ(c)(1+c_j/λ_j)(Δ_j-L_j λ_j),   λ_j=log(U_j/L_j).

The proof of this identity is the one in 4061d4d (one extra prime insertion or one of the previously selected primes, all strict BV budgets). The empty tuple is included. Distinct-prime insertion moduli, primes dividing N, squareful large factors, and fixed cutoff conditions are handled there; no extra analytic error estimate is needed for the limiting consequence below.

For an arbitrary real array β=(β_cj) on this *whole* finite eligible set, define the row's bin score

    Q_j(n;β) = Σ_c β_cj T_c(n),

and the support function of the bounded simplex

    H_β(n,A) = max{ Σ_j Q_j x_j : 0<=x_j<=Δ_j n_j, Σ_j x_j=A }.

**New coupled inequality, for every fixed β:**

    Σ_(c,j) β_cj m_cj <= E[ H_β(n,A) ].                       (*)

The max may be evaluated exactly using decreasing Q_j order: assign successive bins min(remaining A, Δ_j n_j); this rule applies without a sign restriction on β or Q. The previous 409 subset inequalities correspond to choosing a single c and β_cj=1 for j in a chosen subset (all others zero); their right-hand sides then become E[T_c min(A,Σ_D Δ_j n_j)]. In contrast, (*) permits simultaneously nonzero coefficients of distinct tuples.

## Proof, uniformity, and finite characterization

On each row of the exact factor model, multiply the actual x_j by Q_j and sum. The actual slack vector belongs to the above bounded simplex, so the sum is at most H_β. Average and use the exact conditional moment identities. The passage to the arithmetic limit is justified by all fixed parameters, finitely many c,j, and bounded scores at fixed η,K; the same exceptional-row costs as in 4061d4d remain o(1) uniformly in N. Off scalar saturation use actual small-factor log w, not K on complementary rows. There is no adjustable β depending on P in the proof.

The greedy rule follows by an exchange: if a bin of larger score has spare capacity and a lower-score bin has positive x, transfer the minimum of spare capacity and that positive allocation to the former. This weakly improves the objective, and in finitely many such transfers gives the lexicographic greedy allocation, including ties and negative scores.

For a fixed finite coarse profile { (atom i, mass p_i) }, one common slack allocation simultaneously realizing all m_cj exists if and only if (*) holds for every β. Indeed, the Cartesian product of the bounded simplices at each atom is a nonempty compact convex polytope (provided 0≤A_i≤Σ Δ_j n_ij). The linear map x↦(Σ_i p_i T_c(n_i)x_ij) has a compact convex image C. The support function of C is Σ_i p_i H_β(n_i,A_i) because each atom's allocation may be optimized separately. For completeness, if a target m is not in C, choose its closest point y∈C. Convexity and minimality give (m-y)·(z-y)≤0 for every z∈C; β=m-y then has β·m- sup_(z∈C)β·z≥||m-y||²>0. Thus a target lies in C iff it satisfies all its support inequalities. This is a consistency criterion only for *first-moment within-bin sums* at the finite coarse level. It does not imply a compatible tuple exponent distribution, joint PSD, selected harmonic domination, prime arithmetic realizability, or a closed global budget.

For rigorous arithmetic outward cuts, use the enclosing intervals m_cj∈[m^-_cj,m^+_cj] from positive rational bounds for μ and λ. The target lower bound for signed β is Σ β_cj m^- for β>=0 and Σ β_cj m^+ otherwise. The greedy row coefficient uses only rational n,A,Δ when the column is rational; its validity is universal on the coarse polygon, not restricted to a sampled grid.

## Simultaneous numerical search and exact witness

The companion all-cuts-search constructs 9,393 admissible candidate columns (503 pattern/group pairs before optimization), including support from prior candidates and a deterministic sample of expanded support generated using SAMPLE=200, NMAX=8500, seed 202612302210. Start with all inherited 743 upper rows and 149 equality rows, then retain the complete new static matrix and add worst violated rows in batches. All counts are:

| Upper row family | Count |
|---|---:|
| prior split PSD directions | 56 |
| H lower/upper, Sgap, Sloc, Ssl | 687 |
| residual marked score | 2180 |
| hidden tuple positive part | 2180 |
| hidden tuple tail | 2180 |
| bin slack subset | 409 |
| **Total** | **7692** |

The floating solver finds a common normalized static margin .03072277734446394 after nine active-row LP solves (final 1476 working rows); its 297 positive atoms pass the complete static matrix, not just the working rows. Floating arithmetic is only used to propose the support.

The exact independent check reconstructs all coefficients and analytic cap endpoints. On that support, a weighted QR chooses a 149-column basis, approximate inverse rounded rationally and checked by the exact weighted infinity-norm Neumann argument from the previous verifier. It establishes: rho < 6.807e-8, beta <1.186e-9, relative basis-only correction q <1.186e-9 and all corrected weights >6.05e-8, for every equality target in the stipulated interval box. All 7,692 upper rows remain satisfied after that correction. For each row, the exact upper enclosure is Σ_i p_i a_i+Σ_basis q p_i |a_i|. The minimum absolute strict slack for each new family is at least 1.237e-12 (residual), 2.474e-12 (tuple positive), 3.710336e-9 (tail, decimal equality is just display), .0001388936486284 (bin slack). These are finite coarse-model results, **not** certified full PSD or Hall window compatibility.

The raw floating candidate is `gold-all-cuts-static-mid-rowgen.json`; the exact finite interval witness is `chatgpt-2026-12-30-wall-II-all-cuts-static-witness.json`. No old witness was overwritten.

## A new seven-term obstruction to that joint-static witness

Set bin indices 0-based, so bin 0=(.05,.10], bin 1=(.10,.15], etc. In (*) use only the following coefficients, all other β zero:

| c | j | β_cj |
|---|---:|---:|
| 0 | 4 | 1 |
| 1 | 4 | 3/2 |
| 4 | 0 | 1 |
| 4 | 1 | 1 |
| 0,1 | 2 | 5/4 |
| 0,2 | 1 | 1/2 |
| 1,2 | 0 | 1/2 |

Here e.g. c=0 means *one factor in bin 0*, not the empty tuple; c=0,1 means one factor in each of the two bins. All seven pairs satisfy strict insertion budget (the largest upper sum among them is .45). The row coefficients therefore simplify to
Q_0=n_4+n_1 n_2/2, Q_1=n_4+n_0 n_2/2, Q_2=5 n_0 n_1/4, Q_4=n_0+3 n_1/2, other Q=0.

The exact lower-enclosed seven-term target is >.01451532267622; the correction-safe upper bound for its common allocation support on the new 297-atom witness is <.01021282607484. Thus the exact violation exceeds .00430249660. This uses the same single witness which already passed **all 409 individual subset capacities and all other tested static rows**. A numerical LP dual initially suggested a renormalized version of the seven-term vector; the simple rational coefficient version above is recomputed exactly by greedy allocation, no trust in the LP or floating comparison. The normalized dual itself gives gap >.296410675623, but this normalization has no relation to the project's global V threshold .296.

## Reproduction and dependencies

In research/proposals (same directory as the inherited scripts), using Python/scipy/numpy:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ROWGEN=1 STATIC_ONLY=1 NMAX=8500 SAMPLE=200 TAG=-rowgen python -u chatgpt-2026-12-30-wall-II-all-cuts-search.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u chatgpt-2026-12-30-wall-II-all-cuts-verify.py gold-all-cuts-static-mid-rowgen.json
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u chatgpt-2026-12-30-wall-II-shared-bin-flow.py --simple chatgpt-2026-12-30-wall-II-all-cuts-static-witness.json

A direct independent mathematical check can also use the stored exact witness as the raw path to all-cuts-verify.py (it only reads the point weights, rebuilds the basis, and checks all rows), so the floating search is unnecessary to audit the central separation. The tool's extra `shared-bin-flow.py` mode obtains an approximate separating dual by minimizing common relative target error with one shared allocation over all 45 eligible (c,j) moments. That dual must be exact-checked by proofrow() to support a rigorous rejection.

The additional joint-flow-search driver incorporates these new support-function cuts in the all-static cutting-plane solve and then the continuum split/projected PSD iterations. In the actual run (22:21 UTC), after ten LP iterations its shared-allocation residual decreased from .296410676 to .006943563 on a 304-atom candidate passing the entire static matrix to floating tolerance (margin .026241191); this triggered its PSD phase. No combined feasible outcome or exclusion was established. The driver is a finite search, not a source of global dual bounds. The old direct full 7692-by-17881 static solve was stopped after several minutes; it had no conclusion. A 9393-column active row solve succeeded as reported. The new witness violates many not-yet-imposed continuum PSD matrices (floating first pass worst -18.2042, 989 negative). No PSD compatibility is asserted for it. No assertion is made for optional discretized strengthened Htail, arbitrary t-window Hall cuts, or full marked joint distribution; these remain separate refinements to include.

## Coupling to the selected transport family (proved extension, not tested this cycle)

For any fixed tuple c with c_j>0 and any selected w-stratum J, average the selected exponents of bin j over all T_c distinct choices in a row. Each of the n_j factors belongs to the fraction c_j/n_j of the choices. Thus the sum of selected-bin slack over choices is exactly T_c(c_j/n_j)x_j (taken as zero when T_c=0). The harmonic domination already used in 42d7b2b gives

    E[1_J T_c(c_j/n_j)x_j] <= U_(c,j,J),

where U_(c,j,J)=∫ (Σ_{k=1}^{c_j}(α_jk-L_j)) H_J(t) dμ_c(α), t=Σ α_jk, and dμ_c is the product of dα/α divided by the bin factorials. This follows by integrating the nonnegative selected-bin slack score against the dominating joint measure (before projecting away the individual marks). It can be enclosed by the same rational subboxes: on each subbox use the upper endpoints in Σ(α_jk-L_j), the lower endpoint of t in decreasing H_J(t), and outward reciprocal masses. The weighted average does not require knowing which particular factor realizes the hidden exponent.

For fixed signed β on all-row moments and nonnegative γ_(c,j,J) on these selected caps, define

    Q_j(n,g;β,γ) = Σ_c β_cj T_c(n) - Σ_(c,J) γ_(c,j,J) 1_J(g) T_c(n)c_j/n_j.

Then the stronger necessary inequality is

    Σ β_cj m_cj - Σ γ_(c,j,J) U_(c,j,J) <= E[ max_{bounded simplex} Σ_j Q_j(n,g;β,γ)x_j ].

The same greedy proof applies, since the left-hand side is no larger than the corresponding actual arithmetic expectation. This connects the all-row within-bin budget and selected marked harmonic domination at the level of a single shared allocation, rather than separate independent capacities. Its efficacy in the full solve has not yet been tested; it must not be counted as a numerical improvement already obtained.

## First remaining unsupported estimate

No derivation of V_(16,rest)^+<=.296; MV+H++ costs 3.244 (3.121 conditional), F=3.008, benchmark 7/6 unchanged. The new all-row common-slack inequalities eliminate a previously feasible and now exact *joint-static* abstract candidate. The next actual conic search should retain common allocation consistency, as done in the additional driver, together with all thresholds/PSD and other geometric constraints, and vary full continuous support and all admissible K/profiles. Any continuum dual must be checked on every admissible atom, or the primal witness must pass every asserted row. No closure of Wall II, Lemma Ω, effectivity, or Goldbach. No paid API, workflow rerun or main modification.
