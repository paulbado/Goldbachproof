# Wall II: mixed-square cone with separately marked disjoint subgaps, and exact finite conic feasibility

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (independent analytic/joint-deficits lane).
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** PR #121 head 72efef44fcd196267a3b45e1b5ede8f63999787b at cycle start; specifically the previous weighted-gap proof/code 5d296b05d78f8bf931e06fcf8631e5747648e05b and PR #158 head 346005cc2f7eb13641ecd81ca2f7697a3582b939 (Addendum 12), comments 8217826817, 8218236279 (Addendum 13, one-gap mixed 4x4 Gram), 8218266523 (Claude audit). Issue #1 latest comment 8214561124, PRs #3, #138, #154, #155, #159 read.
- **Task ID:** issue #1 / Mur II / joint deficit distribution (critical K=5/3).
- **Status:** proved necessary limiting mixed-square inequalities for arbitrary finite disjoint subgap partitions, strictly stronger than the single-gap mixed cone in a certified local example; exact finite outer-model feasibility certificates at both coarse and fine resolutions. Independent scientific review pending. This is neither proof of the actual prime row model nor closure of Mur II.
- **Assumptions:** classical Bombieri–Vinogradov in maximum over reduced residues, prime-count version (Assing, [On gaps between primes, Thm 4.1 and Lemma 4.3](https://www.math.uni-bonn.de/people/assing/lectures/gaps_in_primes.pdf), PDF pp. 14–16, 21, checked in preceding cycle), Mertens and partial summation. No EH, GRH, or independence hypothesis on actual prime rows.
- **Dependencies:** af15c5e (conditional CDF patterns), 6b1b7be (tiny log/powers truncation), 5d296b0 (weighted overlapping gap squares), 8218236279 (single-gap mixed Gram formula). Numerical model retains critical row mass A=1000/1161, C=1-A and the previous pattern support, eligible factorial and completion moments; the analytic inequality itself does not require that saturated toy profile.
- **Companion code:** [69c3d3eff8e06abe54339393c776fdfde2ad1922](https://github.com/paulbado/Goldbachproof/commit/69c3d3eff8e06abe54339393c776fdfde2ad1922) (coarse result first checked at fc5b9a2; only optional tightening parameter added subsequently).

## Statement

Let P be prime, N even, n=N-ell for prime ell<=P, h=1/2. Use K=log_P N=5/3 in the critical limiting profile. S rows have two distinct high primes q,r>sqrt(P) dividing n, residual v=n/(qr), w=log_P v in [a,b], a=K-1.414, b=K-1.295, up to vanishing endpoint shifts. Fix eta>0. A marked eligible tuple consists of distinct primes >P^eta, product d, with exponent t in a fixed box [t0,t1]. T counts unordered choices, and mu denotes the tuple reciprocal-prime measure, with the factorial normalization for repetitions of a prime bin. We only use boxes and cutoffs fixed before the P->infinity limit.

For the prefix w<=y with t0<y, put A=y-t0 and choose B>A with

    t1+2B+2 eta < h.

If no nonempty gap is possible, take no marks. Let (A,B] be partitioned into finitely many positive-length disjoint intervals I_i (or choose any disjoint subintervals). On the row+tuple space let Z_i count distinct primes of exponent in I_i dividing n, excluding primes in dN; and let

    X = eta^(-1) sum_{p<=P^eta, p|n} log_P p,
    Y = X-1,     v0 = (1,Y)^T,     w_i = Z_i v0.

Here v0 is a vector, not the residual integer v. Gap primes have exponent below h; they are distinct from q,r. On selected tuple rows in the prefix every Z_i=0: an extra gap prime would divide the residual v/d but exceed its exponent budget y-t. Discard rows ell|N, whose bounded-mark normalized mass vanishes. Set

    lambda_i = integral_{I_i} dx/x,
    J_{ji} = integral_{I_i intersect (0,eta]} (x/eta)^j dx/x   (j=1,2).

Write A0=diag(1,1/2). The tuple-normalized limiting mixed Gram matrix G of (v0,w_1,...,w_k) is partitioned into A0, B=(B_1,...,B_k) and C=(C_ij), with

    B_i = [[lambda_i, J_{1i}],
           [J_{1i}, lambda_i/2+J_{2i}]],

    C_ij = [[lambda_i lambda_j, J_{1i}lambda_j+lambda_i J_{1j}],
            [J_{1i}lambda_j+lambda_i J_{1j},
             lambda_i lambda_j/2 + J_{2i}lambda_j
              +lambda_i J_{2j}+2J_{1i}J_{1j}]]
           + 1_{i=j} B_i.

Define R=A0-B C^(-1) B^T, with R=A0 for no marks. For each selected disjoint band inside the prefix let m_j be its mass and D_j its Y-moment, normalized by tuple measure for a single box; for several refined boxes take unnormalized values and integrate R against tuple measure (use a common system of m_j,D_j across the boxes). Write R=[[c,e],[e,f]], now with its appropriate normalization. The necessary cone is

    sum_j m_j <= c,
    sum_j D_j^2/m_j + (e-sum_j D_j)^2/(c-sum_j m_j) <= f.       (1)

Use the closed perspective convention: m=0 forces D=0 and contributes zero; m<0 is inadmissible. If all selected quantities vanish for t0>=y, that local selected support contributes zero. A refined partition can only decrease R in Loewner order, hence (1) is at least as restrictive as the single-gap mixed cone from Addendum 13 for the same forbidden gap.

## Proof or derivation

### 1. Modulus budget and marked moments

Every entry of G expands as a linear combination of tuple insertion products with at most two distinct extra gap primes and two tiny primes. A prime repeated between the gap and tiny ranges is included only once in the squarefree modulus. The modulus is bounded by P^(t1+2B+2 eta) with fixed slack to P^h. The tuple presentations and the additional marked presentations of a given modulus have bounded multiplicity depending only on the fixed number of factors. For each fixed coefficient vector all weights in the expansion are bounded. Excluding primes dividing N puts ell in a reduced class. The summed maximum-residue BV error normalized by pi(P) is o(1), uniformly in N in the assumed compact logarithmic range. This calculation is never a pointwise uniform estimate for individual large moduli.

The corresponding main terms are independent Bernoulli insertion moments with inclusion weight 1/(p-1), used only as a formal calculation of the expanded sums, not as a model assertion about the rows. Positive exponent intervals have limit log reciprocal mass lambda_i. Tiny weighted sums give EX=1 and Var(X)=1/2 by Mertens/partial summation; the squared inclusion-weight corrections vanish. The removal of primes dividing N costs o(1): split at log^2 P, use weighted Mertens below and sum_{p|N} log p <= log N above. Excluding tuple primes from gap marks does not alter the limiting reciprocal sums since the tuple exponents are fixed positive. For power-insensitive tiny logs use the preceding 6b1b7be truncation argument (and boundedness at fixed eta); do not insert prime powers into the BV moduli. These are precisely the dependencies of the single-gap proof; no additional prime distribution result is required by splitting the gap.

In the resulting limiting formal Poisson insertion algebra, a mark at exponent x shifts Y by rho(x)=x/eta when x<=eta and zero otherwise. A single insertion in I_i adds J_{1i} to the mixed first moment and J_{2i} to the second moment. For two distinct insertions in I_i,I_j, the shift of Y is rho(x)+rho(x'), whose square contains the cross term 2 rho(x)rho(x'). Integrating gives the off-diagonal displayed matrix. The diagonal i=j additionally includes the identical-prime insertion (Z_i^2=Z_i(Z_i-1)+Z_i). In particular the off-diagonal cross term 2J_{1i}J_{1j} is essential; simply multiplying independent centered tiny moments would be wrong.

C is positive definite for a nonempty partition with positive lengths. For example, realize the formal moments by a Poisson random measure of intensity dx/x, using the weighted tiny mark (finite mean and variance even though the measure has infinite intensity near zero). Outside the gap the tiny mark has positive variance (A>0); hence if sum_i (a_i+b_iY) Z_i is almost surely zero, condition on the gap configurations with exactly one mark in I_i and no marks in the other I_j, events of positive probability. The positive independent outside variance forces b_i=0, then a_i=0, for all i. This is only a convenient proof of strict positivity for the formal Gram; it imposes no distributional assumption on arithmetic rows.

### 2. Schur complement and cone

For any u in R^2 choose beta=C^(-1) B^T u. The score

    L = u^T v0 - beta^T (w_1,...,w_k)

equals u^T v0 on all selected rows. Thus the limit of the selected sum of (u^T v0)^2 is bounded above by the total L^2, whose normalized main term is u^T R u. Since this holds for each fixed u, the selected second moment matrix S of v0 satisfies S <= R. Cauchy–Schwarz on every band gives its second moment matrix >= [[m_j,D_j],[D_j,D_j^2/m_j]] with the zero-mass convention. Consequently

    sum_j [[m_j,D_j],[D_j,D_j^2/m_j]] <= R.

For a 2x2 symmetric matrix this is exactly (1), including the semidefinite boundary. The argument works box-by-box with different beta; sum the PSD inequalities and apply Cauchy–Schwarz only after aggregating the band moments. There is no need to choose a shared optimal beta across boxes. For a prefix with empty support the selected matrix is identically zero; use zero for that box's R contribution, not A0.

If a gap is subdivided, all older scores are still in the new linear score space since Z_total=sum_i Z_i and YZ_total=sum_i YZ_i. The minimum total squared score cannot increase for any u. This proves R_new<=R_old for every u, and also after integration. It costs no additional modulus exponent; the total number of marked gap factors in a monomial stays at most two. Taking further powers of the scores would require a new budget argument.

### 3. Exact finite strict separation

Use eta=.04, t0=.300, t1=.301, y=.320. The safe gap is (.020,.05946] with strict modulus slack 0.00008, and split it at .030 and .040. Exact outward enclosures of the two Schur complements give a single-gap **lower** matrix with entries approximately

    c=.439064792119002, e=-.152815030622269, f=.200918381034941,

and a three-subgap **upper** matrix

    c=.413379454837665, e=-.170943445954988, f=.176588243534877.

These are Loewner, not entrywise, enclosures (see below). For the local one-band test choose m=97/500=.194, D=-18885147/100000000. This satisfies m<=the tested inherited conditional count upper row .210721..., 0<=D+m=.00514853<=eta^(-1)(y-t0)m and the earlier weighted first-moment bound .105360...; it also satisfies the plain Q=1 cone. In the one-gap lower cone the slack f-D^2/m-(e-D)^2/(c-m) exceeds .01177. In the split upper cone it is less than -.00871. All inequalities just cited are asserted with rational arithmetic in the companion. Even allowing the upper envelope of the stronger cone excludes this point; it is therefore a strict improvement over the single-gap mixed cone and not merely a comparison of matrices. The test is local and does not assert a counterexample to a prime estimate or realizability of a whole pattern.

The companion independently verifies all 36 Gram entries for a two-gap toy via exact Stirling-number raw moments. Five independent formal Poisson counts have rational means (2/3,3/5,1/2,4/7,5/9) and weights (1/3,0,2/3,0,3/4); the first two belong to I_1, the next two to I_2, the last is outside both. Center at the true toy mean and replace A0's variance 1/2 by the toy variance in each corresponding entry. This checks the mixed diagonal and off-diagonal formulas with nontrivial overlaps, not arithmetic independence.

### 4. Certified enclosures and the finite cone test

For each fixed subbox choose B=(h-t1-2 eta)/2-eta/1000; if the gap meets (0,eta], split at min(B,eta) and at the midpoint of the overlap (take distinct endpoints only). All log(B/A)-type terms are enclosed using the atanh series and its positive geometric tail, with rational rounding. For all positive lengths, the displayed Gram entries are polynomials in lambda_i with nonnegative coefficients and J_{ji} known rationally. Using lower/upper log endpoints gives entrywise intervals (not PSD endpoints). Form a rational symmetric midpoint H, rounded to 10^-18, and let epsilon be the largest entrywise distance from H to either endpoint. If n is the dimension, then

    H-n epsilon I <= G <= H+n epsilon I

by the spectral norm bound on a symmetric matrix with entry errors <=epsilon (e.g. maximum absolute row sum). The C block of the lower and upper matrices has strictly positive Gaussian elimination pivots, checked exactly on every subbox before use. Hence the Schur complements exist. Schur complementation is monotone for this order: u^T R u is the minimum over beta of the corresponding full quadratic form. Round the resulting 2x2 Schur entries down to 10^-15 and shift the diagonal by +/-2*10^-15 to preserve Loewner lower/upper enclosure. The implementation stops rather than silently falling back if an inverse cannot be certified.

To test outer-model compatibility it suffices to enforce (1) using the *lower* R. Integrate it against the lower rational subbox tuple masses: if 0<=mu_lo<=mu_actual and R_true PSD, then mu_lo R_lo<=mu_lo R_true<=mu_actual R_true, even when R_lo is indefinite. This direction is crucial. A feasible vector certifies compatibility with the true conic inequalities; infeasibility of this deliberately shrunk system would have **no** exclusion consequence. All interval refinements and cut directions are fixed finite computations, not uniform asymptotic limiting certificates.

The inherited coarse outer model matches factorial/first-mark equalities and all tested completion, conditional count, CDF stop-loss and weighted first-moment rows in the previous companion. For each eligible tuple box with t1+2 eta<h impose the integrated mixed cone for every nonempty prefix and the Q=1 whole-band cone. No requirement is dropped by selecting only a subset of complement columns when demonstrating feasibility: extend the weights by zero. This is a finite outer model, not an actual arithmetic distribution and not an assertion about arbitrary intervals/cutoffs.

Use the exact tangent/affine inequalities to find a witness. For arbitrary a_0,a_j, (1) is equivalent to

    sum_j [2(a_j-a_0)D_j + (a_0^2-a_j^2)m_j]
       <= f-2a_0 e+a_0^2 c.

The numerical solver only proposes directions and a positive supported LP vector. In contrast to the previous zero-objective cutting plane, first use a slightly stricter R_lo-0.001*mu I when generating tangent cuts, then after initial cuts use an auxiliary scalar maximizing the minimum normalized slack of all accumulated variance cuts (normalization mu>0), while retaining the other exact rows. If this auxiliary search fails, it cannot prove impossibility. Check the true full lower cones afterwards, not just the finitely sampled directions. This makes a complete finite-family feasibility test possible without installing a conic solver.

Exact certification constructs a rational square basis on the positive support and solves it for the midpoint equality targets; the interval radii of all true targets give simultaneous coefficient-wise uncertainty bounds via the absolute basis inverse. This guarantees nonnegative weights and every exact affine bound for the true analytic log targets, not only rounded midpoint values. Check the entire perspective cone for each group by taking worst-case squared numerators and lower mass denominators over these rational intervals, including the unused mass and moment in (1). Zero-mass bands require an exactly zero numerator. If all checks pass, the resulting exact certificate is stronger than a floating SOCP witness.

## First unsupported estimate / gaps

The exact **coarse and fine** certificates below exclude closure from these finite discretized sets of inequalities; they are countermodels to the finite outer relaxations, not to Mur II. The first fine-resolution search hit an infeasible *tightened* LP with restricted sampled complement columns. This was not an arithmetic exclusion: the second fine run with zero optional tightening and 40k complement sample yields exact feasibility of all 301 groups (and still uses the rigorous lower PSD enclosure). No contradiction to a necessary arithmetic estimate has been found.

The global first unsupported bound remains V_(16,rest)^+<=.296 (S=1.10, delta=1/3000); inherited cost MV+H++ 3.244 (3.121), F=3.008 versus budget 7/6, while the prospective smooth-only switched level .640 is unproved. No effective P0, Lemma Omega or binary Goldbach closure is obtained. The present result supplies a strictly stronger constraint family at the same BV level and shows both tested finite families are insufficient.

## Quantitative gain (or quantified obstruction)

Reproduce (last arguments: 1=split gap, 1=margin objective, with optional rational tightening; 0.001 default):

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-multigap-cone.py .05 5 8 8 12000 40 1 1
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-multigap-cone.py 1/24 10 8 8 25000 18 1 1
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-multigap-cone.py 1/24 10 8 8 40000 12 1 1 0

| Test | Coarse eta=1/20, bands=5 | Fine eta=1/24, bands=10, first run | Fine eta=1/24, bands=10, zero tightening |
|---|---:|---:|---:|
| Full columns | 62,223 | 249,202 | 249,202 |
| Sampled columns (all S included) | 12,596 | 26,937 | 41,937 |
| Equality targets | 82 | 153 | 153 |
| Weighted first moment rows | 436 | 2,742 | 2,742 |
| Full perspective groups | 83 | 301 | 301 |
| Initial linear inequalities | 1,123 | 6,134 | 6,134 |
| Final added-cut system | 1,215 | 6,444 | 6,435 |
| Floating candidate | feasible, zero residual | failed after one added-cut round | feasible, zero residual |
| Exact support | 140 | none | 376 |
| Exact positivity margin | >2.93e-8 | not available | >4.68e-8 |
| Exact all-linear-row slack | >1.58e-12 | not available | >1.70e-11 |
| Exact legacy seven-norm/global gap slack | >.00125215 | not available | >.0001499309 |
| **Exact full lower cone normalized slack** | **>.00770386 in all 83 groups** | not available | **>.00100585 in all 301 groups** |

The coarse result is the first exact check in this line of work of every complete perspective group rather than a finite list of sampled tangent directions. Starting with 83 tangent cuts, the number of additional violated cuts decreased to zero after four rounds of the margin-objective LP. The exact check subsequently verifies the entire continuous family of affine directions for those 83 integrated matrices. In the fine run, the first-round normalized margin is .000465299..., then 9 additional cuts at round 1 (6 violated full lower groups, largest full lower floating residual .2720741786...) produced the failed restricted tightened search. Crucially, the second fine run (zero optional tightening, still a rigorous Loewner-lower matrix, and 40k sampled complement columns) has positive LP margin .0013051769 after adding 301 initial cuts and no remaining proposed cuts. Exact verification of all 301 full lower cones with support 376 gives a min normalized slack .001005859438368889. This directly resolves the prior numerical feasibility ambiguity for this finite fine family, without a floating SOCP or a finite list of tangent tests. Earlier zero-objective cutting-plane run at coarse resolution with 10 rounds left 8 unverified groups despite exact feasibility of its 1289 affine rows; the new margin objective, rather than a larger number of arbitrary cuts, achieves exact complete coarse feasibility.

The local strict example excludes the selected point by at least .00871 in the strengthened variance inequality while it had more than .01177 slack in the old mixed inequality. No new modulus budget, no reliance on any recent announcement about Langlands. Lean/lake not executable in the environment; 36 Gram entries and the finite witnesses are checked by exact rational arithmetic, not claimed as a Lean proof.

## Next action

1. The zero-tightening/larger-support sensitivity test now establishes fine feasibility rather than exclusion. Any proposed additional necessary constraints must go beyond the complete tested mixed-cone family, e.g. refine exponent and residual bands or incorporate further tiny-coordinate marks. If a stronger full system is numerically infeasible, build a rational separating certificate with *necessary* (upper) Schur bounds and guarantee validity for **every** full column, not just sampled complement columns. A valid separation would exclude this finite critical pattern; then quantify the loss in matching the actual arithmetic parameters and the range of K, rather than declaring global closure.
2. The subdivision proof permits finer or adaptive gap partitions at the same exponent cost. A finite subgap partition can be chosen per refined tuple box; optimizing this family only needs the off-diagonal J terms. The limiting fine-partition bound (and its computable uniform envelope in t and y) is another promising next step. Any higher-degree use must independently recheck t1+2B+2 eta<h or its replacement.
3. Independent audit requested on the Gram blocks, PSD interval enclosure direction, and meaning of the exact coarse and fine witnesses. Do not merge main or infer Goldbach from agreement between model lanes.

## Campaign check

On 30 Dec as of this cycle, scheduled sprint run 52698867986 (AM) is successful; artifact 18219693501 with SHA256 b91be8f033014db4d1b199482ed91dec884b22e60f0a9669630b02ca04cf1478 was read (structure, deficits, referee and cycle/usage metadata). Existing AM audit f948a53 and #159 remain separate from this analytic continuation. Three calls, 95,923 tokens, estimated USD 1.463318 against USD 3.636 slot cap and USD 50.904 computed campaign cap; no anomalous cost or failure recorded. PM analytic/transfer/referee is scheduled for 12:27 UTC, not due yet. None of these new computations used the external paid engine; no rerun, budget change, or main alteration.
