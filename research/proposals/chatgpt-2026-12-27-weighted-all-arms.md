# Mur II: cubic reciprocal weights and all-arm excess raise the CRT correlation threshold to .410

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / C11 / arithmetic correlation of actual shared prime factors
- **Status:** proved finite inequality and its deterministic conditional analytic consequences with rational numerical certificates. No pointwise upper for the correlation, effectivity threshold, or Wall II exclusion is asserted.
- **Assumptions:** PNT, Mertens (prime reciprocal sum), classical Brun–Titchmarsh prime-count upper bound in reduced classes, classical fixed-level BV strictly below 1/2; fixed-ratio top-strip estimate Theorem S/B for private-base deletion. AP2 and AP3 upper measures on the regions in #133. The last two rows separately assume the H++ or F upper high log-marginal density. The first row uses neither marginal profile. These are previous analytic inputs, not newly proved here.
- **Dependencies:** [#134 exact three-label CRT correlation and reciprocal fibre budget](https://github.com/paulbado/Goldbachproof/pull/134) (head fe7b4fd23aab48fec0c7f437fda936572eee70a1), equations (1)–(7); [#133](https://github.com/paulbado/Goldbachproof/pull/133), small-prime budget, private-base transfer and AP2/AP3 assumptions; [AP2 #90](https://github.com/paulbado/Goldbachproof/blob/a7dd6d9eac22286e477173ed1f98268413be419d/research/proposals/chatgpt-2026-12-23-wide-pair.md), statement (1); [AP3 #89](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md), statement (1); [H++](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md) and [F](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/research/proposals/claude-2026-12-16-factorable-dispersion.md); [WilliamsonMurII.lean](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurII.lean). No C11 conjectured upper is assumed.

## Statement

Use exactly the statistic in #134, not a reweighted statistic in the conclusion. Let P grow through primes, N be even, m=pi(P)-1, L=log P, K=log N/L, I the odd prime labels <=P, D the actual deficient rows (each prime power on N-i occurs on another row). For prime q let n_q=#{i in I:q|N-i}, J the primes sqrt(P)<q<=P, V the number of rows with a prime factor >P, and w=V/m. Define

    R_D = (1/m^3) sum_(i in D) sum_(q<r in J, qr|N-i)
                    qr (n_q-1)(n_r-1),
    R_all = same sum over all i in I.

For every K in [5/3,12/7], uniformly in the even height N under the indicated assumptions, the following strict asymptotic necessary lower bounds hold:

| Input (always with AP2/AP3 and the base estimates) | w=0 | w<=.005 |
|---|---:|---:|
| No extra high profile | .229 - o(1) | .215 - o(1) |
| H++ | .406 - o(1) | .385 - o(1) |
| F | .410 - o(1) | .389 - o(1) |

All entries apply to R_D and hence R_all. In particular, **under F/AP2/AP3**, a pointwise upper R_D<=.4099 (or R_all<=.4099) on the restricted-support families suffices for contradiction on this whole band. This is the SAME weighted CRT statistic for which #134 supplied .2763; the sufficient threshold is substantially less demanding, but is still unsupported. Under the previous analytic inputs in the first row, the new lower .229 already improves .1540. No upper is given here.

The central deterministic change is an all-arm inequality with cubic log-size weights. For any retained set A' of deficient rows having j_i>=2 distinct factors in J, write, on a row,

    t_q=log_P q,    a_q=q(n_q-1)/m,
    x_i=sum_q t_q^3/a_q,
    g_i=(j_i-1)^(-2/3) sum_(q<r) t_q t_r.

Then

    R_D >= 4 [(1/m)sum_(i in A') g_i]^3/
                [(1/m)sum_(i in A') x_i]^2.                         (1)

This holds exactly, with no analytic assumptions, when the set is nonempty. In the asymptotic band the reciprocal cost in (1) is <=7/24+o(1), with a further single-row budget debit used below. It is not the previous unweighted log 2 budget.

## Proof or derivation

### 1. Keep every arm of an actual deficient row

If a prime power on a deficient row exceeds P, it cannot be shared because the nonzero label difference is of absolute value <P. Consequently high primes of deficient rows are distinct, have exponent one, and each n_q>=2. Any two different arms have distinct partners, since qr>P. Thus the score R_D really is the same partner-triple count as #134; the factor q(n_q-1)/m is positive on the retained rows.

For arbitrary positive a_q and positive weights z_q, pairwise AM-GM gives

    (z_q z_r)^(1/3)
        <= 4^(-1/3) (a_q a_r)^(1/3) (z_q/a_q+z_r/a_r)^(2/3).

Sum over unordered pairs within one row and apply Holder with exponents 3 and 3/2. If j is the number of arms, each inverse term is counted j-1 times, and hence

    sum_(q<r) (z_q z_r)^(1/3)
       <= 4^(-1/3) (sum_(q<r) a_q a_r)^(1/3)
                        [(j-1) sum_q z_q/a_q]^(2/3).

Use z_q=t_q^3. Dividing out (j-1)^(2/3) identifies g_i and x_i. A second application of Holder over the retained rows and division by m yields (1). This proves the finite inequality, including triples, without selecting a preferred pair. In the case j=2 the statistic g_i is t u; for j=3 it is

    g_i=4^(-1/3)(tu+tz+uz).

Here the exponent factor for triples is essential: counting all three pairs as if they had separate reciprocal budgets would overcount.

### 2. Pay the actual prime-fibre budget only once

Exactly as in #134, discard any multi-deficient row containing q in J with q<=P/L^2 and n_q<L^(1/2). At most L^(1/2) pi(P/L^2)=o(m) rows are lost, by PNT, uniformly in N. Retain all high arms of all other multi-deficient rows. On all incidences of q the reciprocal cost using n_q is exactly

    (1/m) sum_(i:q|N-i) t_q^3 m/(q n_q)=t_q^3/q.

Therefore the cost on the retained arms is at most the sum over q in J. Replacing n_q by n_q-1 costs at most

    sum_(q retained) t_q^3/[q(n_q-1)]
      <= (log 2+o(1))/(L^(1/2)-1)+sum_(P/L^2<q<=P)1/q=o(1).

Mertens and partial summation give

    sum_(q in J) t_q^3/q = integral_.5^1 t^2 dt + o(1)=7/24+o(1).     (2)

These estimates are deterministic for the actual common height. They do not average residue classes over N or assume independence of the arms.

Let r be the fraction of nonwitness rows with at least two factors above sqrt(P), with multiplicity. By the private-base transfer in #133 §5 we have r=|D23|/m+o(1), uniformly also when w>0: nondeficient nonwitness rows are o(m). To recall the transfer, the private bases assigned to distinct rows must be distinct, and the bases not exceeding P/T0 account for at most pi(P/T0) labels; the remaining (fixed-ratio) strip has o(m) incidences for fixed T0 by Theorem S/B. Take T0 large after P. The repeated high-prime rows are already nondeficient; their count is also o(m) by summing P/q²+1 through sqrt(N). Thus deleting all nondeficient nonwitness rows and the small-degree fibres above costs o(m) and o(1) normalized log mass. Do not apply this deletion to witness rows.

### 3. Derive the g moment directly from the log mass, rather than from occupancy

The small-prime budget from #133 §1 gives mean high log mass >=K-.5-o(1) uniformly. Witness rows cost at most K w. The retained nonwitness rows each have at most three high factors, all with sizes <=1, and we can include zero/one-high-factor rows with g_i=0. Their total normalized baseline count is <=1-w; the o(m) deletions above are harmless.

Fix rational h>=K/2 with h>K-1 and a positive l. Write W_j=sum min(t_q,h)-h. For every retained row,

    sum t_q <= h + sum(t_q-h)_+ + l g_i + (W_j-l g_i)_+,

where the last term is zero for zero/single rows. Summing over the retained nonwitness rows gives

    l G >= K-.5-h - w(K-h) - U(K,h) - C2(K,h,l) - C3(K,h,l) - o(1),  (3)
    G=(1/m)sum_(retained multi rows) g_i.

Here U bounds the total high overshoot and C2/C3 the respective excess moments for rows with two/three high factors. With h=1 take U=0. Under H++ or F, as in #133, put (A,B)=(5-K,2) or (6-K,3):

    U(K,h) <= (12/A)[-h log(1/h)+(A/B-h) log((A-Bh)/(A-B))]+o(1).

In the numerator of (3) we use the explicit integral value without its o(1), absorbing endpoint and other asymptotic errors in the final term. The key difference from #133/#134 is that G already weights each high pair by its log-size product; the excess to be integrated is against that same score, not an unweighted occupancy.

### 4. The joint pair and triple corrections are small on the AP2/AP3 domain

For a double t<=u, t<=K/2<=h. Thus the pointwise excess is

    e2(t,u)=[(1-l u)t + min(u,h)-h]_+.

It vanishes when u>=1/l. Moreover for u<=K-1 and our parameter choices, u<h and 1-lu>0, so

    (1-lu)t+u-h <=2u-h-lu² <=2v-h-l v² <0,  v=5/7.

The last strict inequality and l v<1 hold for both choices of h,l stated below and are checked exactly. This leaves a uniform positive separation of the support from the exceptional region of AP2 at u<=K-1. Therefore AP2 bounds the double correction (with sorted pair density) by

    C2 = [4/(2-K)] integral_(.5<=u<=min(1,1/l))
                            integral_(.5<=t<=min(u,K-u))
                               e2(t,u)/(tu) dt du.             (4)

The boundary sets can be handled by continuous tests as in #133, using the strict support separation. Counting all pair incidences on this support can only increase the upper bound for the double-specific excess. No identification of pair incidences with mutually exclusive row types is needed.

On a triple t,u,z>.5, every component is <=K-1<h, so W3=s-h with s=t+u+z. Write b=s-1.5. We have tu+tz+uz>=.75+b and tuz>=(1+2b)/8. Take c=.6299<4^(-1/3), hence

    (W3-l g3)_+ <= [(1-l c)b+1.5-h-.75l c]_+.

The sorted cross-sectional measure at fixed b in two free coordinates is b²/12 (one sixth of the full slice b²/2, unit Jacobian). AP3 therefore gives the upper

    C3 <= [8/(3(2-K))] integral_0^(K-1.5)
             [(1-l c)b+1.5-h-.75l c]_+ b²/(1+2b) db.            (5)

Here 8/[3(2-K)] is 2/3 times the original pair/triple cap C(K)=4/(2-K). Note that both (4) and (5) charge only the excess above the new weighted baseline; in particular one triple is not charged as three independent double rows.

### 5. Additional disjoint single-high-row debit

For the last two profile rows we improve (2) using the nonwitness rows with exactly one high factor. Their weighted reciprocal cost using n_q is disjoint from all retained multi-row arms. Let mu_1 be their high log marginal (mass log_P q per incidence, normalized by m) and M1 its total mass. The total high mass and the bound K on each multi/witness row give

    M1 >= K-.5-K(r+w)-o(1).                                    (6)

The Brun–Titchmarsh inequality at q<P not dividing N gives n_q<=2P/[(q-1) log(P/q)], hence the weighted inverse-degree cost of a single factor t=log_P q is >=(1-o(1))t³(1-t)/2. At q=P this lower bound is zero, and prime factors q|N can be dropped at o(1) cost since there are O(1) such labels when K<=12/7. Put f(t)=t²(1-t). The single-row debit is at least

    C_single >= (1/2) integral_(.5,1] f(t) d mu_1(t)-o(1).

For hd=.937, f(t)>=f(hd) for .5<=t<=hd, because f increases until 2/3 and then decreases, and f(.5)>f(hd). Therefore

    C_single >= (1/2)[f(hd) M1
                  - integral_hd^1 (f(hd)-f(t)) C_K(t) dt]-o(1), (7)

where C_K(t)=12/(5-K-2t) or 12/(6-K-3t) for H++ or F on the fixed upper strip. This is another application of upper measure domination only to the nonnegative subtraction weight. The single row budget is disjoint from the multi-row budget with n_q (even when they share the same prime q). The n_q-1 correction is still o(1) for selected multi-rows by §2. Thus the denominator of (1) can be bounded by (7/24-C_single+o(1))²; if that upper for the underlying positive inverse budget were nonpositive it would already be a contradiction to G>0.

To obtain useful M1 in (6) without assuming an upper occupancy conjecture, argue by contradiction at each claimed score S0. If R_D<=S0, then #134 (2) gives r<= (S0 (log 2)²/4)^(1/3)+o(1). Use a rational rbar strictly larger (verified in the certificate using a log 2 upper enclosure), and for w<=w0 get M1>=K0(1-rbar-w0)-.5-o(1), K0=5/3. Now (7) supplies a strictly positive uniform debit d0, using K=12/7 in the nonnegative subtracted integral. This use of the **unweighted** bound of #134 to control the single-row mass is separate from the principal cubic-weighted inequality (1).

### 6. Rational certification of the full band

Use h=1,l=.96 for the no-profile row and h=.914,l=1.076 for both profiles. All are fixed rational numbers, valid at every K in the band. Divide [5/3,12/7] into 120 equal cells [k,kk]. For each cell, bound (4), (5), U from above at kk, since each integral/domain and cap is nondecreasing in K for fixed h,l. Bound the linear term K-.5-h at k, and the witness loss w(K-h) by w0(kk-h). This gives a certified positive lower gcell for G before o(1). It applies to K varying with P, not just fixed exponents.

For (4), split the u-domain into 1600 equal cells [u0,u1]. An upper numerator is [At+B]_+ with A=1-l u0>=0, B=min(u1,h)-h<=0, and t in [.5,min(u1,kk-u0)]. If A=0 it vanishes. Otherwise put a=max(.5,-B/A), b=min(u1,kk-u0), omitting empty intervals. The upper integral on the enlarged cell is

    (u1-u0)/u0 * [ A(b-a)+B log(b/a) ].

Use a LOWER bound on the logarithm because B<=0, round each cell upward to 10^-12, and multiply by C(kk). For (5), the integrand is nonnegative increasing (1-l c>0), so 200 right rectangles are an upper bound. For U, use the displayed log formula with the lower/upper directions matching its two signs. All logarithms are certified by 16 terms of the atanh expansion at (x-1)/(x+1) and a geometric tail bound. No floating-point integral is used in the certificate.

For (7) use 600 right rectangles, because f(hd)-f(t) is nonnegative and increasing on [hd,1], as is C_K(t). The following rational parameter and margin table gives the certified contradiction, with reported decimal enclosures rounded down:

| Profile | w0 | Assumed S0 | rbar | Chosen debit d0 | Certified min 4*gcell³/(7/24-d0)² |
|---|---:|---:|---:|---:|---:|
| F | 0 | .410 | .367 | .0078 | .41005318 |
| H++ | 0 | .406 | .366 | .0077 | .40614475 |
| F | .005 | .389 | .361 | .0079 | .38939882 |
| H++ | .005 | .385 | .360 | .0078 | .38562680 |

In each row (7) has a strict rational margin above d0, and the last column exceeds S0. Hence for sufficiently large P the assumed inequality R_D<=S0 is impossible under the respective analytic inputs, uniformly in N. Without using the single-row debit, the same calculations give minima >.38841445 (F, w=0) and >.38498337 (H++, w=0). For the no-profile row the direct calculation using (2) yields >.22917377 at w=0 and >.21537217 at w<=.005. No occupancy upper bound was used for the latter two. These numerical inequalities remain conditional on the analytic estimates AP2/AP3, etc.; they are not effective uniform prime distribution estimates.

## First unsupported estimate / gaps

The first remaining lock is exactly the pointwise upper on #134 equation (7), not a new statistic or unknown constant from this proof:

    R_all = (1/m³) sum_(q<r in J, a=N mod qr in I)
                qr [b_q(a mod q)-1][b_r(a mod r)-1],

where b_q counts the odd prime labels in a residue and a is the least nonnegative representative (qr>P). Proving R_D or R_all<=.4099 for all hypothetical restricted-support families in 5/3<=K<=12/7, under the F/AP2/AP3 hypotheses, would contradict the new lower. The required upper is not proved. It must account for the actual same N in both arms; average-in-N bounds and independent partitions cannot replace it. No claim is made that this upper holds unconditionally at witness-rich heights. Nor do these lower bounds prove the older analytic inputs or effective thresholds. Lean/lake not installed in this environment.

## Quantitative gain (or quantified obstruction)

The .410 threshold improves the .2763 lower of #134 on its IDENTICAL three-label weighted CRT correlation by .1337, about 48%. This gain comes chiefly from matching the cubic reciprocal weights to the clipped log mass, rather than using only the number of multi-deficient rows. The single-row debit supplies a further .0215 at F,w=0. Under H++ the threshold rises from .2733 to .406; even without either extra profile it rises from .1540 to .229. The score forces at least (.410-o(1))m³/N actual unweighted partner triples in the restricted-support F scenario since qr<N. All three components of those triples remain distinct.

The companion certifies the scalar table entirely in rational arithmetic, checks 2500 mixed arbitrary rational all-arm systems, and tests the finite inequality on 500 sampled genuine even heights at P=101,503,1009,2003,5003 (432 with nonempty multi-deficient set). All arithmetic score checks passed; the maxima of R_D in those samples were .160384, .12409506, .15471846, .11418968, .12720851 (rounded upwards where needed). The finite data give neither a uniform upper nor evidence for restricted-support existence. They do not verify the analytic hypotheses.

## Next action

Attack the exact weighted sum at one height from #134 via difference factorization or joint prime-residue dispersion, now with closing target .4099 rather than .2762 under F. Preserve actual shared-power membership if a witness-rich obstruction to R_all is found. The higher target is not an asserted upper; do not treat a mean near the independent-divisibility reference level as sufficient.

Repository/API audit: main unchanged at 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Issue #1: 87 comments, latest Claude audit Dec 23 16:16; PR #3: 4 comments; PR #134: no comments; no newer scientific PR on inspection before this one. The latest bounded workflow cycle 11 succeeded (run 51984517752); artifact 17927016308 re-downloaded and read, still leaves C11's .301 upper and Omega uncovered. Costs reported proposal $1.260544 (upper check $2.381296), audit $0.253332 (upper $0.668342), combined estimates $1.513876 and $3.049638. No paid API call or rerun. No modification of main or merge.
