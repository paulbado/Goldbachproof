# Mur II: reciprocal fibre budget forces a weighted three-label CRT correlation

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / C11 / actual joint deficits / common-height correlation
- **Status:** proved deterministic finite inequality and its uniform asymptotic consequence; numerical closing thresholds are conditional on the indicated previous analytic inputs. No uniform upper on the new correlation or closure of Mur II is claimed.
- **Assumptions:** PNT and Mertens' prime reciprocal sum; classical Brun–Titchmarsh count at reduced residues; for the three threshold rows, in addition the inputs in #133 (the small-prime log budget by fixed-level Bombieri–Vinogradov, fixed-ratio top-strip estimate, AP2/AP3 on their stated regions, and in the last two rows the indicated H++ or F log-marginal cap). The finite inequality needs none of these analytic inputs.
- **Dependencies:** [#133 joint capped excess](https://github.com/paulbado/Goldbachproof/pull/133), Statement, inequalities (1)–(5), §5 transfer to deficient membership; [#90 AP2](https://github.com/paulbado/Goldbachproof/blob/a7dd6d9eac22286e477173ed1f98268413be419d/research/proposals/chatgpt-2026-12-23-wide-pair.md); [#89 AP3](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md); [H++](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md); [F](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/research/proposals/claude-2026-12-16-factorable-dispersion.md); [WilliamsonMurII.lean](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurII.lean); cycle 11 artifact 17927016308, C11 occupancy. This note does NOT assume the conjectured C11 upper.

## Statement

Let P grow through primes, m=pi(P)-1, L=log P, and N>P be even. Let I be the odd prime labels <=P and D the actual deficient labels (each prime power on a row N-i divides another row). For a prime q define n_q=#{i in I:q|N-i}. Put J=(sqrt(P),P] restricted to primes. Let A be the exact set of deficient rows having at least two prime factors in J, and d=|A|/m. A deficient row cannot have a prime outside P nor a repeated prime in J, since that prime or its square would divide the difference of two distinct labels, of absolute value <P. Thus A is precisely D23 in C11/#133.

Define the two-arm weighted prime-label correlation

    R_D(P,N) = (1/m^3) sum_(i in D) sum_(q<r in J, qr|N-i)
                         qr (n_q-1)(n_r-1).
    R_all(P,N) = same sum over all i in I.

For arbitrary P,N, select one pair q,r on each row of any nonempty A' subset of A. Let c_q be the number of selected pairs containing q and let

    B'=sum_(q:c_q>0) c_q/[q(n_q-1)].

Then the **finite exact inequality** is

    R_all >= R_D >= 4 (|A'|/m)^3/(B')^2.                           (1)

Uniformly in N, as P tends to infinity,

    R_D >= 4 d^3/(log 2+o(1))^2 - o(1).                            (2)

No distribution of primes in large residue classes is needed for (1) or (2). Inequality (2) uses PNT/Mertens, with an explicit way to remove small-degree fibres.

Now restrict to 5/3<=K=log N/L<=12/7 and suppose there are zero witnesses (every row has prime factors <=P). Under the hypotheses of the respective row of #133, the following strict asymptotic lower bounds hold:

| Additional input beyond AP2/AP3 | Uniform lower bound for R_D and thus R_all |
|---|---:|
| none | .1540 - o(1) |
| H++ | .2733 - o(1) |
| F | .2763 - o(1) |

The last two use a new disjoint reciprocal budget debit from the SINGLE-high-factor rows. At greater K the simpler lower bound 4[d0+.97(K-5/3)]^3/(log 2)^2-o(1) is also available in those rows, where d0=.3165 or .3176. In particular under F/AP2/AP3 it is sufficient to prove R_D<=.2762 or R_all<=.2762 pointwise for the hypothetical restricted-support families (or unconditionally in this band). These are sufficient targets for a different statistic from the old .301 occupancy, not an implication between upper bounds. The arithmetic meaning of R is given below.

## Proof or derivation

### 1. Keep both arms of the same label and spend each reciprocal fibre only once

For i in A' with selected pair q,r, define a_q=q(n_q-1)/m, a_r=r(n_r-1)/m. Both positive by deficiency. These factors account for the partner labels other than i. Since q,r>sqrt(P) and qr>P, their fibres on labels intersect in at most one point, namely i. Thus partners from the two arms are ALWAYS distinct, not merely on average. Put x_i=1/a_q+1/a_r. AM-GM gives a_q a_r>=4/x_i^2. The finite sum of x_i is exactly m B'. Jensen for x^(-2) on positive real numbers yields

    R_D >= (1/m) sum_(i in A') a_q a_r
        >= 4 (|A'|/m)^3/(B')^2.

This proves (1), including when many rows reuse the same prime q. Crucially c_q<=n_q, not the total count of pair incidences if several pairs per row are retained; we select only one pair per row to pay the reciprocal cost. No injectivity across partner triples is assumed.

For (2), let T=L^(1/2), Q=P/L^2. Remove from A every row containing any q in J up to Q with n_q<T. Their number is at most T*pi(Q)=o(m), uniformly in N by PNT. For each remaining row choose any of its pairs. The exact cost for inverse degrees using n_q rather than n_q-1 obeys

    (1/m) sum_(i in A') [m/(q_i n_qi)+m/(r_i n_ri)]
       <= sum_(q in J,n_q>0) 1/q <= log 2+o(1).                  (3)

The correction for substituting n_q-1 is nonnegative and at most

    sum_(q in J:c_q>0) 1/[q(n_q-1)]
       <= (log 2+o(1))/(T-1)+sum_(Q<q<=P) 1/q = o(1).           (4)

The last sum tends to zero by Mertens (the ratio log P/log Q tends to one); this argument does not estimate the NUMBER of labels having q>Q. Use (3)-(4) in (1), with |A'|/m=d-o(1). This proves (2) with errors uniform in N, including if d tends to zero (then nonnegativity suffices).

### 2. The unused SINGLE-row budget provides a further strict gain

Write r for the fraction of ALL rows carrying at least two factors above sqrt(P), with multiplicity. In the restricted support band the transfer in #133 §5 implies r=d+o(1) uniformly; repeated high factors have o(m) rows and nondeficient rows have o(m) count under the fixed-ratio top-strip estimate. In particular, #133 gives r>=d0+.97(K-5/3)-o(1) under H++ or F. Also its unconditional-small-part argument gives mean high log mass >=K-.5-o(1). Multi rows have high log mass <=K+o(1); rows with no high factor contribute zero. Therefore the mass M_1 of high-factor log exponents on rows with exactly one high factor (sum normalized by m) satisfies

    M_1 >= K-.5-K r-o(1).                                        (5)

The left side of (3) can be improved by subtracting

    U_1=(1/m) sum_(i with exactly one high prime q) m/(q n_q).

Indeed on ALL incidences of a given q with n_q>0, the normalized sum of m/(q n_q) is exactly 1/q. Selected pairs and single incidences are disjoint. This is a common-height identity, not independent random assignment of factors.

Delete the at most O(1) single rows with q|N (since q>sqrt(P), N<=P^(12/7)); such a prime can divide N-i only for i=q. On the other rows q<P, Brun–Titchmarsh bounds n_q<=2P/[(q-1)log(P/q)], so uniformly

    m/(q n_q) >= (1-o(1))(1-t)/2,     t=log_P q.

At q=P use nonnegativity (right side zero). Let mu_1 be the log-weighted marginal restricted to single rows; its total mass is M_1, and mu_1 is dominated by the full high log marginal. Then

    U_1 >= (1/2) integral_(.5,1] (1/t-1) d mu_1(t)-o(1).
         >= (1/2)[(1/h-1) M_1
                   - integral_h^1 (1/h-1/t) C_K(t) dt]-o(1)       (6)

for any fixed .5<h<1 in the supported upper strip, where C_K=12/(5-K-2t) or 12/(6-K-3t) for H++ or F. The second inequality is the pointwise truncation 1/t-1 >= 1/h-1 - (1/h-1/t)_+. The fixed-ratio endpoint removal and continuous upper-strip marginal convention are exactly those of #133; no domination by a density on moving microscopic intervals is claimed. The negative part of the test is supported only above h.

Consequently the denominator in (2) can be replaced by log 2-U_1+o(1) for r bounded away from zero. If this upper bound on the denominator were nonpositive, (1)-(4) would already rule out such a positive fraction (the selected reciprocal sums are positive); in our numerical uses it is bounded by a positive constant. The correction in (4) remains o(1) and paid separately, even at large q.

### 3. Uniform numerical thresholds

For H++ use d0=.3165 and split at r=.321. For F use d0=.3176 and split at r=.322. If r is above its split value, (2) alone gives a coefficient strictly greater than the final target. Otherwise #133's affine bound forces K<=1.672 eventually (the upper endpoints from the affine inequalities are strictly smaller). Equation (5) then gives

    M_1 >= (5/3)(1-r_split)-.5-o(1).

Use h=.925=37/40 in (6), upper K=1.672 in the nonnegative integral. The integrand (1/h-1/t)C_K(t) is nonnegative increasing in t and in K, so 1000 equal right rectangles give rational upper bounds on the integral. The companion certifies

| Profile | Strict lower enclosure for U_1 before o(1) | Chosen debit | Lower enclosure for 4 d0^3/(log 2-debit)^2 |
|---|---:|---:|---:|
| H++ | .01200894452 | .012 | .27333683592 |
| F | .01217628559 | .01215 | .27631839631 |

For the logarithm, use log 2 < .693148 certified by 15 terms of the positive atanh series at 1/3 with geometric remainder. The last column is an exact rational lower certificate derived using that upper proxy, not a simulation. The large-r alternative gives even larger lower bounds. This establishes .2733 and .2763 on the whole band. The no-extra-profile row follows directly from #133's .2645 and (2), since 4*.2645^3/(log 2)^2>.1540 (same log upper proxy). Asymptotic errors and the earlier analytic inputs remain as in #133. The strict scalar margins allow the stated sufficient upper thresholds without claiming an effective P0.

### 4. An exact common-height correlation, rather than an abstract row law

For each q in J define the precomputable prime-residue multiplicity b_q(a)=#{i in I:i=a mod q}. For q<r in J write a for the least nonnegative residue of N modulo qr. Then

    R_all(P,N) = (1/m^3) sum_(q<r in J, a in I)
                    qr [b_q(a mod q)-1][b_r(a mod r)-1].         (7)

This follows because qr>P, so the residue a either is the unique eligible label or lies outside I. It is the SAME N in both arms and their CRT modulus. In particular (7) is NOT a product of an averaged q-residue profile and an independent r-residue profile. The score R_D has the additional actual D test. A bound for R_all implies one for R_D.

An alternative is the exact difference representation. Sum over ordered labels i,i',i'' all distinct. The only possible q>sqrt(P) dividing |i'-i| is unique if it exists, since the difference is <P; likewise for r dividing |i''-i|. Retain q<r, and N=i mod qr. Weight each retained triple by qr/m^3. This is exactly (7), and with i in D gives R_D. No primality assumption on either difference quotient is needed. Each retained triple has qr<=N-i<N. Thus in the F scenario the unweighted number of such triples with i deficient is >=(.2763-o(1))m^3/N, at K=5/3 of order P^(4/3)/(log P)^3. This is evidence of simultaneous shared-power partners, not merely pair occupancy. It provides a precise arithmetic estimate to attack with difference and residue dispersion, with no access to an artificial independent partition law.

## First unsupported estimate / gaps

A pointwise upper on (7) is not proved. The new sufficient .2762 target is for this weighted three-label correlation, not for D23/m, nor for the Lemma Omega prime-incidence statistic. The upper may fail in some witness-rich families; a uniformly restricted bound when V=0 would suffice. The ratio of these constants does not compare the difficulty of the targets. In particular an upper on an average over N is insufficient. Lower bounds are conditional on the older AP2/AP3 and profile inputs, as explicitly stated, and no Lean executable or effective P0 was available. Applying a moment calculation with independent prime residues to (7) would erase exactly the common-height constraint we need.

## Quantitative gain (or quantified obstruction)

The previous bound d>=.3176-o(1) under F/AP2/AP3 supplied only the count of actual deficient multi-factor rows. The new (1)-(7) force a three-label correlation >=.2763-o(1) with two distinct actual partners and the exact CRT condition. The single-row debit improves the simpler Jensen lower .26671 at the lower endpoint. For H++ the analogous gain is from .26395 to .2733. The formulas are uniform in N under their indicated hypotheses. This opens a different, directly computable correlation target for common-height methods without asserting a new analytic upper.

The companion uses exact rational arithmetic to check the numerical profile bounds, (1) on 640 sampled genuine even heights at primes P=101,503,1009,2003, and direct evaluation of the difference/CRT formula against the factor-based formula on the first 20 cases. The maxima of R_all in these samples were .227072, .149160, .137341 and .115883 (rounded upwards as necessary); the heights attaining these maxima had witnesses. These finite data do NOT establish any upper for arbitrary N nor validate the asymptotic input hypotheses.

## Next action

Use the explicit array b_q(a) in (7), or the unique-factor difference representation, to obtain a signed estimate for the sum at ONE N, with the weights qr and both residue crowding factors retained. In particular test whether an upper .2762 is compatible with unrestricted N and, if not, incorporate V=0 rather than claiming universal dispersion. Track the fact that the two off-centre labels are distinct, and keep the actual deficient membership if the all-row upper is too strong.

Repository/API audit: main unchanged at the stated SHA; issue #1 has 87 comments with last Claude note on Dec 23; PR #3 and #133 had no new scientific contribution on inspection. Latest bounded workflow cycle 11 succeeded (run 51984517752); artifact 17927016308 was downloaded and audited again this pass, reporting estimated $1.513876 total and conservative $3.049638. It leaves C11 unsupported. No paid API call or workflow rerun, no main change or merge.
