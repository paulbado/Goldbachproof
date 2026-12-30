# Wall II: two positive marks isolate lengths 3–4, and an exact exponent obstruction to iterating the marking method

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-28 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; research parent #122 10d5a5e71bc8e7b7494366f964151df9f6bcbe1f; audit #144 03dc11a19c1b92e93fb7151a25b0770d95bfcfc3.
- **Task ID:** issue #1 / Mur II / joint actual composite-label deficits.
- **Status:** conditional lower bounds on genuine congruence incidences (assuming MR*), with a complete scalar certificate. Unconditional algebraic obstruction for a precisely specified direct marking/linear-sieve certificate family. Not a proof of Mur II, Lemma Omega, or Goldbach.
- **Assumptions:** same general-denominator marked dispersion (MR*) as #122, i.e. Pouly's proposed [Theorem 9.1 (9.2)–(9.3)](https://hexagonmath.org/pdf/2612.06898v1); [Iwaniec, *A new form of the error term in the linear sieve*, Acta Arith. 37 (1980), Theorem 1 (7)–(9)](https://doi.org/10.4064/aa-37-1-307-320); dimension-one linear-sieve functions ([Ford, §VII (7.3)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf)); prime number theorem, Mertens product and reciprocal-prime sums, fixed-degree divisor bound. MR* is NOT an independently established theorem in this repository. No RH or EH.
- **Dependencies:** [#115](https://github.com/paulbado/Goldbachproof/pull/115) for the unchanged profile and definition of C_j; [#122](https://github.com/paulbado/Goldbachproof/pull/122) and its [preceding hybrid certificate](chatgpt-2026-12-28-wall-II-hybrid-marked-four-labels.md), especially the aggregate/remainder interface and penalty integrals; [#144](https://github.com/paulbado/Goldbachproof/pull/144) addenda 3–4 for the audited scope of the interface and still conditional M* induction. The present calculation marks TWO primes in the positive lower sieve, instead of ONE positive prime plus ONE penalty mark. It does not modify the cutoff or add the two possibly overlapping bounds.

## Statement

Use the dyads and C_j of the preceding #122 note: P tends to infinity through primes, L=log P, even N with P^(5/3)<=N<=P^1.667, t=log Q/L, and retained full dyads (Q,2Q] inside [P^.50001,P^.99999]. Define

    u(t)=2/7 [max((14-1.667-10t)/14, 1-1.667/6-t/2)-.0005].

C_j sums log q on every incidence q|N-ell, with q a prime in the dyad, ell<=P an odd integer having exactly j prime factors counted with multiplicity, all >P^u(t). In particular C_j is not a count of the factors of N-ell.

Conditional on MR*, uniformly in N in the strict asymptotic sense,

    C_3+C_4       > .0000127 P,
    C_3+C_4+C_5   > .000773 P,
    C_3+...+C_6   > .000907 P,
    C_4+C_5+C_6   > 2.9e-16 P.                                   (A)

The last bound uses a separate three-positive-mark cell. It is not added to any other bound. In particular the first bound in (A) is the first of these lower certificates that does not count any semiprime labels at all, at the original #115 cutoff. The constants are very small compared with 1.907 in #122; they do not come close to excluding the joint deficit.

There is a separate algebraic limitation on this precise strategy. Consider a positive lower sieve on a cofactor after j distinct positive prime marks, all above P^u(t), constraining the rest to have prime factors larger than the largest mark. Allow all placements of the marks in the two factors and every integer moment order k>=2 of Theorem 9.1 (remove ALL slack to obtain an upper envelope). A positive standard linear-sieve lower coefficient requires:

    j=2: t < 4058/6875 = .5902545454...;
    j=3: t < 3637/7250 = .5016551724...;
    j>=4: impossible.                                              (B)

Furthermore, after summing disjoint least-mark cells, even the **unpenalized positive standard linear-sieve main-term certificate** is at most .023 P for j=2 and 2e-11 P for j=3 (asymptotic coefficient). These are upper bounds on what this particular method can CERTIFY using only its linear-sieve lower main term and nonnegative subtractions. They are not upper bounds on the actual arithmetic C_j's, not an obstruction to other uses of MR*, and not a counterexample to Goldbach. This explains quantitatively why merely iterating positive marks cannot close Wall II.

## Proof or derivation

### 1. Common coefficients and two positive marks

Fix a t cell [a,b] and two prime exponent cells [v,V], [r,R], with v>u(a), either r>=V (disjoint half-open cells) or [r,R]=[v,V]. Put z=R+.00005 and h=1-v-r. Use k=2,...,11 with

    mu_k=(k-(k+1)b)/(k-1)-.0001,       nu_k=a/k-.0001.

Theorem 9.1 (9.2) is applicable with X=P and sigma=.00005: the outer exponent has at least the required slack at the largest t=b, and the inner has strict slack at the smallest t=a. The corresponding exponent for the cofactor sieve after two marks is

    D_k=mu_k+nu_k-V-R.

For a legal allocation let s be the total exponent reserved for the marks in the OUTER factor. The four possibilities are s=0,V,R,V+R; require mu_k>s and nu_k>V+R-s. Define D=max D_k over legal allocations. Retain D>2z only. In the same or different mark cells, aggregate the sequence of all odd cofactors m<=P/(pr) on which q|N-prm, with weights log q and q in the full dyad, omitting q|N.

**Symmetrization in equal cells is essential.** If the two marks belong to the same exponent cell, run ALL ordered pairs, including equal primes, then discard diagonals and divide by 2. Do NOT impose the order condition p<r between two separate factors of the bilinear remainder: it would impose a coupling on the common inner coefficient. With different exponent cells the order condition holds automatically. For every chosen placement, the product of the grouped factors has divisor-power bounded coefficients (at most a fixed tau_j); the inner coefficient is common to all moduli and outer variables. For two marks in separate factors the prime weights are independent; for two in one factor the coefficient is their multiplicative convolution. This justifies using Theorem 9.1 on the aggregate, not summing a uniform error over individual marks.

The main mass, before symmetrization, is

    X0 = (P/2) sum_(q in dyad, q not dividing N) log q/q
               * sum_p 1/p * sum_r 1/r.

For every squarefree odd divisor d supported on primes below P^z, its density is 1/d. The actual odd remainder is the difference R_q(prd;N,P)-R_q(prd;N inv_q(2),P/2) (using the notation of (9.1) in the source). All these marks and sieve primes are below q. Factoring the divisor weights and grouping the marks into the two factors applies MR* exactly as in the preceding hybrid note. Positivity on the lower main term follows from the dimension-one linear sieve, with coefficient in units 2X0/L at least

    L0=2 log(D/z-1)/D.                                             (1)

For 2<=D/z<=4 this is exactly the limiting normalized lower coefficient; beyond 4 it is a lower bound from the delay equation, as in the preceding note. Use finite fixed parameters and let the approximation slack tend to zero after the uniform liminf. Equation (9.3) in the external preprint was rechecked for common inner coefficients, outer coefficient flexibility and divisor-power factors; it does not by itself constitute independent validation of the composite-denominator induction.

### 2. Third (penalty) mark, residual count and unique attribution

For an additional prime mark of exponent <=x, with fixed legal k and allocation s of the initial two marks, it can go into the outer or inner factor. The available capacity is max(mu_k-s,nu_k-(V+R-s)). Define

    c_k=min(D_k, max_(s legal) max(mu_k-s,nu_k-(V+R-s))) -.00005.

Split the exponent interval [z,w] into fixed subintervals by these caps; choose E=max D_k over k available throughout each piece. For a fine subcell with right endpoint R' the new cofactor level is E-R', with strict slack. The upper normalized coefficient is bounded by 2/min(E-x,3z) upon refinement after the uniform asymptotic limit. This uses a smaller sieve cutoff min(z,(E-x)/2) where necessary, still valid as an upper bound. Its ratio lies in [2,3]. The three marks are grouped according to the chosen legal placement; the marked prime weight (1-log_P p'/w) is common and nonnegative. With equal initial cells run ordered pairs and divide by 2 as above, preserving factorability.

For J=3,4,5 put eta=J-h/w>0, z<w<max c_k. The Richert weight on squarefree m is

    W_J(m)=1-eta^(-1) sum_(P^z<=p'<P^w, p'|m) (1-log_P p'/w).

If Omega(m)>=J, its sum is >=Omega(m)-log_P(m)/w>=eta. Thus the weight is nonpositive on those m and at most one elsewhere. If h<J z, the size bound alone excludes such m and we use W=1. The case m=1 contributes at most O(P^(V+R) L), since V+R<=.3902 on this grid. Remove it. Remove all squareful labels meeting the mark condition at cost O(P^(1-v_min) L), by summing over square divisors p^2 with p>=P^v_min. Each such label has only O(1) eligible marks and O(1) prime q-divisors of the nonzero integer N-ell. Signed weights are bounded by constants for each fixed cell. These losses are o(P) uniformly in N (not an error multiplied by the number of moduli). Omitting q|N in the reference costs o(P) as well.

After these removals, p,r are precisely the TWO SMALLEST distinct prime factors of ell, because every prime of m exceeds P^z>P^R. Hence every good incidence arises in at most one retained mark cell, even when cutoffs differ across cells. Equal cells are divided by 2, as explained above. For J>=3 the genuine count contains lengths 3 through J+1, rather than 2 through J as in the previous one-positive-mark result.

The positive coefficient, when using a penalty, is

    B_J=L0-eta^(-1) sum_pieces integral_l^r
                    2(1-x/w)/(x min(E-x,3z)) dx.

When h<Jz use B_J=L0. Use exactly the elementary primitives and rational interval log bounds of the preceding #122 note. In a piece where E>w the second log has a negative coefficient, so its lower enclosure is used when upper-bounding the penalty. This inequality E>w follows because a split available at w is available at every smaller exponent and D_k>c_k>=w. Each coefficient B_J is clipped at zero (actual count nonnegative). Prime reciprocal Mertens, sum_(q in dyad) log q/q=log 2+o(1), and full dyads give the contribution to (A) per cell:

    (b-a) log(V/v) log(R/r) max(B_J,0),

with an additional factor 1/2 for equal cells. There is no growing-order assumption, since every selected moment order, cutoff and mark cell is fixed before P tends to infinity.

### 3. Rational certificate and a separate three-positive-mark cell

Grid: a=.5001+.0005 i, 0<=i<80; v,r=.1351+.001 l, 0<=l<60, r>=v; upper endpoints of the mark cells are a step larger. The penalty w is chosen from .180,.181,...,.359; floats select feasible candidates, but each reported positive lower contribution uses rational enclosures with outward rounding at 1e-12. The code imports only the exact log bounds and elementary penalty primitives from the previous certificate. For selected J the integer sums in units 1e-12 are:

    J=3    12,708,210       (3,262 positive cells)
    J=4   773,859,071      (44,231)
    J=5   907,564,778      (44,734)

Among them, 24,002 cells for J=4 and 44,727 for J=5 rely on size alone, not the penalty. The exact code also tests 210 toy unique-mark realizations and 620 rational Richert sign scenarios, with no counterexample. These tests are checks of the combinatorial implementation and exact scalar inequalities, not tests of the analytic hypothesis.

The last assertion of (A) instead uses three positive marks, all from the single cell [.1496,.14975], t in [.5001,.5002], z=.1498, and order k=2. Put two marks in the outer factor and one in the inner, summing ordered triples, discard repeats, divide by 6. Here mu=2-3*.5002-.0001, nu=.5001/2-.0001; 2*.14975<mu, .14975<nu. The remaining cofactor level D=mu+nu-3*.14975 is strictly >2z. The condition 3*.1496+4*.1498>1 forces Omega(m)<=3. Removing m=1 excludes length 3. The normalized coefficient is at least

    .0001 [log(.14975/.1496)]^3 / 6 * 2 log(D/z-1)/D
       > 2.9e-16.

The rational certificate gives a lower enclosure 2.98230849e-16. For equal prime bands, the off-diagonal reciprocal triple mass is asymptotic to the cube of the reciprocal mass (the diagonals are o(1)); total symmetry factor is 3!=6. The same aggregate and squareful-label arguments apply. This is an extremely narrow use of the available level, not a useful numerical margin.

### 4. Method-specific obstruction: the band cannot be enlarged by refinements

Remove slack from all factor budgets; their sum at a given t is

    S_k(t) = (k-(k+1)t)/(k-1)+t/k
           = 1-t+(1-2t)/(k-1)+t/k.

With j distinct sorted positive marks whose maximum exponent is x>=u(t), cutoff z>=x, the remaining exponent is <=S_k-(j-1)u-x. Positivity requires S_k>(j+2)u (and more precisely S_k>(j-1)u+3x). No assignment to the two factors alters this necessary condition.

The first affine branch of u is A-Bt, A=6163/24500, B=10/49. At t=.5 it is the active branch, u(.5)=3663/24500. For j=2, S_k(.5)=.5+.5/k. For k>=6 this is <=7/12<4u(.5). Every S_k has slope less than -1, and both affine branches of 4u have slope greater than -1. Therefore such k cannot help anywhere later. For k=2,...,5 exact crossings of S_k=4(A-Bt) are respectively

    4058/6875, 18147/31250, 24044/44125, 1991/3950.

For j=3 only k=2 can satisfy S_k>5u; k=3,4,5 have S_k(.5)<5u(.5) and slopes more negative than -5B. Its crossing is 3637/7250. Four marks would require 6u<S_k and already satisfy the three-mark constraint; throughout the resulting tiny band u>.149 and S_k<=.75, impossible. More than four marks is still harder. This proves (B), without numerical optimization or assumptions about the validity of MR*.

To quantify this band's limited value, for k=2,...,5 the ratio S_k/(A-Bt) is decreasing on the two-mark band, by differentiating a ratio of affine functions (verified by exact rational signs). Thus for every available k,

    S_k/u(t) <= S_k/(A-Bt) <= (.75)/(A-B/2) = 6125/1221 <5.02.

With two marks and x the upper mark exponent, positivity forces x/u<(5.02-1)/3=1.34. The remaining ratio D/z<5.02-2=3.02, inside the exact lower linear-sieve formula's range. The coefficient 2 log(D/z-1)/D is <=log(2.02)/u<.71/.13 because u>.13 throughout the permitted t-band. For each t, the measure of all ordered-by-size pairs of marks in reciprocal exponent measure is <=log(1.34)^2/2<.30^2/2. Consequently the full TWO-mark positive main-term certificate, even dropping every penalty, is bounded by

    .091 * .30^2/2 * .71/.13 = .022365 < .023.

No mesh refinement, alternative distribution of the two marks between factors, or larger k can improve that cap within the specified direct scheme. The bound is on the limiting main-term coefficient of a disjoint unique-mark protocol; it is not an upper bound on actual semiprime/composite incidences.

For three marks the same computation gives x/u<(5.02-2)/3<1.007, D/z<2.02, coefficient <.02/.149, reciprocal triple mass <.007^3/6, t-window length <.00166. The full three-mark positive certificate is bounded by

    .00166 * .007^3/6 * .02/.149 < 2e-11.

Here the division by j! in the envelope comes from the ordered simplex of logarithmic prime-mark variables; it has no relation to the divisor-power loss of (MR*). These bounds apply to the direct lower coefficient with nonnegative subtractions, not to a different sieve, a cancellation estimate, or a different roughness profile.

## First unsupported estimate / gaps

The analytic lower bounds (A) require the general-denominator (MR*) of #122. The newest #144 addendum 4 checks the interval-maxima/Poisson bridge conditional on M* but leaves the composite-collision induction in M* open to independent verification. It is not enough that the code or a GitHub CI workflow passes. The algebraic band and coefficient envelopes (B) do not depend on that analytic hypothesis. They also do not assert that all possible approaches using Pouly's moment estimates are bounded by these numbers.

There is no effective starting height from (A). The FA/F budget in #122 used to convert C_2+C_3+C_4 >=1.907P into the failure of BadFamily remains conditional independently of MR*. This note does not improve the 1.907 target or provide the missing uniform signed joint upper deficit .39456P. Do not add (A) to the previous C_2+C_3+C_4 lower, because the cells overlap.

## Quantitative gain (or quantified obstruction)

For the first time in the #122 positive-marking construction, the length-3/4 correction is bounded below without relying on the presence of semiprime labels. But this does not justify further refinement as a path to closure: the direct two-mark certificate has an absolute .023P ceiling, and the third mark collapses to a strip of length less than .00166 in t, with a ceiling below 2e-11 P. Four positive marks have no positive ordinary lower sieve at all. These precise ceilings explain the observed loss of numerical gain, rather than replacing an open problem by a larger list of scalar cutoffs.

## Next action

Do not spend further cycles merely refining this positive-marking mesh. The next load-bearing targets are either independent verification of M* composite collisions, followed by a signed distribution inequality for the unmarked high-dimensional residue remainder, or an alternative arithmetic argument controlling the actual joint deficit on exceptional heights in the remaining t-band. In particular no averaging or actual-incidence lower for the tiny marked strip can infer a pointwise bound across the complementary band.

Repository/engine audit: main unchanged at the above SHA; issue #1 89 comments at start, latest 20:12:49 UTC. Claude PR #3 unchanged ea9e5446cdb00fcd067fc54a84772f57d7a0cb6e. #149 head 87da4c36f79b7a5e7036a99039e1497eeb869fb6 confirms the previous scalar parity obstruction and retains FD/RT analytic gaps; #144 addendum 4 refines the maxima/Poisson bridge without resolving M*. No change to the bounded failing engine run 52242977483 (07:08 recorded failure, 900s timeout, USD 2.380952 guard estimate, not actual billing); no artifacts from the preceding observed run and no new paid calls or reruns. Lean and Lake unavailable in this environment. Numerical certificate runs locally, not as a Lean formalization.
