# Mur II: jointly clipped pair and triple excess raises the C11 occupancy threshold

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / C11 / actual deficient multi-factor occupancy / central band
- **Status:** proved deterministic implication of the stated AP2/AP3 and marginal-profile inputs, with a rational numerical certificate. These analytic inputs are earlier research propositions, not re-proved here. No pointwise upper occupancy estimate or exclusion of Wall II is asserted.
- **Assumptions:** PNT, Mertens, classical fixed-level BV strictly below 1/2, Brun–Titchmarsh; base Theorem S/B fixed-ratio upper strip estimate (for endpoint and private-base deletion). AP2 and AP3 measure bounds stated precisely below, on 5/3<=K<=12/7. In separate rows assume H++ or F only for the high marginal. Neither profile is needed for the first row. The small-part CDF of #130 is not assumed.
- **Dependencies:** [AP2 #90 statement (1)](https://github.com/paulbado/Goldbachproof/blob/a7dd6d9eac22286e477173ed1f98268413be419d/research/proposals/chatgpt-2026-12-23-wide-pair.md), [AP3 #89 (1)](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md), [#90 exact-double count-chord](https://github.com/paulbado/Goldbachproof/blob/584bab7d78f18424e198b126e5198bfa67df8759/research/proposals/chatgpt-2026-12-23-count-chord.md) (comparison: it gives an exact-double bound and subtracts the entire triple cost), [H++](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md) and [F](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/research/proposals/claude-2026-12-16-factorable-dispersion.md); [cycle 11](https://github.com/paulbado/Goldbachproof/actions/runs/51984517752), artifact 17927016308, proposal §4(16)–(19) and §§6–7, audit A/C11; [#130](https://github.com/paulbado/Goldbachproof/pull/130) for the adaptive small-part alternative. This note concerns the SAME multi-factor statistic as C11, not the exact-double statistic of #90 or #129.

## Statement

Let P tend to infinity through primes, L=log P, m=pi(P)-1, and take any even N with

    k0=5/3 <= K=log N/L <= 12/7=k1.

For an odd prime label i<=P let j_i be the number of prime factors >sqrt(P) in N-i, counted with multiplicity. Let D23 be the number of deficient labels with j_i>=2 (the actual shared-prime-power criterion of WilliamsonMurII.lean). A witness row contains a prime factor >P; first assume there are no witnesses. With d=K-k0, the following sufficient-profile lower coefficients are strict asymptotic bounds on D23/m:

| Profile inputs in addition to AP2/AP3 | Lower bound, uniformly in each height | At K=5/3 | At K=12/7 |
|---|---:|---:|---:|
| No extra high-marginal profile | .2645 + 1.12 d | .2645 | .3178333 |
| H++ | .3165 + .97 d | .3165 | .3626905 |
| F | .3176 + .97 d | .3176 | .3637905 |

The rational certificate gives respectively a further margin >.000345, >.000554, >.000591 before the uniform asymptotic error. A witness fraction w (possibly depending on P,N) can be allowed at a cost at most 1.18 w in each coefficient, now counting only nonwitness deficient multi-factor rows. In particular w<=.005 costs at most .0059. Under restricted support, the sufficient hypothetical upper bound on **the actual C11 statistic** at the lower endpoint can be relaxed from .301 to .3164 with H++, or .3175 with F, provided AP2 and AP3 are also valid. Nothing in this implication proves that upper bound.

### Analytic hypotheses used in the conversion

Write nu_2 and nu_3 for normalized counts of sorted distinct high-factor pairs and triples over the labels, with each pair (respectively triple) counted separately and normalization 1/m. Thus they count incidences, not all mutually exclusive row types. In the notation t<=u<=z for exponents log_P of the factors, put C(K)=4/(2-K). We use:

1. AP2: for nonnegative continuous tests supported on .5<=t<=u<=1, t+u<=K and u>K-1, the upper limiting density of nu_2 is C(K)/(tu), with uniform additive o(1). The excluded exceptional region in #90 is wholly below u=K-1. Tests supported a fixed distance from that region do not incur its multiplier.
2. AP3: the upper limiting density of nu_3 is C(K)/(tuz) on .5<=t<=u<=z<=1, t+u+z<=K, with uniform additive o(1).
3. H++ or F: on fixed upper strips, the log marginal of prime factors <=P has upper density 12/(5-K-2t) or 12/(6-K-3t), respectively, in log-base-P factor size t. Thus an upper bound for the empirical average of sum_(sqrt(P)<q<=P) (log_P q-h)_+ is

       U(K,h) <= (12/A)[-h log(1/h)+(A/B-h)log((A-Bh)/(A-B))]+o(1),

   with (A,B)=(5-K,2) or (6-K,3). This follows by partial fractions from the integral of 12(t-h)/(t(A-Bt)) on [h,1]. Endpoint strip removal is as in C11 (fixed width tending to zero after P->infinity); do not assume a moving modulus distribution at 1.

These are precisely upper measures, no independence, lower distribution, or additional factorability assumptions. The H++ and F estimates have different analytic derivations. Both numerical conclusions are conditional on the indicated inputs plus AP2/AP3; the first row is NOT unconditional if those proposed pair/triple bounds have not yet been certified.

## Proof or derivation

### 1. Count all large factors once, and clip before subtracting a row baseline

Write S_i for the log-base-P mass of prime factors <=sqrt(P), with multiplicity, and T_i for that of the remaining factors. The identity S_i+T_i=log(N-i)/L=K+o(1) holds uniformly. Moreover E S_i<=.5+o(1), where E is the empirical average. To justify: apply ordinary BV for prime moduli <=P^(.5-kappa), then BT to the remaining primes up to sqrt(P), whose weighted contribution is O(kappa); let kappa decrease after P grows. Moduli dividing N can divide only the label equal to their prime factor and contribute O(log N) total logarithmic weight. For higher prime powers <=P^.49, BT and convergence of sum log(q)/phi(q^a), a>=2, give O(m) weight. For larger powers the elementary upper bound P/q^a+1, convergence of sum log(q)/q^a, and O(sqrt(N)L²)=o(P) rounding weight give o(P). Thus

    E T_i >= K-.5-o(1).                                               (1)

Also rows with a repeated high prime factor have cardinality o(m) by summing P/q²+1 over sqrt(P)<q<=sqrt(N) (K<2). They may be discarded with o(1) loss, since total log mass per row is bounded. Every remaining nonwitness row has at most three high factors.

Choose h in [K/2,1] with h>K-1, and a positive v with h+v>max(2(K-1),3/2) and h+v<K. For a nonwitness row with sorted high exponents (t_i) put

    W_j = sum_(a=1..j) min(t_a,h) - h.

For j=0,1 the clipped sum is <=h. For j>=2 the clipped sum is exactly h+W_j. Pointwise,

    T <= h + sum_a (t_a-h)_+
               + v 1_(j>=2) + (W_j-v)_+ 1_(j>=2).                      (2)

A witness row instead costs at most K (so may be paid by h plus K-h on each such row, even if all its other charges are retained). Let r be the empirical fraction of nonwitness multi-factor rows. Taking expectations, (1) implies

    v r >= K-.5-h - U(K,h) - C2(K,h,v) - C3(K,h,v)
                         - w(K-h) - o(1),                             (3)

where C2 and C3 are upper bounds for the pair-specific and triple-specific excess. When h=1 all nonwitness factors have size <=h so U=0, with no marginal profile needed.

This is the new joint step. The previous C11/#130 inequality charged the whole high overshoot and then the whole residual high mass on multi rows. Here the high overshoot is removed **from the row before estimating either pair or triple excess**, and v r includes both exact doubles and triples. The earlier #90 exact-double calculation instead paid the entire triple weight. In (3) triples only pay the excess above the same v already charged to all multi rows. The resulting gain does not require reusing the small-part CDF or identifying pairs with rows.

### 2. Pair correction uses only the simple AP2 region

For a double with exponents t<=u, s=t+u<=K, t<=K/2<=h. Therefore

    W_2=min(t,s-h),   (W_2-v)_+=min((t-v)_+,(s-h-v)_+).

The correction vanishes unless s>h+v>2(K-1) and t>v, so u>=s/2>K-1. In particular the AP2 exceptional multiplier is absent. Triple rows have pair sums <=K-.5 and cannot contribute to this support since h+v>1.5>K-.5; using all pair incidences only increases the nonnegative upper bound anyway. Changing variables (t,u)->(t,s) has Jacobian one. Since .5<=t<=u<=1 gives s-1<=t<=s/2 on the strip s>1.5, we may take

    C2(K,h,v)= C(K) integral_(h+v)^K integral_(max(s-1,v))^(s/2)
              min(t-v,s-h-v)/(t(s-t)) dt ds,                           (4)

where an empty inner interval contributes zero. We use v>.5 in all numerical rows. The denominator is positive. This uses exactly the local joint AP2 estimate, not an upper bound on the whole D23 count and not the AP2 exceptional triangle.

### 3. Only the excess of triple rows needs to be paid

On a triple t,u,z>.5 with total s<=K, each factor is <=K-1<h. Hence W_3=s-h. In coordinates x=t-.5,y=u-.5,z'=z-.5 with x+y+z'=b, the sorted cross-sectional measure in two free coordinates is b²/12: the full simplex slice has coordinate area b²/2, divided by six by symmetry. Also

    t u z >= (1+2b)/8.

Use AP3 to obtain

    C3(K,h,v) <= (2 C(K)/3) integral_0^(K-1.5)
                  (1.5+b-h-v)_+ b²/(1+2b) db.                         (5)

Both (4) and (5) are upper bounds for *excess* mass, not counts. In the numerical regime the triple correction is only about .00065 at K=5/3 under the H++ parameter choice, whereas subtracting the total triple weight would cost about .00705. This accounts for the new multi-factor rather than exact-double improvement.

### 4. Certified affine bounds

Divide [k0,k1] into 120 equal cells [k,Kmax] and write d0=k-k0. For each cell choose fixed rational parameters:

| profile | h | v |
|---|---|---|
| none | 1 | k-1-.075-.3 d0 |
| H++ | .911+.112 d0 | .649+.665 d0 |
| F | .908+.114 d0 | .651+.666 d0 |

Evaluate the positive costs U,C2,C3 at Kmax (their integrands/caps and integration domains are nondecreasing in K for fixed h,v). Evaluate the linear term K-.5 at k. Divide by v and compare with the claimed affine coefficient evaluated at Kmax, whose slope is positive. This verifies uniformity even at a moving K. The term (K-h)/v is <1.18 in every cell.

All checks use the companion exact rational script. For (4), 160 equal intervals [s0,s1] from h+v to Kmax contain the true t-domain in [a,b]=[max(s0-1,v,.5),s1/2]. Bound the numerator by min(t-v,s1-h-v) and the denominator below by t(s0-t). Divide the enlarged interval into 12 equal pieces; concavity gives a positive lower denominator at an endpoint. The numerator is integrated exactly by the difference of squared positive parts. Round each contribution upward to a multiple of 10^-12. For (5) a 160-step right rectangle is an upper sum because the positive-part factor and b²/(1+2b) are increasing. For the logarithms in U use 12 terms of the positive atanh series with geometric remainder; use the lower enclosure for the negatively signed logarithm. Every number in the certificate is rational.

The minimum strict margins above the target affine coefficients were .00034519747 for the no-extra-profile case, .00055483196 for H++, and .00059128176 for F. The test also checks (2) on 4,575 finite configurations including multiplicities. These are numerical certificates of the real-variable implications, not checks of the analytic input.

### 5. Transfer to actual deficient membership

Every nondeficient nonwitness row has a private prime power with base <=P. Assign the row such a base; different rows use distinct bases, by comparing the exponents of two powers of the same prime. For fixed T0>1 the bases <=P/T0 give at most pi(P/T0) rows. The remaining private owners are at most [sum_(P/T0<q<=P) log(q) n_N(q)]/log(P/T0), which is o(m) for each fixed T0 by the base fixed-ratio top strip estimate. This is the same transfer as cycle 11 (15), with the order of limits P first, T0 second. Consequently nonwitness multi-factor occupancy differs from its deficient portion by o(1) in normalized count. This proves the stated bounds on real D23, including the stability penalty. A prime complement or another witness is not silently assigned to a nonwitness row.

## First unsupported estimate / gaps

The first missing closing estimate is still a **uniform upper bound** on D23 on the actual prior-rank/admissible heights. With the AP2/AP3 and H++/F assumptions, the sufficient target can be loosened to .3164 or .3175 respectively (under restricted support). The conclusion does not establish either upper bound. The older AP2/AP3 and profile analyses remain necessary inputs and no effective P0 is supplied. No Lean executable (lean/lake) was present. This is not an unconditional contradiction, and a numerical exceptional set or model-average upper bound cannot substitute for the target.

## Quantitative gain (or quantified obstruction)

Relative to #130's narrow-band .30717 (H++) and .30792 (F), the new lower bounds at 5/3 are .3165 and .3176, an increase of >.0093 and >.0096 in the normalized actual multi-factor deficient statistic. These are conditional on the additional AP2/AP3 upper bounds; no dominance of the respective hypothesis sets is claimed. The new affine bounds cover the whole common AP2/AP3 band up to 12/7 rather than just through 1.67. They retain a margin even at a fraction .005 of witness rows.

As in C11(27), if a precisely matched central subset is verified to have size <=c m, the residual out-of-central count is at least (.3165-c-o(1))m under H++ or (.3176-c-o(1))m under F at the lower endpoint. Relative to .2463 for the same residual statistic the corresponding crossing values for c are .0702 and .0713, replacing C11's .0557; no unverified central box estimate is plugged in here.

## Next action

Seek the pointwise upper on the actual remaining multi-factor deficient labels using the shared-power structure and the common height, rather than a further use of the abstract row-law inequalities. The new calculation localizes the surplus to the pair/triple excess strips, but cannot by itself control total pair occupancy; even the old full-pair cap is much larger than the new sufficient target. Keep the exact-double and multi-factor statistics separate.

Repository audit: main still 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; issue #1 still 87 comments, last Claude audit Dec 23 16:16 (PR #98); PR #3 unchanged, PR #132 unchanged on inspection. Cycle 11, run 51984517752, last bounded run succeeded; artifact 17927016308 downloaded and audited in this pass, total estimated $1.513876, conservative $3.049638. It still reports the .301 target unsupported. No paid API call or workflow rerun. No main modification or merge.
