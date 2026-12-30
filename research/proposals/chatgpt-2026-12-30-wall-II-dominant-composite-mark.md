# Wall II: dominant composite marks extend the BV debit to the smooth-cofactor complement

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic / transfer, independent of the paid specialist lanes).
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Source research commit:** 7ce13d8fc2f38d670bb13b269ec2c5efbb5516c1 (PR #121).
- **Task ID:** issue #1 / Mur II / complementary bands and joint conditional deficits.
- **Status:** proposal; unconditional uniform asymptotic upper bounds for actual marked and smooth-cofactor pairs; proof below, independent review pending. No closure of Wall II, Lemma Omega or Goldbach.
- **Assumptions:** classical Bombieri–Vinogradov (BV) for prime counts with Li and maximum reduced residue error at the logarithmically shortened square-root level (J.-H. Evertse, [MasterMath Analytic Number Theory, Chapter 11, Theorem 11.4.4](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf)); PNT and reciprocal-prime/log-weighted Mertens; the uniform harmonic normalization and switched finite Selberg square of the dependencies. No hypothetical higher-level dispersion, factorability, RH/EH, or height averaging.
- **Dependencies:** [539a996](https://github.com/paulbado/Goldbachproof/commit/539a996edb3cd3de2717603711068b054a83b265) (prime conditional log debit and marked joint harmonic measure), [ed1bb88](https://github.com/paulbado/Goldbachproof/commit/ed1bb88469aef1c33850a5b66f82f90424321e68) (prime forbidden-gap quadratic square and bathtub), [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7) (uniform singular harmonic normalization), [06834b7](https://github.com/paulbado/Goldbachproof/commit/06834b7f5d9f3311852b97f2cd101d49e1653a98) (cofactor switch). Claude #154 still at abb1df48b9654af53c0a3828872fd07f86dde005, Addenda 13–16; no new independent audit of the two preceding ChatGPT notes visible in issue #1.

## Statement

Use the notation P prime, even N with K=log_P N in [5/3,1.68], L=log P, m=pi(P)-1. A row is an odd prime ell<=P, n=N-ell. An I-pair is an unordered pair of distinct high primes sqrt(P)<q<r<=P, qr|n, s=log_P(qr) in I=[1.295,1.414]. Set v=n/(qr), w=log_P v, a=K-1.414, b=K-1.295 and c=5/24. Then w=K-s+o(1), w<=b<=.385, and the row has at most one I-pair. Call the cofactor smooth if every prime divisor of v is <=P^c (the fixed power cutoff, not a polylogarithmic cutoff).

The previous switched upper coefficient on the entire smooth class was

    S_0(K) = integral_a^b 2(K-w)/(.5-w) * (1-log(w/c)) dw.       (1)

We prove a strict additional uniform gain using a canonical composite mark in this complement:

    (1/m) sum_(I-pairs with smooth v) s
          <= S_0(K) - 0.047698952976 + o(1)
          <= 0.987689538617 + o(1),                             (2)

uniformly in N. At the endpoint K=1.68 the gain is at least .073328295399 and the new smooth upper coefficient is <=.962060196194; at K=5/3 the gain is at least .053799450183 and the new smooth upper coefficient is <=.979248286790. These are upper coefficients from exact rational enclosures, not claims about measured frequencies. At a finite height an explicit P0 is not supplied.

The key generalization is to mark by a *squarefree product of several primes*, the product being the first descending prefix that crosses c, provided the residual cofactor is smaller than the smallest mark. The conditional BV costs depend on the **total exponent of the composite**, not the size of the individual primes. The chosen two-prime class lies entirely in the smooth complement of the previously treated p>P^c class, so its gain is genuinely disjoint.

## Proof or derivation

### 1. Canonical dominant-prefix classes

Fix k>=2 and epsilon>0 (both fixed as P increases). For a smooth v, consider k distinct prime factors p1>...>pk with exponent coordinates t_i=log_P p_i >=epsilon and t_i<=c. Let d=p1...pk and t=sum_i t_i. Impose

    t>c, t-t_k<=c, v/d < p_k, d|v.                            (3)

The residual condition ensures that p1,...,pk are precisely the k largest prime factors (counting multiplicity); none of them can divide the residual e=v/d. Every remaining prime factor is strictly smaller than pk. Since the descending partial sums first cross c at k, the tuple and k are unique. In particular different fixed k satisfying (3) yield disjoint classes; the regularity requirement is sufficient, not necessary for an arbitrary smooth cofactor to have a suitable prefix.

For each tuple define

    x=max(a,t), B=min(b,t+t_k).

The leading cofactor band at this tuple is x<=w<=B; if x>=B it has zero limiting measure. The upper boundary w<t+t_k is strict in the actual class but can be included in integrations. Endpoint perturbations O(P/N/L) from w=K-s+o(1) are negligible under the harmonic enclosure. All coordinates are bounded away from zero. For the two-prime calculation below choose epsilon=1/50; there is ample slack because for any nonempty leading two-prime band t_1<=c and w<=t_1+2t_2 imply t_2>=(a-c)/2>=.022166... . This choice still defines the class directly and does not require that every smooth v belongs to it.

The uniform singular harmonic identity of 546c4e6 implies the joint harmonic main measure on this class is

    1_(x<=w<=B) dw * product_i (dt_i/t_i)                   (4)

on ordered exponents c>=t_1>...>t_k>=epsilon satisfying (3)'s inequalities on t. To see this explicitly, for fixed d count v=d e on a fixed exponent interval. Here e<p_k makes uniqueness exact. For all retained cofactors (v,N)=1, the source singular weight has mu_N(d e)=mu_N(e)/d * (1+O_k(P^-epsilon)). Summing over e with the shifted interval and using the source uniform cumulative formula gives its length divided by d, with normalized error O_k((1+log L)^3/(d L)). Sum over all sorted prime tuples by repeated reciprocal-prime Mertens and bracket moving boundaries by fixed rectangles; the harmonic mass of boundary strips tends to zero as the mesh shrinks. Primes dividing N are excluded, and their reciprocal mass in the fixed exponent region is O(L P^-epsilon). Diagonal primes have negligible reciprocal mass, and ordering avoids any factorial overcount. These arguments are uniform in N. This is a main-measure identity, not a law for actual pairs.

By the inherited switched upper square the actual joint measure divided by m is asymptotically dominated by (4) multiplied by 2/(.5-w). This bound can also be summed over the complementary set of all smooth cofactors outside the selected class — the original proof bounds the summed absolute progression error over arbitrary subsets. We will replace only the selected class's portion of its harmonic upper coefficient.

### 2. Log-factor debit for composite moduli below BV

Remove ell|N, at cost O(L/m) on pair masses. For any fixed squarefree d as above, d<=P^b and (d,N)=1, consider **all** remaining prime labels with d|n, not just I-pair labels. Let

    X_d(ell)=(1/L) sum_(j<=sqrt(P)/(d L^C), j prime,
                         j not dividing dN, j|n) log j,

where C is fixed and sufficiently large for BV. The product of the distinct factors in d, the other factors j, and the high q,r if this row is an I-pair of the selected class marked by d divides n. They are disjoint (the high primes are >sqrt(P)); excluding j|d avoids multiplicity even if n is not squarefree. Therefore

    t+X_d(ell)+s * 1_(selected I-pair with mark d) <= K.

On each fixed rectangle of mark coordinates sum over d and over these labels. The resulting prime counts have moduli d and d*j, coprime to N and within the shortened BV range. A given modulus can arise at most k+1 times in this expansion: choose the k prime factors comprising d, and the sorted tuple is fixed. Coefficients are bounded. Deleted labels cause o(m) error (a row can contain only O_epsilon(1) prime factors >=P^epsilon and hence fixed-size marks), and label 2 is harmless. Using BV and PNT, the normalized main coefficient for a given d is

    (K-t)/phi(d) - 1/phi(d) * (1/L)
                       sum_(j<=sqrt(P)/(d L^C), j not dividing dN)
                                         log j/(j-1)
       = (K-.5+o(1))/phi(d).

The excluded factors of d have negligible log-weighted reciprocal mass because there are k of size >=P^epsilon; those dividing N cost O(log L) before division by L as in 539a996. The conditional small-prime upper cutoff has exponent .5-t-O(log L/L), uniformly positive since t<=b. Thus the mark-stratum *weighted* marginal is bounded by (K-.5) product_i dt_i/t_i in the limit. This extends the preceding prime-only inequality without any additional large-modulus theorem.

### 3. Forbidden gap conditioned on a composite mark

If a row belongs to the selected class, v<=P^B and d|v; hence any prime j distinct from the mark primes with d*j>P^B and j<=P^.5 cannot divide n (it would necessarily divide v). Define the gap

    R_d={j prime : P^(B-t)<j<=P^((.5-t)/2)/L^C,
                               j not dividing dN}.

Regardless of the k individual mark scales, this cutoff ensures d*j*j' remains in BV. The square in ed1bb88 therefore applies verbatim:

    A_j=1/(j-1), G_d=1+sum_(j in R_d) A_j/(1-A_j),
    lambda_j=1/((1-A_j)G_d),

    1_(no j in R_d divides n)
          <= (1-sum_(j in R_d) lambda_j 1_(j|n))^2.

Sum over prime labels with d|n, then over mark tuples in rectangles. The progression moduli d, d*j, d*j*j' have at most k+2 distinct prime factors; the number of representations is bounded in k (choose the k constituting d and order the at most two remaining primes). All coefficients are bounded independently of d,N. BV therefore yields summed error o(m), uniformly. By multiplicativity of phi on the distinct prime factors, the main count coefficient is precisely 1/(phi(d) G_d): expand the square and compute (1-sum lambda_j A_j)^2+sum lambda_j^2 A_j(1-A_j)=1/G_d. This is the same elementary algebra, now with a composite conditioning modulus.

Let alpha=B-t=min(b-t,t_k), beta=(.5-t)/2. For alpha bounded away from zero reciprocal Mertens gives G_d=1+log_+(beta/alpha)+o(1), allowing the empty gap. The excluded factors of dN have negligible reciprocal mass on each such fixed compact region. To include alpha→0, first omit t within delta of b (t_k>=epsilon); use the inherited harmonic upper bound there, which tends to zero with delta, and then let delta→0. Consequently the count marginal on mark strata is bounded by

    F_K(t_1,...,t_k) product_i dt_i/t_i,
    F_K=1/(1+log_+(beta/alpha)) (alpha>0), F_K=0 at alpha=0.

It is a new absence constraint complementary to the additive log-factor debit. No factorization of the raw higher-level sieve weights or independence claim on actual labels is involved.

### 4. Exact local joint optimization

Use the same weak-limit argument as ed1bb88 in the compact joint (w,t_1,...,t_k) box. Rectangle majorants and marginal bounds imply for almost every mark tuple that the limiting count density g(w) with respect to dw product_i dt_i/t_i satisfies

    0<=g(w)<=2/(.5-w) on [x,B],
    integral_x^B g <= F_K, integral_x^B (K-w)g <= K-.5.

All weak-boundary issues are covered by absolute continuity of the harmonic upper measure and the preceding epsilon/delta restrictions; taking subsequences with K convergent proves the uniform o(1). Put

    A=2 log((.5-x)/(.5-B)), u=min(A,F_K),
    H=(K-.5)A+2(B-x),
    D=min(K-.5, (K-.5)u+2(.5-x)(1-exp(-u/2))).

On an empty band put H=D=0. The decreasing-weight bathtub fills the density cap from x to z=.5-(.5-x)exp(-u/2), giving the expression in D; the additional log constraint takes the minimum K-.5. This argument is the proof of the weighted bound D on each mark stratum. H is the exact old leading harmonic upper coefficient **for that same class**. In particular H-D>=0.

Thus, for fixed k, the total improvement over the old switched smooth coefficient is at least

    G_k(K)= integral_(ordered t_i satisfying the class conditions)
                         (H-D) product_i dt_i/t_i.             (5)

This is a lower bound on the reduction of an upper coefficient, not a lower bound on actual pair mass. Since the canonical classes for different k are disjoint, one may sum gains for any finite list of k. We use only k=2; no estimate of the other classes is needed.

### 5. Certified two-prime improvement, uniformly in height

The companion uses 1/1000 rectangular mark cells. It retains only entire rectangles inside t_1>t_2, t>c, t<b and x<B for the whole specified K interval. On each retained cell, compute a lower H using smaller K and B and larger x, and an upper D using larger K, smaller x, the upper integral of the envelope A, alpha's upper bound min(b_max-t_min,t2_max) and beta's lower bound (.5-t_max)/2. This is valid because F increases in alpha and decreases in beta, and the bathtub expression increases in u and .5-x. Replace negative difference by zero; multiply by the lower cell weight area/(t1_max*t2_max). The ignored region contributes nonnegative gain. Logarithms use exact rational atanh sums with a positive geometric tail (14 terms on ratios in [1,2], after powers-of-two reduction); the lower exponential uses an odd partial sum of the alternating series at u/2<=1/2. Round outward to 10^-12.

| K | Certified lower G_2(K) | Log-debit only lower gain | Old smooth upper | New smooth upper |
|---|---:|---:|---:|---:|
| 5/3 | .053799450183 | .039158002166 | 1.033047736973 | .979248286790 |
| 1.68 | .073328295399 | .063076680837 | 1.035388491593 | .962060196194 |

Four closed height subintervals cover the full band. The certified lower gains on them, in order, are .047698952976, .052153125851, .056882003468, .061900634169. This gives the first inequality of (2).

To control S_0(K) uniformly, in the s coordinate let f(w)=(1-log(w/c))/(.5-w), so S_0(K)=integral_I 2s f(K-s) ds. Direct differentiation yields

    f''(w) = [1/(4w^2)-2/w+5-2 log(w/c)] / (.5-w)^3.

The numerator decreases in w since its derivative is -2(w-.5)^2/w^3. At w=.385 the numerator is strictly positive, certified rationally in the companion. Hence f is convex on the entire w-band, S_0(K) is convex in K, and its maximum lies at an endpoint. The endpoint upper enclosures in the table use 1/20000 rational cells. Therefore S_0(K)<=1.035388491593 uniformly. Subtracting the uniform gain gives 0.987689538617, as stated. This bound applies to the **whole smooth complement**, because the non-selected part retains its previous switched upper bound and the selected subclass's improvement is disjoint.

Finite verification: 150 constructed actual I-pair rows N-ell at P=nextprime(10^8) with dominant two-prime marks, including 75 with nonempty forbidden gaps at the unshortened cutoff. Exact integer tests checked prime-exponent cutoffs and residual <p2, and none contained a forbidden divisor. These test the finite implication only; the asymptotic argument relies on the verified analytic inputs. Lean/lake unavailable.

## First unsupported estimate / gaps

The new inequality controls a concrete smooth-cofactor class that was not addressed by the first prime-mark debit. It does not alone force the global weighted high-pair budget, which includes many other bands, nor the adaptive pointwise discrepancy V_(16,rest)^+<=.296 (S=1.10, delta=1/3000). Including the earlier marked class's upper coefficient .613550... still leaves the sum of the two crude upper bounds above 7/6, and the known global log budget remains stronger than that crude sum. A joint optimization or a genuinely stronger distribution estimate is necessary. The previous relaxed cap-26 constructions lack cofactor labels, so their full feasibility under these new constraints remains open. No effective numerical P0 has been obtained.

## Quantitative gain (or quantified obstruction)

- First extension of the conditional prime-mark method in 539a996 and ed1bb88 to **squarefree composite marks** with fixed many prime factors, with explicit bounded representation multiplicity below BV.
- Uniform actual smooth-cofactor I-band upper leading coefficient below .988, from the prior upper coefficient <=1.035389. At K=1.68 the certified gain is >.073328, with a smooth upper coefficient <=.962061.
- Prime-mark and composite-mark gains concern disjoint classes, so they can be combined with their proper harmonic weights rather than counted twice.
- This is wholly classical-BV input, not a large-modulus transfer or a model consensus.

## Next action

Extend the same conditional constraints to non-dominant first-crossing marks by computing the residual smooth harmonic fraction when v/d>=p_k, retaining canonical selection and multiplicity. Explicitly solve the joint marked/complemented relaxation rather than assuming the above local savings add to the global discrepancy. Check the specialist artefacts when available, keeping separate lane outputs and their referee audit.

**Campaign status:** main still 715bb7a and no scheduled sprint run attached to it was visible at this cycle's checks through 02:17 UTC on Dec 30; the previous direct workflow-page observation displayed zero runs. No new sprint artefact, JSON cost metadata, or API-key error is accessible; the prior legacy API run 52603223488 remains the latest visible on its old main SHA, completed successfully (prior estimated cost USD 1.656608, not charged to the new sprint). The cause of the absent record and any provider billing cannot be inferred. PR #157 is still open, no automatic merge. No paid call, dispatch, rerun, limit change or main change was performed.
