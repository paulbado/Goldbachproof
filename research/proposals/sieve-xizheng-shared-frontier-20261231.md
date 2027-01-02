# Mur II / Ω — Xi–Zheng prime-modulus cap, and necessary exact doubles beyond the previous κ=.04 cut

- **Author / lane:** ChatGPT sieve/distribution; PI Idriss Olivier Bado; independent of paid sprint lanes.
- **Date / source:** 2026-12-31, 16 UTC. #121 head initially c43600395087f21254bcc711aefcc5a933032937; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Extends 6ef345dd2d10c642c952410ca54b76bacb535e50, not a restart of the fixed-residue averaged route. 
- **Status:** quantitative necessary bounds, with explicit proof transfer from published individual reduced-residue upper bounds and the inherited shared cofactor/H++ caps. Not a new joint upper bound, not a closure of Mur II/Ω. Author manuscripts audited as below; the AMS publisher PDF itself was blocked. 
- **Dependencies:** exact row pricing and Iwaniec original individual estimate from 6ef345dd, shared envelope 37de46fb, canonical cofactor switch 684e5e00, harmonic normalization 37d1b130 and effectivity correction 28ecce259/9579bb12, H++ and terminal-atom correction d064488e, PNT/reciprocal-prime summation. New: Xi–Zheng I and II, §6.4 and §3.4 respectively. No appeal to EH, GRH, Hughes reflected target or Pouly's unverified general moduli theorem.

## 1. Explicit advance

Let P tend to infinity, N even with K=log_P N in [5/3,1.67]; empirical measure on odd prime labels ell≤P, m=pi(P)-1. Let D be the product of the distinct primes sqrt(P)<q≤P dividing N−ell, j=ω(D)≤3, s=log_P D, v=(N−ell)/D, w=log_P v. At asymptotic saturation E s≥K−.5−o(1), define Qκ={j=2, s>K−.5+κ}, hκ=E 1_Qκ, Yκ=E[s 1_Qκ]. On *every* saturated sequence in this K-band the following strict lower bounds for the liminf hold.

| κ | hκ > | Yκ > |
|---:|---:|---:|
| .001 | .0774 | .1259 |
| .005 | .0726 | .1181 |
| .010 | .0659 | .1074 |
| .015 | .0587 | .0958 |
| .020 | .0509 | .0832 |
| .025 | .0425 | .0697 |
| .030 | .0336 | .0553 |
| .035 | .0240 | .0397 |
| .040 | .0122 | .0203 |
| .042 | .0067 | .0112 |
| .043 | .0038 | .0064 |
| .044 | .0007 | .0014 |

The new cap improves all nine previously certified cuts (.0754, .1224 at .001; .0100, .0165 at .04). In particular the cutoff can reach .044. The prior Iwaniec-only dual family evaluated at K=1.67 on a floating search has negative optimized bound near this cutoff (not a proof of optimality). A non-nested consequence is the layer-cake lower bound

    liminf E[1_{j=2} (s−K+.5)_+] > .0018247.

Indeed, for κ_0=0 and subsequent κ_i in table order, the integrand tail probability h_u is decreasing in u, so integrate over each [κ_(i−1),κ_i] and pay (κ_i−κ_(i−1)) h_(κ_i). The listed decimal constants give the rational sum .0018247. Do not add the nested populations themselves.

Without saturation, limsup c<.211 for c=E1_{j=3}, improving .213. In the narrow branch of 85f8ebc (saturation plus limsup b≤.31 for b=E1_{j≥2}), genuine exact-double rows with .0004≤w≤.125 and max high exponent≤.975 now have liminf fraction >.0569. Again these are lower bounds on necessary cohorts, not an assertion of actual saturated sequences.

## 2. Primary source audit and a branch ambiguity to avoid

- Ping Xi, Junren Zheng, *On the Brun–Titchmarsh theorem. I*, Trans. Amer. Math. Soc., DOI 10.1090/tran/9727 (publication listing 16 Nov 2026; publisher PDF inaccessible here). Use authors' revised primary manuscript [arXiv:2404.01003v3](https://arxiv.org/html/2404.01003v3), (1.3), Theorem 1.2, Proposition 4.1 (4.10), §6.4 end and Remark 5.
- Same authors, *On the Brun–Titchmarsh Theorem. II*, IMRN 2025 issue 21, rnaf337, DOI 10.1093/imrn/rnaf337, [arXiv:2504.12692v2](https://arxiv.org/html/2504.12692v2), (1.1), Theorems 1.1–1.2, Proposition 2.1 (2.3), §3.4.
- Both state an upper bound for the maximum over all reduced residue classes, of the form (C(t)+ε) P/[φ(q)log P], for prime q with log_P q=t. The proof-level residue parameter enters in Fourier inversion as ah d^{-1} mod q, with gcd(a,q)=1. Unlike fixed-a averaged distribution, there is no bound on the integer lift N. The uniformity in t on fixed compact subranges follows from the strictly positive margins in the size constraints M,N and fixed small ε; the bounds depend on ε and the fixed compact interval, not the residue.

There is an overlap in the accessible rendering of I Theorem 1.2 around the first two branches: it prints the second range starting at 1/2 as well. **Do not choose the second constant at t=.5**: it would spuriously give 32/10.5, better than the later paper II. Derive it from the explicitly stated end of §6.4 (equations (6.13),(6.14),(6.17)). At every fixed strict interior range take M≈x/q times x^{-ε}; the exponents for N are the minimums of the following respective pairs:

    [1/2,32/61): (1−27t/16, (1−t)/4)
    [32/61,7/13): (2/3−25t/24, 1/3−5t/12)
    [7/13,4/7): (3/4−19t/16, 3/8−t/2).

The internal points at which the minimum switches are precisely 12/23, 8/15, 6/11. The sieve level D=MN has exponent δ=1−t+min(pair) apart from the fixed ε loss. Proposition 4.1 gives C=2/δ; thus I's six successive coefficients are 8/(5−5t), 32/(32−43t), 24/(16−17t), 48/(40−49t), 16/(11−12t), 32/(28−35t). I Remark 5 explains why one must not expect its improvement at t=.5. II §3.4 proves a different D-level: taking ν=8 gives D=x^(23/15−2ε') q^(−217/120) for t in [1/2,34/67), so Proposition 2.1 gives C=240/(184−217t). This coefficient meets I's first at 34/67. We use this only strictly below the upper endpoint. The estimates in I (6.1) and II (2.4) pertain to factorized remainders; we make no claim of an arbitrary-weight bilinear estimate.

Use the following explicitly conservative disjoint bands, with η=1/100000; use Iwaniec C0(t)=8/(6−7t) elsewhere on [.5, .6666]. Boundary points of angular bands do not cause atoms: for each endpoint, ordinary BT on a shrinking fixed neighborhood bounds its incidence mass by O(width)+o(1), and then width tends to zero.

| subband [l,h] | C(t) |
|:--|:--|
| [1/2,34/67−η] | 240/(184−217t) |
| [34/67−η,12/23] | 8/(5−5t) |
| [12/23,32/61−η] | 32/(32−43t) |
| [32/61+η,8/15] | 24/(16−17t) |
| [8/15,7/13−η] | 48/(40−49t) |
| [7/13+η,6/11] | 16/(11−12t) |
| [6/11,4/7−η] | 32/(28−35t) |

The switch at 12/23, 8/15 or 6/11 is internal to its proof-size regime, not a limit of validity, and either adjacent formula agrees there. Each denominator is positive, and each coefficient ≤ C0 on its own band; both tests reduce to rational linear endpoint checks. The small extra gaps keep strict positive proof margins at the inter-regime endpoints. All moduli here truly are prime, not composite high products, and the use of every reduced class is explicit. If q|N then ell=q; there are O(log N) exceptional labels, negligible uniformly. Therefore by reciprocal-prime summation, the normalized angular incidence measure obeys the weak upper cap dI(t)≤C(t)dt/t. In particular for fixed angular cutoff a≤.6666,

    E A_a ≤ U_X(a)+o(1),   A_a=Σ_high (a−t)_+,
    U_X(a)=∫_.5^a (a−t) C(t)/t dt.

This is strictly smaller than the preceding Iwaniec U_I once a is above the first band. The transfer does NOT require independently reproving all algebraic-geometric estimates of Kloosterman sums in II, and the v3 manuscript is the direct source for I's proof-level regime sizes. Independent audit of those deep primary estimates is welcome. No statement of finite effectiveness is made.

## 3. Shared pointwise prices and uniform constants

For each cell [L,H] of K, use new choices of a,z,μ with s0=H−.5+κ and β=(s0−z)/(2a−s0)>0. Let X=1_{j=2,s>s0} (count), or s times that indicator (mass); T_z=Σ_high(t−z)_+. Let

    G(w)=max(0,(1+β)(H−w)−z−3βa,g2(w)),
    g2(w)=H−w−z−μ (count), or (1−μ)(H−w)−z (mass).

As in 6ef345dd, every actual row satisfies

    s ≤ z+β A_a+T_z+μ X+1_{j≥2} G(w).

For one or zero high factors, z+T_z suffices. For j=2,s≤s0, use A_a≥2a−s and the definition of β. For j=3, use A_a≥3a−s and s≤H−w. Short doubles use the remaining branch g2, dropping nonnegative angular/top terms. Thus G is charged to actual rows jointly, and not separately to both mutually exclusive j. H++ bounds E T_z by H_H(z)=∫_z^1 12(t−z)/[t(5−H−2t)]dt+o(1). The switched cofactor capacity for j≥2 gives ∫G(w)2/(.5−w)dw+o(1) when G is supported on w<.08, as verified below. Averaging the row inequality and using saturation E s≥L−.5−o(1) yields

    E X ≥ (L−.5−z−β U_X(a)−H_H(z)−∫G(w)2/(.5−w)dw)/μ − o(1).

All thresholds are fixed rational numbers within 300 fixed height cells. Since s0≥K−.5+κ, X is dominated by the desired score. Uniform o(1) over the band follows from the finite collection and the strict parameter margins.

For the triple cap, use a=.59413. Every triple row contributes angular debit at least 3a−K+w. The lower-fill bound (0365d942, 6ef345dd) gives E[w 1_{j=3}]≥c/2−1+exp(−c/2)−o(1). Hence necessarily

    (3a−K)c+c/2−1+exp(−c/2)≤U_X(a)+o(1).

The left side is strictly increasing for c≥0, K≤1.67. Checker verifies it strictly exceeds U_X at c=.211, K=1.67. With narrow b≤.31, 85f8ebc retains b>.306 and D_tail+D_H<.001853. Remove all triples, short w<.0004 by switched cumulative cap, and any w>.125 or max t>.975 by deficit cost ≥.0509 on their union (not by two separately charged deficits). Remaining genuine exact-double fraction at least

    .306−.211−2 log(.5/.4996)−.001853/.0509 > .0569.

No independence of two high primes or of v assumed. Same geometry min t>9/16, sum t>597/400 and sum t<K−1/3000 as previous narrow branch, asymptotically.

## 4. Exact certificate and limits

Companion checker sieve-xizheng-shared-frontier-20261231.py at 05266bd4b57ac1911374ecaeb3c83cc87f5f3652 verified 7200 rational cell inequalities. For each band the primitive integral is

    ∫_l^h c(a−t)/[t(A−Bt)] dt
      =c[(a/A)log(h/l)+(1/B−a/A)log((A−Bh)/(A−Bl))].

It computes a rational upper bound for U_X by subtracting the rational **lower** Iwaniec band integral and adding the rational **upper** Xi band integral. The 12-term atanh logarithm expansion includes the explicit positive geometric remainder; coefficient signs determine direction. Additional assertions verify positive denominators, domination of the old coefficient, disjoint bands, correct support, and triple cap via alternating exponential Taylor lower estimate. Minimum certificate for κ=.001 is .07769711000773463 (count) and .1261438122150554 (mass); κ=.044 .00097178597099479 and .00161446916619465, respectively, strictly exceeding the listed rational claims. The narrow cohort is .05699464453076036. All 212760 sampled actual prime-row prices passed (finite diagnostic only). Lean/lake absent. No paid calls, no reruns, no main modification.

**First remaining lock:** a genuine SAME-row upper bound on these strengthened nested double populations or their common positive-excess integral, coupled to the other saturated deficits; an unsigned estimate valid for generic heights alone does not suffice (see actual complementary-cycles abundance at 1612df5d). The refinements are modest but strict; do not infer that the absolute lower/upper gap of Mur II has closed.
