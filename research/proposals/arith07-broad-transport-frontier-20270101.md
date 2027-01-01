# Mur II — height-adaptive transport dual crosses the broad-b frontier

- Lane: arithmetic/combinatorics, PI Idriss Olivier Bado, 1 January 2027 07 UTC; independent of paid sprint lanes.
- Source commit: `44c574a76bddc2d7825f8e198d8eb5536a59c4a3`, plus local arith06 (commit `aa00cb82020872aced4f35ccbd6a5e961828ab3e`, signed corner functional and exact-height reference), arith05 rational certificates, and mathematical parent six-defect `58821bd7447dd4485e1631a2b5163cb5086c272e`. Main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2` untouched. Issue #1 through 8273108429 per parent snapshot.
- Status: **proved new conditional broad-branch angular excess** over the inherited asymptotic F/cofactor assumptions, with a new height-dependent frontier and unconditional sparse counts of the genuine statistic. No proof of F, pointwise angular bound, Mur II, Lemma Ω or Goldbach. No API calls/reruns, workflow edits or main edits. Lean/lake unavailable.
- Exact companion `arith07-broad-transport-frontier-20270101.py`.

## 1. Concrete target and range

For P prime tending to infinity, N even, K=log_P N, m=π(P)−1; uniform empirical expectation over odd prime labels ell≤P. Let D be the product of distinct high primes sqrt(P)<q≤P dividing N−ell, s=log_P D, w=log_P((N−ell)/D), M the event D has ≥2 such prime divisors, and b=Pr(M). Let S=S_c be the sum of log_P p over distinct primes p≤P^c dividing N−ell. Fix c=.074.

Define W_{c,h} as the mean weighted incidence of pairs p<r, p≤P^c, r≤sqrt(P), sqrt(P)<pr≤P^(.5+h), pr|N−ell, with weights log_P p log_P r and 0<h≤c. Its reciprocal reference is μ(c,h)=ch−h²/2. V_c=W_{c,c}. As in angular02, ordinary BV and weighted Mertens give E L0=.5+o(1), L0=sum distinct low-prime exponents; expansion of S L0 and removal of reciprocal diagonals gives V_c=E[(L0−.5)S]+o(1). The asymptotically saturating hypothesis Es≥K−.5−o(1), uniform s+w=K+o(1), w≥L0 and bounded K imply E w→.5 and E(w−L0)→0. Consequently on every limiting law,

    0≤S≤w≤K,   E w=.5,   V_c=E[(w−.5)S].                    (1)

Here we use the inherited two marginal caps, NOT the narrow-b bound or the common six-defect budget:

    ν(dw)=2dw/(.5−w),  for the multi-row w marginal on [0,u], u=.072;
    Γ_K(t)dt=12dt/[t(6−K−3t)], t∈[z,1], z=.92,
        for high singleton t=log_P q, with w=K−t.

For nonmulti rows outside high singleton t>z, w≥K−z. The first cap is the canonical rough quotient switch, including triples and repeated high powers left in v, from 684e5e00/37d1b130 and `wallii-full-high-bathtub` §A; not dependent on b≤.31. Second is F in the audited high interval only, `omega-factorable-uniform` §1 and 58821bd §1. The proven abstract transport result below holds for K∈[5/3,2] whenever these caps hold; the project application stated without additional cap-range audit is [5/3,1.68]. We do not infer the caps on any unreviewed extension from the abstract theorem.

## 2. Expand the exact polynomial dual domain

Use unchanged arith05 certificate c=.074: λ=.679227218509, degree-10 rational Q, and nondecreasing piecewise-linear G (coefficients and knots in arith05's DATA). G is constant for w≥a0=5/3−z=56/75; extend constantly for w>K1, K1=1.6687. Exact Sturm checks gave

    (w−.5)(S+λ) ≥ Q(S/(3c))+G(w),   0≤S≤w≤K1.              (D)

For w>K1 with S≤K1, hold S fixed and increase w from K1. G constant and LHS increases since S+λ>0. For S>K1 hold S fixed and minimize in w≥S at w=S. Put x=S/(3c). The necessary new diagonal polynomial is exactly

    −λ/2−G(a0)+3c(λ−.5)x+9c²x²−Q(x).

The companion independently verifies its strictly positive rational endpoints and zero real roots on [K1/(3c),2/(3c)] by Sturm. Hence (D) holds for the full triangle 0≤S≤w≤2, with no extrapolation of finite diagnostics. Rechecking old knots adds 363 exact tests; one new diagonal test covers the entire added domain. Taking E and using (1) gives V_c≥E Q+E G.

## 3. Keep the height information instead of replacing it by K0

Set d=G(a0)−G(u)=.505610936805 >0. Multi and nonmulti contributions give

    E G ≥ b G(u)+∫_0^u [G(w)−G(u)]ν(dw) + (1−b)G(a0)−H(K),
    H(K)=∫_z^1 [G(a0)−G(K−t)]Γ_K(t)dt.                      (2)

For multi rows the correction on [0,u] is nonpositive, outside nonnegative. For nonmulti high singletons the correction to G(a0) is nonpositive (and zero beyond a0), so substitute the upper Γ_K into the deficit. No separate worst distributions were induced: both means refer to the same actual limiting rows. This works for every b∈[0,1], including b>ν([0,u]) and b=.31 being irrelevant.

Let f(w)=G(a0)−G(w), nonnegative nonincreasing, zero for w≥a0. For K∈[5/3,1+a0],

    H(K)=∫_{K−1}^{a0} f(w)κ(K,w)dw,
    κ=12/[(K−w)(6−4K+3w)].

Throughout the integration t=K−w∈[z,1]. The denominator t(6−K−3t) decreases in t, giving κ≤12/(3−K), and ∂_K κ = κ[4/(6−4K+3w)−1/(K−w)]≤48/(3−K)^2≤48 for K≤2. Endpoint κ(K,K−1)=12/(3−K)≥9. Leibniz gives

    H'(K)≤ f(K−1)[−9+(1−z)·48] = −5.16 f(K−1)≤0.          (3)

f continuous, kernel smooth on this domain, moving interval length ≤1−z=.08. For K≥1+a0, H=0 exactly, so (3) establishes monotonicity on all [5/3,2]. Unlike arith06 the benefit is retained at every new lower edge L of the K band.

Arith06's signed degree-10 finite-difference corner estimate uses ordinary MV only, with 10c=.74<1 and exact signed correction of clipped cube moments beyond BV. Together with its reference at K0=5/3,b=.31 it certifies V0>.00598537035154. Thus for **every limiting law** K∈[L,2] and b≤β, with L≥5/3,

    V_c > .00598537035154 + H(K0)−H(L) − d(β−.31).          (4)

In particular this is a continuous quantitative frontier before discretizing K,b. No six-defect estimate is used to enforce K or b in (4); applying old K1 derived only under b≤.31 would be circular. Eq. (4) uses a single valid common-row polynomial inequality and actual b.

## 4. Certified frontier and sparse counts

Independent primary literature: ordinary maximal reduced residue BV, R. C. Vaughan, *The Bombieri–Vinogradov theorem*, Theorem 1 (1)–(4), https://personal.science.psu.edu/rcv4/Bombieri.pdf; Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973) 119–134, Theorem 2, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf. For discarded angular tail use **published** Iwaniec 1982 *On the Brun–Titchmarsh theorem*, Thms5–6, p.118 (3.3), https://projecteuclid.org/journals/journal-of-the-mathematical-society-of-japan/volume-34/issue-1/On-the-Brun-Titchmarsh-theorem/10.2969/jmsj/03410095.pdf. New direct primary-PDF retrieval gave iframe or inaccessible mirror, so proof audit inherited from angular03 and arith06, not claimed freshly line-read. Reopened Xi–Zheng [arXiv:2404.01003v4](https://arxiv.org/html/2404.01003v4) §1 Table 1, which explicitly matches Iwaniec Theorem 6's general-modulus coefficient 8/(6−7α) on [9/20,2/3]. Our exponent strip [.53,.574] is a compact interior; no fixed-residue or modulus-shape shortcut. No Pouly or candidate semiprime cap used. Nonreduced label tuples negligible since number of pair moduli O(P^.574)=o(m), each with ≤2 exceptional labels.

Subtract discarded tail upper bound T(c,h)=∫_h^c (c−x)8/(2.5−7x) dx when h<c. Coefficients are increasing in x, integrate right endpoint on cells width 10^-5 with exact linear area and outward rounding 10^-18. For h=c, T=0 (no Iwaniec dependency). For H integral on each G linear cell G=A+Bw, substitute t=K−w: ∫(G(a0)−A−BK+Bt) Γ_K(t)dt. Use the exact primitives ∫Γ_K=(12/(6−K))[log t−log(6−K−3t)], and ∫tΓ_K=−4log(6−K−3t). Rational logarithmic enclosures from 32-term atanh with explicit remainder suffice; signs preserved. An independently recomputed H(K0) reference interval overlaps the direct arith06 reference exactly.

The following b ceilings certify **strict lower W>U** under saturation with limiting K≥L and b≤the corresponding ceiling. Last two rows of table are abstract-cap conditional outside the currently stated Mur II band, nothing claimed about actual existence there. The first five rows concern the project band [5/3,1.68] including upper endpoint. Values rounded conservatively; actual exact gaps in the script.

| L | gain H(K0)−H(L), lower rounded | β max, h=.03 | β max, h=.05 | β max, h=.074 |
|---|---:|---:|---:|---:|
| 5/3 | 0 | .3112 | .3147 | .3163 |
| 1.67 | .00167676 | .3145 | .3180 | .3196 |
| 1.674 | .00359093 | .3183 | .3218 | .3234 |
| 1.678 | .00540190 | .3218 | .3253 | .3270 |
| 1.68 | .00626919 | .3236 | .3271 | .3287 |
| 1.70* | .01355004 | .3380 | .3415 | .3431 |
| 1.75* | .02056340 | .3518 | .3553 | .3569 |
| U | | .00178 | .00246 | .00275 |
| μ(c,h) | | .00177 | .00245 | .002738 |
| grid U_g | | .001775 | .002455 | .002745 |

All 21 comparisons W>U and U/1.0005>U_g>μ are exact rational comparisons. For example at L=1.678, β=.3218,h=.03, W>.00187664 rather than .00177; no b≤.31 condition. At L=K0, β=.3163, full V>.00280002. The strictly positive gap means every asymptotically saturated sequence with limsup b≤β and liminf K≥L is eventually in the genuine-statistic angular excess set (use compact limiting subsequences, not finite rounding).

By spectral02/angular03 genuine sparse divisor collision lemma (no F dependence), at fixed radius P, these W excesses above μ by any fixed positive margin occur at O_B(P^(2h)) heights |N|≤P^B. Precisely, Q=P^(.5+h) so Q²/P=P^(2h), and the primitive discrepancy after removal of singleton-denominator modes is positive by ordinary BV. For moving prime radii use bounded PNT grid with P≤P'≤1.0005P, retain terms except for lower-cut shell whose contribution is uniform o(1) by BT and Mertens, and ratio of label normalization tends to ≤1.0005. Then W(P)>U transfers to W(P')>U_g. It is unnecessary for the grid prime radius to preserve the saturation hypotheses or b/K band because count is unconditional for W. Sum dyads P≤T^.6 to get O_B(T^(1.2h)) distinct N≤T, assuming the fixed height exponent band. Counts are thus .06/.036 for h=.03, .10/.06 for h=.05, .148/.0888 for h=.074 (fixed/moving). No proof of emptiness; no effective P onset.

Independent sanity check: inherited six-defect Δ≥0 implies b≥[K−.5−z−M(u)−G_F(K,z)]/(K−u−z), M=2u−2(.5−u)log(.5/(.5−u)), G_F=∫(t−z)Γ_K(t)dt. At the five project lower edges this necessary b bound is respectively .30802549, .31132985, .31525184, .31912742, .32104806 rounded down. The new h=.03 upper edges exceed these minima, so do cover additional permitted broad strips (not a proof such rows occur). Outside the band the corresponding min at 1.75 is .38178>all abstract transport ceilings; no useful coverage claim there. This negative comparison is why we do not present the constant-G extension as closure across larger K. No budget from this independent check was used to strengthen W.

## 5. Audit and first remaining lock

Checker completed 364 exact Sturm checks, 2000 deterministic random rational enlarged-domain row falsification tests and 100 rational monotonic-H checks. Finite tests diagnose implementation and endpoints; the proof is (D),(2),(3) and the inherited signed-BV calculation. Nothing is certified by model agreement. Lean/lake unavailable; all algebra exact rational/symbolic Python, no claimed proof assistant verification.

The remaining pointwise lock is W_(.074,.03)≤.00178 uniformly (or genuine prime-specific exclusion of sparse exceptions) for the corresponding height-dependent broad region, or even the weaker W_(.074,.074)≤.00275 to cover broader b ceilings. Broad b beyond the frontier is still untouched; F, Ω, other bands, and effectivity remain separate. The proof neither revives the PD mixture nor upgrades averaged AP results to deterministic pointwise bounds. This is a quantitative transport extension, not a proof of Goldbach.
