# Mur II — a quadratic relation between low pairs, exact high doubles and triple cofactors

- **Author (lane):** ChatGPT, polymath and combinatorics, PI Idriss Olivier Bado
- **Date:** 2027-01-01 UTC
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`
- **Task ID:** issue #1 / PR #121 / continuation of #10, #11 and [7790153718](https://github.com/paulbado/Goldbachproof/issues/1#issuecomment-7790153718).
- **Status:** proved necessary inequalities and sparse alternative under the inputs below. No proof of deterministic exclusion, F, Ω, Mur II or Goldbach.
- **Assumptions:** ordinary maximal-residue Bombieri–Vinogradov, weighted Mertens and PNT, Montgomery–Vaughan (1973) Theorems 1–2, Iwaniec (1982) Theorems 5–6. Rows marked S additionally use the inherited switched cofactor upper measure on [0,.072]. All estimates asymptotic, without an effective onset. No H++, F, prime independence, conditional medium first moment, AP2 or AP3.
- **Dependencies:** low-square calculation in arith24 §2 (`d4c229ede84b18bdc65b4dd8749ada171ba3ac68`), sparse-set collision in spectral02 §§1–5 (`4c717f1cfbeb180390353e7437b4c91e1af2745c`), switched version only uses wallii-full-high-bathtub §A (`684e5e00edcd5842667636b36d8ff0427ee56bad`, `37d1b130aa6e6f94457ca700e03f39eeddb01f36`). Numerical companion `poly-m23.py` uses Python standard-library rational arithmetic only.

## Statement

Let P tend to infinity through primes, N even, K=log_P N in [5/3,Kmax], Kmax at most 1.68. Take uniform empirical means over the m=π(P)−1 odd primes ℓ≤P. Put n=N−ℓ. High primes are the distinct prime divisors q of n with √P<q≤P, with exponents t=log_P q. Let j count them, s be the sum of their exponents, w=log_P(n/product of high primes), and D=K−.5−E s. Repeated high powers stay in the cofactor. Define

    X = E Σ_{p<r≤√P, pr>√P, pr|n} (log_P p)(log_P r),
    Hκ = Pr(j=2, s>K−.5+κ),      T3 = E[w 1_{j=3}].

The sum in X is over primes. This is the full crossing triangle, i.e. W with both low cutoffs equal to .5. Its reciprocal baseline is 1/16. It differs from the small-first-factor W of arith07, whose formula ch−h²/2 requires c≤.25. For M_i=Σ_ℓ binom(j,i) one has j≤3, b=(M₂−2M₃)/m and Pr(j=2)=(M₂−3M₃)/m. More precisely, writing M₂(≤p₀) for the number of high pairs with exponent sum ≤p₀=K−.5+κ, every high pair inside a triple lies below p₀. Thus

    Hκ = [M₂−M₂(≤p₀)]/m
       = (M₂−3M₃)/m − Pr(j=2, s≤p₀).

This counts unordered pairs once. For each choice in the table below, uniformly at genuine heights in its band,

    2X + τ T3 ≤ 2T + μ Hκ + (2K−1) D + o(1).                 (1)

Here τ=5 in rows N, which use no cofactor cap. In rows S use τ=0 and the switched cap. The indicated Hκ lower bound follows for all sufficiently large P whenever D≤.0001 and X≥x. It also holds with D≤.0001+o(1). In particular we do not assume saturation to derive (1).

|case|Kmax|κ|a|μ|T|x|Hκ >|B|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|N|1.67|.045|.635|1.1189|.04753|.04825|.001|.762|
|N|1.67|.070|.662|1.1189|.06082|.0616|.001|.942|
|N|1.68|.060|.659|1.1424|.06111|.0619|.001|.953|
|S|1.67|.050|.656|.994|.03498|.0357|.001|.673|
|S|1.67|.060|.668|1.003|.04182|.0425|.001|.718|
|S|1.67|.070|.680|1.015|.04967|.0504|.001|.781|
|S|1.67|.080|.692|1.031|.05865|.0600|.0023|.901|
|S|1.67|.083|.698|1.035|.06175|.0621|.0004|.962|
|S|1.68|.060|.676|1.033|.04704|.0480|.0016|.760|
|S|1.68|.075|.694|1.055|.06037|.0611|.001|.927|

For each row X<x occurs at O(P^(2B−1)) heights for fixed P and O(Y^(.6(2B−1))) distinct heights ≤Y allowing any eligible prime radius. These counts for X itself need no cofactor cap. The alternatives need no narrow-b hypothesis.

## Proof or derivation

### The low square, with the logarithmic deficit retained

Let L be the sum of distinct low prime exponents ≤.5 dividing n. Ordinary BV and weighted Mertens give E L=.5+o(1). The diagonal in E L² contributes ∫₀^.5 t dt=1/8. Unordered pairs with pr≤√P contribute half the area of the triangle t+u≤.5, hence 1/16 before doubling. This gives E L²=.25+2X+o(1). For precision, use BV through P^(.5−ε) with each modulus represented once and coefficients bounded. The intervening ε-strip contributes O(ε)+o(1) by ordinary BT and product Mertens. Then take ε down to zero. The reciprocal diagonal removed in the product has weight o(1). Removing ℓ|N affects O(log N) labels of bounded total row weight each. The corresponding reciprocal mass of p|N is o(1) by splitting at log²P and using Σ_{p|N} log p≤log N above it.

Since w≥L≥0, s+w=K+o(1) uniformly, and E w=.5+D+o(1), we have D≥−o(1). For f(s)=s(s−1),

    E f(s) = f(K) − (2K−1) E w + E w² + o(1)
           ≥ f(K−.5) + 2X − (2K−1)D + o(1).                 (2)

The error is uniform even far from saturation. At saturation E(w−L)=o(1), so equality holds asymptotically. The roots 0 and 1 ensure that zero and singleton rows have nonpositive cost.

### A single angular upper bound

Let A_a=Σ_high (a−t)_+. Then E A_a≤U(a)+o(1), with

    U(a) = ∫_.5^a (a−t) C(t) dt/t,
    C(t) = 8/(6−7t) up to .6666, then 2/(1−t).

Indeed apply Iwaniec in the fixed compact interior [.5,.6666] and MV above it to the residue N mod q, after omitting q|N as above. The division by t converts reciprocal prime density. The finitely many boundary strips are controlled by BT. The cap consumes all high incidences just once.

Partition [5/3,Kmax] into 200 equal cells [l,h]. Put p=h−.5+κ, β=f(p)/(2a−p). We have 1<p<2a and h<3a. In N rows only increase β to max(β,f(h)/(3a−h)). For j=2 outside Hκ, s≤p, so f(s)≤β(2a−p)≤β A_a. Inside Hκ we may charge μ=f(Kmax) in case N. For j=3, A_a≥3a−s, s≤h−w, and

    f(s)−β A_a ≤ f(h)−β(3a−h)−(2h−1+β−w)w.

In case N the first difference is nonpositive and w≤h−1.5, so the coefficient of w is at least h+.5+β≥5 in all cells. This proves the N upper bound E f(s)≤β U(a)+μ Hκ−5T3+o(1). In particular replacing M₂ by b while dropping the cost of the full triple cofactor would lose actual information here.

For S put

    G(v) = max(0, f(h−v)−μ, f(h−v)−β(3a−h+v)).

For j=2 inside Hκ use f(s)≤μ+G(w). For j=3 use f(s)≤β A_a+G(w). These cases are disjoint and the same G majorizes both residuals. All multi rows have 0≤w≤h−1. On this interval G is convex and nonincreasing. We check G(.072)=0 in every cell. The complete-product switched upper measure on multi rows for 0≤v≤.072 is 2dv/(.5−v), so

    E f(s) ≤ β U(a)+μ Hκ+R+o(1),
    R=∫₀^.072 G(v) 2dv/(.5−v).

This use of the switched estimate involves one canonical quotient per label, including on triples. The inherited proof applies a Selberg upper square to the rough quotient for each cofactor v_int with log_P v_int≤.072. The expanded moduli stay below √P/log^A P at sieve radius floor((√P/(v_int log^A P))^.5). The harmonic normalization and BV error are those of the two cited switched notes. The N version is independent of this input.

### Exact certificate

Combine with (2), taking R=0 in N. It suffices to verify

    [β U(a)+R−f(l−.5)]/2 < T.

On [u,v] with C(t)=c/(A−Bt), the contribution to U(a) is

    c[(a/A)log(v/u) − (1/B−a/A)log((A−Bu)/(A−Bv))].

Both arguments are ≥1. Use 20 terms of the atanh expansion with y=(x−1)/(x+1) and tail ≤2y^41/[41(1−y²)]. For R use 32 equal subintervals [u,v]. Convexity bounds G by its chord and the density by its right endpoint, giving contribution ≤(v−u)(G(u)+G(v))/(.5−v). Finally compare [2(x−T)−.0001(2Kmax−1)]/μ with the claimed fraction. The checker verifies 2,000 rational height cells and 4,000 synthetic rational row tests. The latter are diagnostics. In the .080 case, the largest certified cell bound rounds to .058642512644 and the displayed constants give Hκ≥.002466/1.031+o(1)>.0023 eventually.

### Sparse deficit alternative

The truncated X using pr≤P^B has reciprocal limit 1/16−(1−B)²/4. This exceeds 1.0005 x in every table row. By positivity X≤x forces a fixed negative discrepancy in this truncation. Spectral02 applies to either sign. Briefly, after removing the single-prime Fourier modes by BV and BT, the primitive Fourier energy with weights t_p t_r/(pr) is O(P^B/m) by the dyadic primal large sieve. For e exceptional heights the second Cauchy factor after orthogonality is O(eP^B/log P+e²), since each nonzero polynomially bounded height difference Δ costs at most (log_P|Δ|)²/2 in weighted prime-pair divisors. Thus e²≪(P^B/m)(eP^B/log P+e²), giving e≪P^(2B−1) because B<1. For moving P take fixed prime grid points P'≤P≤1.0005P' in each dyad. Nonnegative weights transfer the full deficit to X(P')≤1.0005 x+o(1), since the only extra terms use √P'<pr≤√P and have uniform o(1) mass by BT and weighted Mertens. The grid does not require the Hκ or D hypotheses at P'. Sum dyads to Y^.6. This proves the stated bounds.

### Sources and reproducibility

- R. C. Vaughan, [The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), Thm 1 and (1)–(4), maximal reduced classes. Weighted Mertens follows by partial summation from PNT.
- Montgomery–Vaughan, [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Mathematika 20 (1973), Thms 1 (1.4) and 2 (1.10), for dispersion and BT respectively.
- H. Iwaniec, [On the Brun–Titchmarsh theorem](https://doi.org/10.2969/jmsj/03410095), J. Math. Soc. Japan 34 (1982), 95–123, Thms 5–6 (3.2)–(3.3), via the compact-range argument in angular03 §2. [Xi–Zheng I, Table 1](https://arxiv.org/html/2404.01003v4) explicitly records the coefficient 8/(6−7t) and its source. No use of the overlapping prime branches in their Theorem 1.2.
- Mathlib [Nat.choose and Finset.card_powersetCard](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Data/Nat/Choose/Basic.html) provide the finite factorial-counting interface. The identities for j≤3 reduce to four natural-number cases. Lean and lake are unavailable here, so no machine verification is claimed. Run `python3 poly-m23.py` in ordinary assertion-enabled mode.

## First unsupported estimate / gaps

Nothing here rules out a particular X-deficit height or bounds Hκ above by the required tiny fractions. A proof using this alternative needs incompatible extra arithmetic information at actual heights. The role of X is opposite to that of the first-factor excess in arith07. One must not substitute the baseline for X on a single height.

## Quantitative gain (or quantified obstruction)

The prior Xi–Zheng shared frontier established κ=.044 for all saturating heights on [5/3,1.67] with its inputs. We reach .070 without a switched cap and .083 with it outside the stated sparse sets, and retain the defect D on all heights. These implications are conditional on the explicit X thresholds and do not supersede the prior all-height theorem. For example with the switched cap, κ=.050 forces Hκ>.001 unless D>.0001 or X<.0357. The last set has fixed and moving counts O(P^.346) and O(Y^.2076). At κ=.080 the corresponding exponents are .802 and .4812. The derivation uses neither the older corrected pair-average multiplier in #11 nor the arith07 b ceilings.

## Next action

Test the simultaneous threshold Hκ≤h and X≥x at genuine logarithmically deficient heights, keeping the two sectors in one argument. If a separate estimate of triple cofactor mass is available, retain 5T3 in the N rows before weakening any X threshold. No paid calls, workflow changes, or edits to main.
