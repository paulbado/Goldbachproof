# Mur II. Group the sieve divisors before sampling a sparse rank

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, uniformity in the rank modulus and residue
- **Status:** proposed proof for audit, asymptotic, no exclusion of a single exceptional height.
- **Assumptions:** as in the sparse-rank note in [#85](https://github.com/paulbado/Goldbachproof/pull/85), including Akbary–Hambrook [Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730) through the square-root range.
- **Dependencies:** [sparse-rank](chatgpt-2026-12-23-sparse-rank.md) §§1–4, initially ef652fb209d67680a944c8cad0ebcb28c47c835c. With the negative sign in the definition of A, the Fourier product in §2 uses A(r/q), as corrected in the accompanying revision. Absolute estimates are unchanged. We replace its per-divisor bound (3) by an aggregate estimate.

## Statement

The bound of #85 continues to hold for every integer D>=c P^(2/3), c>0 fixed. More explicitly, for every sufficiently large prime P depending only on c and for every j modulo such a D, there are fewer than P^.658 even N in [P^(5/3),P^2.10] congruent to j modulo D for which

    V(N) = #{odd primes l<=P with some prime q>P dividing N-l} <= .0002 P/log P.

At D comparable to P^(2/3) each parity-compatible class in the critical block contains order P terms, so the exceptional fraction is O(P^(-.342)). No primality or squarefreeness of D is needed.

## Proof or derivation

Let L=log P, h=.329 and beta=2/3. Use the dyad X=P^K, arbitrary M>=P^(2h)/L² selected heights, step D after parity adjustment, degree T=ceil(X/D), transform F, and discrepancy R_d of #85. We have X<=DT<=2X. The small-prime estimate and the first-power cutoff theta=.5+h-s of #85 §2 still apply for 0<s<.001. Indeed T<<P^(2.10-beta), where 2.10-beta<1+2h. Thus for sqrt P<=Q<=P^theta the error is bounded by

    O( L sqrt(m (T+Q²)/M) ) = o(P/L)

with a power saving, where m counts the odd prime labels.

### 1. Simultaneous counting for many d

On each remaining prime dyad Q<q<=min(2Q,P), omitting q|D, and for 1<=Z<=sqrt P we claim

    sum_(d<=Z) |R_d|
      << P^o(1) [ Z + ( Z + sqrt(Z Q/D) ) sqrt((X+Q²)/M) ].        (1)

The term Z includes all zero frequencies. For the rest group d in [U,2U) and the signed least residues k of dr modulo q in B<=|k|<2B. Use dyadic U,B, always clipping at the actual limits. Each sample is x=r/q, 1<=r<q, with coefficient of absolute value O(L/B) multiplying F(Dx).

If D B>=U Q then d<=2D B/Q. The multiplicity estimate (5) of #85 for each d gives O((D B/Q)(1+Q²/(DT))) samples per arc of length 1/T for Dx modulo one. Cauchy, the O(Q B) count per d and the sampling inequality #85 (1) give cost O(L U sqrt((X+Q²)/M)) over these d.

Suppose now D B<U Q. Write

    d r = a q + k,   0<=a<=d,    u=gcd(a,d)=gcd(k,d),
    d'=d/u,    a'=a/u,    g=gcd(d',D).

Fix u,g, retaining all eligible d at once. The number of samples is at most

    O(U Q B/(u² g)),                                                 (2)

since ug divides d, u divides k, and q,d,k determine r. For an arc of length 1/T containing Dx modulo one, the center D a'/d' modulo one must be in its enlargement by 2D B/(U Q) on each side. The reduced denominator of that center is exactly d'/g, at most 2U/(ug). Distinct centers are thus separated on the circle by at least (ug/(2U))². There are at most

    O(1 + (U/(ug))² (1/T + D B/(U Q)))

centers. For each center the reduced denominator determines d' since g is fixed. The numerator determines a' modulo d'/g by invertibility of D/g, leaving at most 2g possibilities in [0,d']. This also covers a=0,d.

For fixed d,a the real value Dx is within 2D B/(U Q)<2 of D a/d. At most six integer translates of the test arc meet that interval. Each translate cuts out an interval of length 1/(DT) in x. By the original spacing 1/(4Q²) there are O(1+Q²/(DT)) samples there, since for fixed d each fraction determines k. Since U Q<=P^(3/2)<=DT B, the term 1/T can be absorbed by D B/(U Q). Thus the arc multiplicity is bounded by

    O( ( g + U D B/(u² g Q) ) (1+Q²/(DT)) ).                        (3)

Apply Cauchy to all samples in this group, even with separate signs for the different d. The sampling bound #85 (1) costs the multiplicity (3) times T/M for the sum of squares. Combining with (2) and L/B gives an upper bound

    O( L sqrt((X+Q²)/M) ( sqrt(U Q/(D B))/u + U/(u² g) ) ).

In particular the potential loss g from non-injective multiplication has cancelled in the first term. Sum over u<=2U using the harmonic sum and over g|D using the divisor bound, valid since D<=2X. The O(L²) dyadic groups prove (1). This proof only requires the 1/B bound for the geometric sum.

### 2. The cost of smaller steps

Put t=log Q/L, f(t,K)=1+h-max(t,K/2). Choose Z=P^lambda with

    lambda = min(f, 2f+beta-t) - s.

Since theta<=t<=1 and K<=2.10, lambda<=.5 and lambda>=.224-s. The two terms involving the square root of (X+Q²)/M in (1) have exponents at most 1-s and 1-s/2 respectively, up to o(1). This suffices for the same Selberg square and the higher-power argument of #85 §4. The endpoint strip there still costs O(tau) since lambda stays bounded away from zero. The limiting upper coefficient as s decreases to zero is, with a=.5+h,

    C(K) = a + integral_(a to 1) 2 dt / min(f,2f+beta-t).             (4)

For fixed t the denominator is positive and concave in K, so C is convex. At K=5/3 set v=(1+h+beta)/2=5987/6000, F0=1+h-K/2. The successive intervals have endpoints a,K/2,v,1 and integration gives

    C = a + 2(K/2-a)/F0 + 2 log(F0/(1+h-v))
          + (2/3) log((1+h-v)/(2h+beta-1)).

At K=2.10 set F0=1+h-K/2 and v=F0+beta=2837/3000. The switch is at v and

    C = a + 2(v-a)/F0 + 2 log(F0/(2F0+beta-1)).

The companion bounds K-C below by .00040285 and .00149188 respectively using rational upper bounds for logarithms. It is important to use the actual dyad cost (K+o(1))L per witness, since the bound 2.10 L at the lower endpoint would lose the margin. By concavity throughout this band,

    K-C(K)-K/5000 > .000069.

The total row log mass is (K+o(1))P. Thus V<=P/(5000 L) throughout the selected set would contradict (4). Summing the resulting <P^.658/L² exceptions per dyad over O(L) dyads proves the assertion.

## First unsupported estimate / gaps

An arbitrary single height need not provide a large set M. At the top of the critical block's modulus range, even the improved first term Z in (1) incurs a factor comparable to P/sqrt(M). No conclusion that all heights work, and no explicit P0.

## Quantitative gain (or quantified obstruction)

The same absolute exception exponent now applies down to step exponent 2/3 instead of 1. Splitting a step P^(2/3) into classes of step comparable to P would lose P^(1/3) in the count. The new estimate depends on the reduced centers, not on such a splitting.

## Next action

Audit (2) and (3) jointly, in particular the gcd multiplicity and the transition at v. The companion tests 28,370 samples in the small-B case, including 2,472 with both u,g>1, 20,672 occupied bins, 532 groups and 1,035 prime-label Fourier identities. These tests and the scalar Lean checks in #85 do not formalize (1).
