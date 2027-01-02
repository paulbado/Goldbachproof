# Mur II — log-weight corrected terminal cut; .549552 exceptional exponent and .16975 internal wedge necessity

- PI Idriss Olivier Bado; harmonic/transfer lane; cycle 14, 2027-01-02.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, PR121 88caf3ec12a3368830a7a05f2228fd4f91d2204a.
- Status: deterministic new paper deductions from pinned prior analytic paper estimates (stationary CRT reciprocal terminal sieve; NOT Lean-certified). No effective P0, no individual BadFamily exclusion, no Goldbach/M2/M3/Omega closure. No paid calls or reruns. The wedge necessity is on ONE hypothetical actual BadFamily and is a stricter requirement, not a generic wedge sparsity assertion.
- Dependencies: wallii-band-assembly-055092-20270102.md §§1–2 (previous parameters, fixed and moving sparse collision transfer), wallii-unweighted-reciprocal-terminal-20270102.md §§2–6 (uniform fixed-parameter terminal cap and nine exponent formulas; also low-power bound), wallii-integrated-terminal-core-20270102.md §1 (near-full internal peeling and old density/wedge necessity), wallii-strong-global-exception-count-20270102.md §§3–4 (exact variance/collision). All reopened at source SHA.
- Primary source: Montgomery and Vaughan, The large sieve, Mathematika 20 (1973), 119–134, theorem 1 (1.4), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (reopened primary PDF), reduced fractions a/q separated by ≥1/(4D²) on dyad D<q≤2D; additive orthogonality gives variance bound in prior notes. No uniform mobile shift claim from Hughes, no EH; the prior stationary CRT proof is a dependency, not re-certified here.

## 1. Exact weighted correction (new vs cycle 13)

Let m=pi(P)-1, t_q=log(q)/log(P), I the odd prime labels ≤P, and H(u)=#{(i,q): i∈I, prime q<P, q|N−i, t_q>1−u}. For each fixed u∈(0,D], previous sieve with fixed a,b,sigma,h,vartheta,U exponent gives uniform H(u)/m ≤ −(2/sigma)log(1−u)+o(1) on N∈[P^a,P^b]. Here D is the maximum terminal width; the previous proof's exponent hypotheses at D dominate those at smaller u. At u=0 H=0 exactly.

Define M(D)=Σ_(terminal incidences, t_q>1−D) t_q. Each incidence contributes precisely (1−D) plus the length D−(1−t_q) of the interval of u∈[0,D] on which it is terminal. Thus exact finite identity

    M(D)=(1−D)H(D)+∫_0^D H(u)du.

For a fixed integer J, monotonicity bounds the integral by (D/J)Σ_(j=1)^J H(jD/J). The maximum of finitely many uniform o(1)'s is still o(1). Take limsup as P→∞, then J→∞, only at fixed parameters, to deduce

    M(D)/m ≤ (2/sigma)[(1−D)(−log(1−D)) + ∫_0^D −log(1−u)du]+o(1)
           = 2D/sigma+o(1).

No uniform asymptotic in a continuum of moving cutoffs used. This replaces cycle13's M(D)≤H(D)≤−2log(1−D)m/sigma+o(m). The difference is strictly positive for D>0. It is also obtainable by partial summation directly on the unweighted terminal sieve. It should not be confused with the earlier integrated deficit bound for singleton high-factor rows, which used only a width .015.

On actual BF the all-row first high-prime mass t_q≥1/2 sums to ≥(K−.5−o(1))m by the low-power estimate. For Q=P^(1−D), remaining weighted positive anomaly is

    F(P,N)= Σ_(sqrt(P)<q≤Q) t_q(f_q(N mod q)−m/q)_+
          ≥ (K−1+D−2D/sigma−o(1))m.

Here f_q(a)=#{i∈I:i≡a mod q}; Mertens gives reciprocal weight .5−D+o(1). Strict endpoints preserve the identity. Power repetitions excluded from high first-prime mass exactly as before. Use a margin >.0015 in all new bands.

## 2. Exact parameter certificate

Replace the first TWO bands of cycle13 with THREE bands. Column u is previous Vaughan split exponent (not terminal width variable in §1).

|a|b|sigma|h|u|theta|D|anomaly margin lower|count exponent|
|---|---|---|---|---|---|---|---|---|
|5/3|1.6673|.1189|.11895|.238|.796|.04204|.00155780207|.549552|
|1.6673|1.67|.1184|.1185|.237|.782|.04189|.00158864864|.54952318119|
|1.67|1.68|.117|.1171|.236|.731|.0415|.00209829059|.54910179641|

Exact fractions verify all nine exponent inequalities of the prior stationary proof, with maximum .9999639 in first band and .9999 in other two. Also 2(1−D)−b−h>0; a−sigma−3/2>0; h>sigma>0; 0<u<1/4, 0<theta<1; T²>N. All margins are fixed, taking cumulative P^epsilon with epsilon<.00002. Other bands [1.68,1.70], [1.70,1.74], [1.74,1.78], elementary [1.78,1.83], near-square [1.83,2] unchanged. Their exponents (respectively .54761905, .54235295, .53045978, .52808989, and 100/183 with log² factor) are strictly below .549552. This uses exactly the existing terminal proof, not a new range extrapolation without checking its constraints.

For completeness sparse nonlinear count: for e distinct heights E at fixed P and each q in (sqrt(P),Q], a_q(a)=#{N∈E:N≡a mod q}, E_q=Σ_a(f_q(a)−m/q)^2.

    (rho m e)^2 ≤ (Σ_q E_q) (e pi(Q) + 3e(e−1)),
    Σ_q E_q ≤ 4m(Q+sqrt(P))=(4+o(1))mQ.

The second bound follows from dyadic additive LS and complete residue Parseval; the first Cauchy and q>sqrt(P) implies at most 3 distinct such q divide any nonzero difference ≤P^b. Absorb e² term since Q/m=o(1), then e=O(Q²/P). Moving-radii grid of ratio 1+.0001 using upper prime P' as cycle13; on enlarged label set lose ≤(m'−m)Σ 1/q ≤.0002m, and normalize log(P') by 1+o(1). Moduli old range are within enlarged fixed (sqrt(P'/1.0001),P'^(1−D)] after choosing grid appropriately; retain rho=.001. Pairwise collision bound still ≤3 for sufficiently large P' since b<2. Finite grid per dyadic P range, N≤X implies P≤X^(1/a), summation yields O(X^((1−2D)/a)).

Hence the full BadFamily sector count is O(X^.549552), improving .55092, with the same analytically conditional-in-project status as that result. It is NOT binary-Goldbach exception count. If the prior stationary estimate fails audit, retain previous elementary fallback without importing the above sigma.

## 3. Pointwise stronger internally robust cohort bound

In the compact [5/3,1.68] sector let C be the prior near-full internally peeled core (all actual powers ≤P/log^5 P, each has ≥floor(log³ P) other internal owners). Let S⊂C be rows with fewer than two distinct high primes q>sqrt P; H=C∖S. For i∈S put t_i=0 if no high prime, otherwise t_i=t_q of its single high prime. Because there are no repeated high powers in C, its log-low-part divided by logP is exactly log_P(N−i)−t_i≥K−1+min(D,1−t_i)−o(1). Exact integral representation min(D,1−t_i)=D−∫_0^D 1_{t_i>1−u} du. All counted singleton rows inject into terminal incidence set, so summing and using total low mass ≤(.5+o(1))m gives

    (.5+o(1))m ≥ (K−1+D)|S|−(2/sigma)m J(D)−o(m),
    J(D)=∫_0^D −log(1−u)du = D+(1−D)log(1−D).

The same fixed J partition argument justifies uniform bound; no uniform continuum claim. Since −log(1−u)≤u+u²/(2(1−D)), obtain rational certificate

    |H|/m ≥ A−o(1),
    A=1−[1/2+(2/sigma)(D²/2+D³/(6(1−D)))]/(a−1+D).

In the three compact bands the exact rational A bounds are .27320888534, .27376767180, .27627191882, respectively. Thus uniformly on a SINGLE actual BF in compact sector, more than .27320m rows of C have ≥2 distinct high prime factors. Compare .2635923 in cycle12.

Select one ordered pair q_i<r_i of distinct high prime factors per i∈H. Set n_q=#internal owners of q, c_q=n_q−1, x_i=q_i c_(q_i)/m, y_i=r_i c_(r_i)/m. Then c_q≥floor(log³P). Each pair of prime owners shares only center i because q_i r_i>P while labels have nonzero absolute differences <P. No cross-center collision assumption. Counting actual incidences and n_q/(n_q−1)=1+o(1) yields

    Σ_(i∈H)(1/x_i+1/y_i) ≤ (log2+o(1))m.

Use (1/x+1/y)√(xy)≥2, and Hölder Σ z_i^(2/3) z_i^(−2/3)=|H| in the equivalent form (Σ z_i)^2(Σ z_i^(−2))≥|H|³ with z_i=1/x_i+1/y_i, to obtain Σ xy ≥4|H|³ / [(log2+o(1))m]². With log2<.6932, exact rational checks give

    Σ_(i∈H) x_i y_i > .16975 m

eventually and uniformly, compared to .1524m previously. (Normalization using m rather than P/logP gives same eventual inequalities.) This is a pointwise **necessity under actual BadFamily**; ordinary heights can have abundant wedges and no generic upper estimate is inferred. It does not yet connect marked composite moduli to a forbidden pointwise inequality.

## First remaining lock

From cycle13 marked overload: genuine large composite moduli D=q d_i with unique high prime q and d_i> P^.002 dividing actual low parts, not abstract row packets. The sparse fixed-label anomaly reduction only excludes all but O(X^.549552) heights; even one such height remains unconstrained by the LS self-collision diagonal (if e=1, right side ≍m Q pi(Q), while anomaly² ≍m², and Q²/P grows). This persistent diagonal obstruction is not resolved by improving the terminal constant, or by merely adding generic wedge counts. Need a pointwise estimate involving the shared actual smooth core and marked full-rank incidence structure, or an additional arithmetic contradiction within a single exceptional height. No effectivity, Lean runtime absent locally; checks are exact rational parameter checks, not proof of analytic inputs.
