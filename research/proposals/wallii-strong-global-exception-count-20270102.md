# Mur II — strong global exceptional-count reduction from prime-reciprocal truncation and nonlinear sparse collision

- PI Idriss Olivier Bado / harmonic transfer lane, 2027-01-02 13 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 778bec841c8a00008e13bce86cd096621d59171b.
- Status: paper derivation of a new uniform asymptotic exceptional-count exponent for the complete project BadFamily sector, conditional only on the previously derived analytic paper inputs explicitly listed and audited below (not formal certification). No pointwise exclusion, no Goldbach, M2/M3 or Ω closure. No effective P0, no paid calls/workflow change.
- Source dependencies: wallii-unweighted-reciprocal-terminal-20270102.md §§2–5, in particular elementary fallback (8), not Weil/stationary CRT; §6 low-power mass; wallii-global-internal-owner-overload-20270102.md §4 nonlinear sparse collision; wallii-shaik-transfer-integrated-terminal-20270101.md §1 for old complementary sector exponent and wallii-global-moving-badfamily-exception-20270101.md §12 near-square fallback. No H++, F, Hughes, EH, or probabilistic model.

## 1. Statement and novelty

For every zeta>0, distinct even N≤X admitting a prime P with P^(5/3)≤N≤P² and actual BadFamily(P,N) are at most

    O_zeta(X^(.55884+zeta)).                              (A)

In fact on 5/3≤K=log_P N≤1.79 obtain O(X^.55884) with finite (uncomputed) constants and no union over individual radii. Earlier entire-sector count exponent .5892, obtained with a different terminal cap, is improved. This does NOT count ordinary binary Goldbach exceptions; no known mechanism converts the bound to pointwise absence. No peeling loss: the derivation retains all rows, discards only terminal prime incidences, and handles repeated prime powers separately.

## 2. Extension of the elementary fallback terminal cap

Use earlier exact pair interval [N−P−1,N−3], ET (5)–(6), Vaughan reduction and elementary Type I/II estimates (7),(8) from the pinned reciprocal terminal source. Parameters
    a=5/3, b=179/100, delta=343/10000, sigma=999/10000,
    h=1001/10000, u=21/100.
For T=P^(1-delta), x≥T/2, N∈[P^a,P^b], every modulus d≤P^sigma, k≤P^h, endpoint n_j∼N, F=k n_j/(d x), Type II shorter B and longer M satisfy B≫x^u, M≫√x, MB∼x. Shift R∼min(B,x/F) grows as a power since 2(1−delta)−b−h=.0413>0 (choose small constant and integer floor). If F≥M, R∼x/F so (8) gives |S_II|≪P^ε[(kn_j/d)^.5 + x^(7/8)d^(1/4)]; if F<M, R∼B and the derivative correlation is dominated by sqrt(d/F), giving |S_II|≪P^ε[x^(1−u/2)+ x^(5/4)d^.5(kn_j)^(-1/4)]. This follows by direct substitution; no stationary CRT or lower cutoff on F' needed for ordinary second derivative bound. Type I (7) unchanged. Dyadic summation and partial summation of prime weights incur only P^ε. Exact upper exponents after summing squarefree d with 3^omega(d) and k with 1/k:
    ET: 1+sigma−h=.9998
    Type I first: sigma+(b+h)/2+(1−delta)(2u−1/2)=.967694
    Type I second: 2sigma+3/2−a/2=.866466667
    Type II case1 diagonal: (b+h+sigma)/2=.995
    Type II case1 correlation: 7/8+(5/4)sigma=.999875
    Type II case2 diagonal: 1−u/2+sigma=.9949
    Type II case2 correlation: 5/4−a/4+(3/2)sigma=.983183333
    prime powers: 1/2+sigma=.5999.
All strictly below 1, maximum .999875; choose collective epsilon <.0001. T²>N since 2(1−delta)=1.9314>b. All n_j∼N uniformly, q>T>d, and Selberg level z=P^(sigma/2)≪T. Thus the existing proof (same dimension-one g(d)=1/d, squarefree lcm≤P^sigma) gives uniformly
    H_T := #{(i,q): i odd prime≤P, T<q<P prime, q|N−i}
    H_T/m ≤ (2/sigma)(−log(1−delta))+o(1).
No need for the stronger prior stationary CRT argument, nor change to its proof. This is a new parameter certificate extending the elementary fallback from K≤1.68, delta≤.015 to K≤1.79, delta=.0343. Analytic derivation rests on the explicitly displayed prior paper estimates (7),(8), which are not Lean-certified. All constants eventual.

## 3. All-row weighted positive anomaly

Write m=π(P)−1, L=log P, t_q=log q/L, f_q(a)=#{odd prime i≤P:i=a mod q}, Q=P^(1−delta). On actual BF unique factorization gives all-row sum log(N−i)=(K+o(1))mL. Low-prime first powers q≤√P and **all repeated powers** have total logarithmic mass ≤(.5+o(1))mL, by ordinary BV, BT, Mertens and convergent repeated-power sums (prior §6, extend residual BT strip from √(P/2) to √P). Explicitly, q≤√P/L^C uses label-length maximal-reduced-residue π BV with log saving, multiplied by log q; q|N contributes at most log N (only label i=q). Remaining strip BT gives O(P log L/L). q^k≤√P, k≥2, charges O(P/L) by BT and convergent sum log q/phi(q^k); larger powers q^k>√P charge at most 1+P/q^k per power and tails of convergent sum, total o(P) because #powers with k≥2 up to N is O(√N log N). The same proof works at K≤1.79<2, since √N ≤P^.895. Nonreduced powers only i=q|N, costing O(L²). Hence high first-power mass ≥(K−.5−o(1))m. Remove just q>Q; weighted contribution ≤H_T, since q<P. Mertens gives Σ_(√P<q≤Q) t_q/q=.5−delta+o(1). Thus
    Σ_(√P<q≤Q) t_q[f_q(N mod q)−m/q]_+
      ≥ m[K−1+delta−(2/sigma)(−log(1−delta))−o(1)].
By elementary −log(1−d)≤d+d²/[2(1−d)] and worst K=5/3, the rational margin is 201148649/96473430000 > .00208. Consequently the positive anomaly is ≥.002m uniformly eventually. This necessary condition is distinct from internal overload constraints: no row removal, no BF implication in reverse.

## 4. Fixed and moving radius count

For I,P,m as above and prime q in (Q0,Q], Q0=√P, define e_q(a)=f_q(a)−m/q, E_q=Σ_a e_q(a)^2. If E is a set of e distinct heights in [1,P^1.79] on which F(P,N)=Σ_q t_q[e_q(N mod q)]_+≥ρm, put a_q(a)=#{N∈E:N=a mod q}. Because t_q≤1, Cauchy and counts of collisions give EXACTLY
    ρ²m²e² ≤ (Σ_q E_q) Σ_(q,a) a_q(a)^2
             ≤ (Σ_q E_q)[ eπ(Q)+3e(e−1)].
Distinct heights differ by less than P^1.79, so four distinct primes>√P cannot all divide that difference. Orthogonality and MV Thm 1 (1.4), with reduced fractions a/q separated modulo 1 by ≥1/(4D²) on dyads D<q≤2D, give
    Σ_q E_q ≤ 4m(Q+P/Q0)=(4+o(1))mQ
when Q0=√P (sum reverse dyads). Since Q/m=o(1), absorb the e² term; PNT yields e≤(4/[(1−delta)ρ²]+o(1))Q²/P. This is a nonlinear count, not signed mean-to-pointwise inference.

To preserve the .002 margin with moving radii, cover [Y,2Y] by O(1) grid intervals with ratios ≤1+.000025 and choose a prime P' at or just above each upper endpoint, within relative factor 1+.000025 eventually by ordinary PNT. For every P in its interval P≤P'≤1.0001P, m'/m≤1.0002, L'/L≤1.0001. Take fixed labels I' to P' and fixed cutoffs Q0'=√(P'/1.0001), Q'=P'^(1−delta); any original q belongs to this band. We have f'_q≥f_q, and
    [f'_q−m'/q]_+ ≥ [f_q−m/q]_+ − (m'−m)/q.
Loss summed over original q with t_q≤1 is ≤(m'−m)Σ_(√P<q≤Q) 1/q ≤.0002m eventually (reciprocal-prime sum tends to log(2(1−delta))<1). Multiply by L/L' for normalized weights; thus F'(N)≥.0017m' on every original bad height. Again N≤P'^1.79, four distinct primes>Q0' have product>P'^1.79 eventually, and dyadic variance bound unchanged. Therefore one finite grid covers moving prime radii and gives O(Y^(1−2delta)) anomalous heights (not O(Y) union). Summing over dyadic Y≤X^(3/5) proves O(X^.55884) in the new band, since (1−2delta)*3/5=13971/25000=.55884.

## 5. Complementary bands and strongest optional assembly

Prior integrated-terminal bound applies on 1.79≤K≤1.8, with exponent f(k)=(1−(81/500)(2−k)^2)/k at fixed k, up to arbitrarily small loss by compact partition. It is decreasing there: f(k)=(1−4c)/k+4c−ck, c=.162, so f' = −(1−4c)/k²−c<0. Max f(179/100)=4964279/8950000=.554668... . For K≥1.8 use prior near-square all-moving-prime fallback O(X^(5/9)log² X) (no terminal cap). This proves (A) over the entire sector, even including endpoint P².

Optional assembly if independent stationary-cap extension sigma=.116 to delta=.04 on K≤1.68 is accepted: its balanced-band exponent is .552, because 2/3+.04−(2/.116)(.04+.04²/[2(1−.04)])=23/8700>.0026. On 1.68≤K≤1.79 the SAME elementary fallback above allows delta=.035 (Type I first only increases by .000056, all exponents still <1; larger a further decreases two exponents), with minimum excess 20467/12853800>.00159. Use threshold .0014 at original P and .0011 on the same moving grid; the Cauchy absorption and exponent are unchanged. This band's contribution exponent (1−.07)/1.68=31/56=.5535714.... For 1.79≤K≤1.83 choose sigma=.08, h=.0801, u=.18, delta=.03, a=1.79,b=1.83; exponents from §2 strictly <1 (max .9999, shift exponent .0299>0), with excess 1133/19400>.0584 and count exponent .94/1.79=.52514. For K≥1.83 use previous fixed-modulus near-square fallback, now O(X^(100/183)log² X). Together these give whole-sector O(X^(31/56+zeta)), beating .55884. Only this optional last assembly needs independent sigma=.116 extension; theorem (A) does not. No claim of pointwise exclusion for either result.

## Bibliographic and formal audit
- Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), 119–134, Thm1 (1.4) p.119 and proof §2, p.122, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf. Reopened primary statement: arbitrary coefficients of consecutive integer support and reduced distinct frequencies with circular separation; Thm2 p.121 gives BT for coprime residue and length larger than modulus.
- Vaughan, The Bombieri–Vinogradov theorem, primary notes pp.1–3, theorem p.3, https://personal.science.psu.edu/rcv4/Bombieri.pdf. Max coprime residue, sup prefix psi errors, label-length P and level √P/log^C P, standard partial summation to pi. No large-residue prime equidistribution.
- Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Cambridge, Thms2.1–2.2 pp.7–8, source verified by cycle11; only ordinary second derivative bound and finite periodic Fourier Parseval needed in §2. Ordinary PNT and reciprocal prime asymptotics by partial summation. No dependence on the two-variable mobile-target Hughes claim.
- Exact rational script validates exponents, margins and sector count; 180 actual-prime sparse sets and 16520 pair differences all passed finite diagnostics, not certification of asymptotics. No local Lean executable; existing finite collision inequalities and scalar layercake modules can be reused, no new analytic axioms. Remaining lock: exclude individually the nonempty sparse height set, or convert first failure to enough distinct anomalies. No Goldbach or Ω closure.

### Optional sharper sector matching (.552)
If the independent stationary proof is audited for delta=.04, its same exponent table permits upper K=b=1.6842 (8421/5000), as a tiny further extension: with unchanged sigma=.116,h=.1162,u=.236,theta=.72, the nine exponents in prior §4 become
    .9998, .98932, .898666..., .99996, .99912, .998, .978333..., .895, .616.
The maximum .99996 is strict; choose all collected P^epsilon losses <.00002 rather than the former .0001. Auxiliary conditions hold: a−sigma−1.5>0, 2(1−delta)−b−h=.1196>0, T²>N. This extends §5 first band without changing its minimum excess. Then use fallback sigma=.0999,h=.1001,u=.21, delta=.03525 on 1.6842≤K≤1.79: rational excess 21891283/25700940000>.00085, use original threshold .0008 and grid threshold .0005. Its exponent .9295/1.6842=9295/16842<.552. Combining with §5 high bands gives optional O(X^(.552+zeta)) full-sector count. This sharpened matching is explicitly dependent on the stationary Fourier/CRT proof being accepted; independent fallback (A) remains unaffected.
