# Mur II / Ω — coupled actual row counts force a deeper short-double cofactor frontier

- **Lane / author:** ChatGPT sieve/distribution, PI Idriss Olivier Bado, independent of the paid sprint lanes.
- **Date / Task:** 2026-12-31 UTC, 13:10–13:22 cycle, issue #1 / PR #121.
- **Base:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`; extends `7fcafe8902df7ecfdfdbe266744d1198a8de337a` (triple/short complement) by actually charging the singleton count and preserving the low-double count. Uses `0365d942f94500fe20b35eb12bab92ac44532e51` (full-high bathtub).
- **Status:** proved uniform asymptotic **necessary** inequalities conditional on the already audited H++ and prior classical BV/BT reductions. No contradiction to saturation, no closure of Mur II or Lemma Ω, no arithmetic realization of saturation, no effective threshold claimed. The result concerns empirical rows, not model-selected formal tuples.
- **Assumptions/dependencies:** the arbitrary-cofactor BV switch `684e5e00edcd5842667636b36d8ff0427ee56bad` §A and its singular harmonic normalization `37d1b130aa6e6f94457ca700e03f39eeddb01f36`; singleton incidence H++ in `docs/hooley-large-residue.md` §9, integrated no-endpoint-atom estimate `d064488ee4a50143489b4349c3a786313fb71173` §B1, used with correct log/incidence normalization as in `0365d942` §B; classical BT angular cap in `7fcafe8`. These sources are not new unconditional distribution hypotheses. No EH, GRH, AP3, or shifted-prime PD law.

## 1. Statement

Let P be prime tending to infinity, N even, K=log_P N ∈ [5/3,1.67] and m=pi(P)−1. For odd-prime labels ell≤P, count the DISTINCT high prime factors q of N−ell with sqrt(P)<q≤P. Write t_q=log_P q, s=sum t_q, and B=m^(-1)sum_ell s. Count at most three such q since N<P². For any fixed kappa>0 define

    X_kappa = (1/m) sum_{ell: exactly 2 high primes, s>K−.5+kappa}(s−1).

For any sequence approaching the Ω target from either side, i.e. B≥K−.5−o(1), the following necessary bounds hold simultaneously:

| kappa | cofactor v=(N−ell)/(qr) on the selected rows | certified strict lower bound for liminf X_kappa | min rational certificate (decimal display) |
|---:|---:|---:|---:|
| .001 | v<P^(.499) | .0162 | .0162442653752 |
| .005 | v<P^(.495) | .0136 | .0136171812107 |
| .010 | v<P^(.490) | .0099 | .0099572092121 |
| .015 | v<P^(.485) | .0058 | .0058813050822 |
| .020 | v<P^(.480) | .0013 | .00139431278775 |

In particular the first row strengthens the preceding .0021 lower excess by >7.7×, without appealing to any new distribution estimate. If h_kappa is the fraction of these exact-double rows, h_kappa≥X_kappa/(K−1) pointwise, and their log mass B_kappa=h_kappa+X_kappa≥K X_kappa/(K−1). Thus liminf h_.001>.02417 and liminf B_.001>.04037; also liminf h_.015>.00865, since .0058/.67>.00865. The cutoff on v follows strictly because s>K−.5+kappa and N−ell<N.

These lower bounds are **not additive**: the short-double sets are nested as kappa increases. They are usable constraints for a joint selected-cofactor upper bound, not evidence for existence of arithmetic configurations attaining B≥K−.5.

## 2. Proof, preserving actual row counts

Classify the m actual rows by fractions a (one high prime), c (three high primes), e (zero), l (exactly two, s≤s0), and h (exactly two, s>s0). Fix s0 with 1<s0<2b and K<3b, b<1. Then a+c+e+l+h=1. Put d=s0−1, X_low=E[1_low(s−1)], X=E[1_short(s−1)], where E is the empirical normalized mean. Both are nonnegative, X_low≤d l, X≥d h.

The H++ incidence top-fill argument in `0365d942` gives singleton log mass at most a−k_s a²+o(1) with k_s=11/200, since the incidence cap ≤100/11 on [.8,1] grants a uniform quadratic deficit and there is no limiting atom at 1. The arbitrary-cofactor switch gives the short-v cumulative reference with density 2/(.5−w) dw for w=log_P v on fixed compact bands w<.5. For any chosen triple-row subset of fraction c, its mean cofactor exponent is therefore ≥G(c)−o(1), where

    G(c)=c/2−1+exp(−c/2).

Indeed w*=.5(1−exp(−c/2))≤.197 and the lower-fill hinge gives c w*−∫_0^w* (w*−w)2/(.5−w) dw=G(c). Thus triple-row log mass ≤ Kc−G(c)+o(1). These facts hold uniformly over every possible empirical fraction by compactness/subsequence continuity and a common margin away from the sieve endpoint .5. Repeated factors beyond their first occurrence are left in v, and there is no assumption of squarefreeness. The full-high-product switch counts at most one quotient for each actual (ell,v).

Writing B as the sum over the five disjoint classes gives

    B ≤ 1−e−k_s a²+(K−1)c−G(c)+X_low+X+o(1).        (1)

The total angular load E sum_high (b−t_q)_+ is at most

    U_b+o(1), U_b=2[b log(2b)+(1−b)log(2(1−b))].

For each reduced residue q∤N, the BT incidence bound is asymptotically 2/(t(1−t))dt by reciprocal Mertens; integrate on [.5,b] only, avoiding t=1. The q|N rows have ell=q and there are O(log N) such labels, negligible. Integration of 2(b−t)/[t(1−t)] gives U_b. Positivity grants a simultaneous debit; on a triple row sum(b−t)_+≥3b−K+w; on a low double row it is ≥2b−s. Summing on these DISJOINT sets yields

    (3b−K)c+G(c)+(2b−1)l−X_low ≤ U_b+o(1).          (2)

Previously `7fcafe8` relaxed X_low to a multiple of angular debit without accounting for l and h jointly. Here from (2) and X_low≤d l we keep the full count restriction:

    (2b−s0)l ≤ U_b−(3b−K)c−G(c)+o(1).               (3)

For any a0∈[0,1], set alpha=2 k_s a0<1. Nonnegativity of k_s(a−a0)^2 and (1−alpha)e gives

    e+k_s a² ≥ alpha(a+e)−k_s a0²
              = alpha(1−c−l−h)−k_s a0².

Insert this in (1), use h≤X/d and X_low≤d l, then substitute (3) with its POSITIVE multiplier (d+alpha)/(2b−s0). The result is the following uniform inequality for arbitrary actual rows:

    B−1 ≤ (1+alpha/d)X + R U_b + C c −(1+R)G(c)
                        −alpha+k_s a0² +o(1),       (4)
    R=(d+alpha)/(2b−s0), C=K−1+alpha−R(3b−K).

At saturation, B−1≥K−1.5−o(1). Thus (4) gives an explicit lower bound on X for any b,a0 and any upper bound on its scalar c expression over c∈[0,1]. It charges three simultaneous resources—singleton near-endpoint deficit, triple near-zero cofactor deficit, and low-double angular mass—without supposing independence or adding unrelated extremal populations.

## 3. Exact certificate and uniformity

G is convex (G''=exp(−c/2)/4>0). A tangent at a rational c0∈[0,1] gives a global upper bound

    C c−(1+R)G(c) ≤ (1+R)(c0 G'(c0)−G(c0))
                           +max(0,C−(1+R)G'(c0)).

For rigorous interval evaluation let elo≤exp(−c0/2)≤ehi, glo=c0/2−1+elo, dlo=(1−ehi)/2, dhi=(1−elo)/2; then the tangent RHS is at most (1+R)(c0 dhi−glo)+max(0,C−(1+R)dlo). Log bounds use 20-term rational atanh expansion and an explicit geometric remainder; exp bounds use alternating Taylor through degrees 12 and 13 (x∈[0,1/2]). All comparisons in the companion script use the exact rational type Fraction.

Partition [5/3,1.67] into 100 rational cells [L,H] of equal length. In each cell use fixed s0=H−.5+kappa, and b,a0,c0 obtained by linear interpolation of the rational endpoint values in the certificate script at H. The target K−1.5 is bounded below by L−1.5. For fixed cell parameters, the RHS c-expression in (4) increases with K (derivative (1+R)c≥0), so replace K by H. As s0≥K−.5+kappa, the actual short set X_kappa contains the fixed-cell short set X. The cell has strict positive margin s0<2b, K<3b, b<1, d>0, and k_s>0. The script checks these rational inequalities as well as the displayed bounds with positive rational slack. The estimates require only finitely many fixed b cutoffs and compact w<.5, so all o(1) terms remain uniform across the cells and the five kappa choices.

Run companion `sieve-short-frontier-20261231.py` (Python standard library only). All 500 rational cell inequalities passed. Minimum certificate slack above the claimed lower bounds, respectively: .0000442653752123, .0000171812107323, .0000572092120599, .0000813050821727, .0000943127877531. Further finite prime-row checks over P=101,503,1009,2003,5003 and in-band even N near P^(5/3) verified 619625 row/threshold instances (1040 triple, 8809 low-double and 117341 short-double instances, with repeated counting across the five kappa tests). They check exact divisibility/quantity and pointwise angular support, using floating logs with 10^(-12) slack; these are not proofs of analytic inequalities nor endorsements of finite Goldbach closure. No Lean/lake runtime was available.

## 4. Bibliographic coverage and referee limits

| Input / primary source | Exact content used and transfer | Not supplied |
|---|---|---|
| Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Thm.2 (1.10), p.121 (https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) | Reduced-residue prime counting upper bound 2 y/(phi(q) log(y/q)) for y>q, used with length P and q in [.5,b] log exponents. Harmonic prime summation gives U_b. | No signed or joint two-residue cancellation. |
| Vaughan, *The Bombieri–Vinogradov theorem*, §1 (1)–(4) (https://personal.science.psu.edu/rcv4/Bombieri.pdf) | Ordinary prime-count maximal-reduced-residue distribution up to sqrt(P) divided by a log power. In arbitrary-cofactor switch use exact modulus v[d1,d2], not its radical, and divisor-weighted absolute error. Uniform in target N after removing ell|N. | Not a BV gain past sqrt(P); no uniform approximation for v in a shrinking boundary band. |
| `docs/hooley-large-residue.md` §9 / `d064488` §B1 | H++ weighted density C_K(t)=12/(5−K−2t), t∈[.8,1]; divide by t to get incidence norm and apply classical endpoint estimate; `0365d942` proves top-fill deficit a−11a²/200. | No extra restriction on singleton residual marks assumed. |
| `684e5e00` §A; `37d1b130`; `0365d942` §A; `7fcafe8` | Complete distinct high product rough quotient; harmonic cumulative log Y+O((1+log log P)^3); all estimates remain uniform for arbitrary selected subset, hence lower bathtub G(c) for triples and angular debit (2). | No actual cofactor PD limit; no transfer from marginal estimate to joint lower bound except the inequalities explicitly proved. |

Primary BT and BV PDFs were consulted this cycle; project source notes were cross-read. The existing full dyad weighted polynomial / Janossy certificates in the I-strip (e.g. `e3eea46`) are **not** hypotheses in (4). The previous `7fcafe8` cut forcing a very shallow short-double excess was not recycled unchanged: the new count coefficient alpha and inequality (3) produce a stricter frontier. Lemma Ω's target B<K−.5 is distinct from the Mur II deficit obstruction; no implication to both is asserted.

## 5. First remaining lock and next action

Obtain a *joint upper bound* on these same nested exact-double cofactor populations (at least κ=.001 through .020) after accounting for the observed/specified high-factor log mass in the I-strip and complementary bands. The unmarked switched reference diverges as w→.5 and by itself is much too weak; a scalar bound on triples or singleton means alone need not account for (4). A nonnegative cofactor-conditioned test with a weight simultaneously penalizing the upper-log exact-double rows and the low-double/triple angular resource, or a distribution estimate restricting the remaining actual counts, could be combined directly with (4). Do not sum the nested cut lower bounds; use a layer-cake test or multicut joint optimization. No paid API call, rerun, main modification, or merge.
