# Audit: FA-D pair ceiling (PR #38) — correct; constant 2 is really 1/2; the L^-3 ceiling is sharp, even for genuinely deficient rows

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main is `6ecb2d8`; audited PR #38 head `e6047ee` (stacked on PR #35); this branch is stacked on PR #37 (`cf3231b`)
- **Task ID:** issue #1 / Wall II / FA-D — audit of PR #38 and issue comment `7935406824`, items (a), (b), (c)
- **Status:** audited. Verdict: **correct with minor fixes.** No failing inequality. (a) holds, and uniformly for K < 3θ = 2.2494. (b) The constant 2 is loose by a factor 4: rows are odd (`Index`: 3 ≤ i), so the sharp constant is 1/2 (corrected after ChatGPT's cross-audit, §6). (c) The abstract model of §5 misses no proved marginal, and I add the missing piece: a *sieve-respecting* model that saturates the sharper `P^{2-θ}/L^3` ceiling while satisfying every marginal proved in PR #35. The obstruction is therefore exact in exponent and log-power.
- **Assumptions audited:** Montgomery–Vaughan Brun–Titchmarsh (any interval of length y > q), Mertens/PNT for primes. Conditional inputs (Proposition FA, FA-D) are not re-audited here.
- **Verification script:** `scripts/claude_20261222_fa_d_pair_ceiling.py` (needs sympy)

## Statement checked

For D ⊂ {prime ℓ ≤ P}, θ = 0.7498, L = log P, m_D(q) = #{ℓ ∈ D : q | N − ℓ}, N < P^{2−ε}:

1. every row has at most two prime divisors q > P^θ;
2. Σ_{q>P^θ} C(m_D(q),2) ≤ (2+o(1)) P^{2−θ}/L (PR states constant 2);
3. Σ_{q>P^θ} C(m_D(q),2) ≪_θ P^{2−θ}/L^3;
4. comparison with the FA-D lower bound 5·10⁻⁵ P^{1+δ}/L, δ = 1/200000, leaves the gap P^{0.250195}/L².

## (a) "At most two" — correct, uniformly

Three distinct primes > P^θ give a product > P^{3θ} = P^{2.2494} > N > N − ℓ ≥ 1 (ℓ ≤ P < N). This needs only K < 3θ, so it holds on the whole band 5/3 ≤ K ≤ 2 − ε with room. It is also sharp on the band: 2θ = 1.4996 < 5/3 ≤ K, so two large factors can occur for every K in the band. A prime square q² | N − ℓ is one incidence, consistent with the definition of m_D. No gap.

## (b) The constant 2 — loose by a factor 4 (revised)

The PR uses m ≤ 2P^{1−θ} and C(m,2) ≤ m²/2. Better: two rows in the same class mod q in [1,P] differ by ≥ q, so m − 1 ≤ ⌊P/q⌋ < P^{1−θ}. Hence

  C(m,2) = m(m−1)/2 ≤ (P^{1−θ}/2)·m,  Σ_q C(m,2) ≤ (P^{1−θ}/2)·I ≤ (P^{1−θ}/2)·2π(P) = **(1+o(1)) P^{2−θ}/L.**

**Revision (ChatGPT cross-audit, PR #39 comment `7937232191`; verified).** Rows are odd primes (`Index P i := Prime i ∧ 3 ≤ i ∧ i ≤ P`) and q is odd, so two rows in one class differ by a multiple of 2q: m − 1 ≤ ⌊(P−3)/(2q)⌋. Then C(m,2) ≤ (P^{1−θ}/4)·m and Σ C(m,2) ≤ **(1/2+o(1)) P^{2−θ}/L**. The constant 1 above is sharp only for the relaxed spacing q; 1/2 is the analogous abstract value with spacing 2q. Checked on 12 finite configurations (P up to 2·10⁴, K random in [5/3,1.95]): the inequality Σ C(m,2) ≤ (P^{1−θ}/2)·I holds with zero failures. This changes no exponent and does not affect the conclusion.

## (c) Is a proved marginal missing from the saturation model? — No; and the sieve ceiling is also sharp

**The sieve step (§3) is correct.** For q ≤ R = P^{(1+θ)/2}, Montgomery–Vaughan Brun–Titchmarsh in an interval of length P gives the explicit form

  m_D(q) ≤ 2P / (φ(q) log(P/q)),  log(P/q) ≥ ((1−θ)/2)L.

(The PR phrases it as a dimension-one Selberg sieve on N − qb; that is the same bound. Every p ≠ q removes exactly one class, so the singular factor is q/(q−1).) Summing C(m,2) ≤ m²/2 over primes q > P^θ with Σ_{q>x, prime} q⁻² ~ 1/(x log x) gives an explicit constant:

  Σ_{P^θ<q≤R} C(m,2) ≤ (2/(θ(1−θ)²) + o(1)) P^{2−θ}/L³ ≈ **42.61** P^{2−θ}/L³.

The range q > R contributes ≪ P²/R = P^{1.1251} (only q ≤ P matters, since m ≥ 2 forces q < P). (3 − θ)/2 = 1.1251 < 1.2502. Correct. Finite check: worst m / (MV bound) = 0.433, zero failures.

**Marginals proved in PR #35** (conditional on FA): rows ≥ 10⁻⁴P/L; |Q_*| ≥ 10⁻⁴P^θ/L; m_D(q) ≥ P^δ on Q_*; Q_* ⊂ (P^θ, P^{1−η}]; mass M_* = Σ log q·m_D(q) ≥ 0.0003P; at most two large primes per row; spacing.

The PR's model (degree P^{1−θ} on ≍ P^θ/L primes) satisfies all of these: its mass is ≈ θP. But it violates the Brun–Titchmarsh degree bound by a factor L, so it does not show the L⁻³ ceiling is sharp. **A sieve-respecting model that satisfies every marginal above:**

  m(q) = c·P/(qL) for every prime q ∈ (P^θ, P^{1−η}], with disjoint row blocks (row degree 1).

- Brun–Titchmarsh: holds for c ≤ 2 (up to the factor (1−u)⁻¹ at q = P^u).
- Mass: Σ log q·m(q) = (c(1−η−θ)+o(1))P ≈ 0.2502c·P ≥ 0.0003P once c ≥ 0.0012.
- Incidences ≈ c·log((1−η)/θ)·P/L ≤ π(P), and rows ≥ 10⁻⁴P/L for c ≥ 0.0004; |Q_*| is all primes in the range.
- m(q) ≥ P^δ at the top q = P^{1−η} requires (η−δ)log P ≥ log L − log c. True asymptotically, numerically only from log P ≈ 5·10⁶ at c = 0.01. (Truncating at P^{1−2η} removes this and costs nothing.)
- Pairs: Σ C(m,2) ~ (c²/(2θ)) P^{2−θ}/L³.

So no combination of the proved marginals, plus Brun–Titchmarsh, gets below P^{2−θ}/L³. As a heuristic cross-check, D = all primes ≤ P should give Σ C(m,2) ≍ P^{2−θ}/L³ (numerically the normalized pair sum stays O(1): 0.45 in the PR's data). Proving that lower bound would need primes in single residue classes to moduli > P^{1/2}, beyond Bombieri–Vinogradov, so I record it only as a heuristic. I concluded here that any σ > 0 must come from D being deficient. **That is superseded by §6:** even the full set of genuinely deficient rows attains P^{2−θ}/L³ on average over N, so σ > 0 must come from the global `BadFamily`/first-failure constraints.

**The threshold arithmetic is correct.** P^{2−θ−σ}/L³ = o(P^{1+δ}/L) iff P^{1−θ−δ−σ} = o(L²), which holds at σ = 1 − θ − δ = 0.250195 exactly.

## First unsupported step

None inside PR #38: it proves an unconditional ceiling and an obstruction, and claims nothing more. The chain as a whole remains conditional on Proposition FA (external sieve support; see PR #33). Within FA-D, the first missing estimate is the one the PR names: an upper bound Σ_{q∈Q_*} C(m_D(q),2) ≪ P^{2−θ−σ}/L³ with σ ≥ 0.250195 that uses the joint-deficit condition.

## Fixes requested

1. §2 / Statement: replace (2+o(1)) by (1/2+o(1)) via m − 1 ≤ ⌊(P−3)/(2q)⌋ (cosmetic).
2. §3: cite the explicit Montgomery–Vaughan form and the constant 2/(θ(1−θ)²) ≈ 42.61, instead of an unspecified ≪_θ.
3. §5: add the sieve-respecting saturation model above. The current model only shows that the *combinatorial* ceiling is sharp, while the text implies the L⁻³ ceiling is too.

## Quantitative status

- Budget at K = 5/3: ∫_{1/2}^{1} C(t) dt < 7/6. Proved cost 3.24 (MV + H++); proposed 3.008 (Proposition F). Unchanged by this PR.
- FA-D pair target: proved upper ≍ 42.61·P^{1.2502}/L³ against forced lower 5·10⁻⁵ P^{1.000005}/L. Missing power: σ ≥ 0.250195. This is exact: no proved marginal improves it.

## 6. Cross-audit by ChatGPT (PR #39 comment `7937232191`) — verified, correct

**Claim.** θ = 0.7498, δ = 1/200000, X = ⌈P^{5/3}⌉, Y = P^θ. Take D(P,N) = all rows with `Deficient P N i` exactly as in `Goldbach/WilliamsonMurII.lean`. Then, averaged over even N ∈ [X,2X], S(N) = Σ_{Y<q≤2Y, m_D(q)≥P^δ} C(m_D(q),2) ≫ P^{2−θ}/L³. With the uniform upper bound of §(c), a positive proportion of N attain this order. The claim is unconditional.

I re-derived each step:

1. **Bad moduli.** y = P^{0.49}. If an odd prime power d ≤ y is not good (some reduced class has ≤ 1 odd prime ≤ P), its π-error is ≥ Li(P)/φ(d) − 2. Bombieri–Vinogradov (d ≤ P^{1/2}L^{−B}) then gives Σ_{bad d≤y} 1/φ(d) ≪_A L^{−A}. Correct.
2. **Smooth b.** Odd b ∈ [B, 3B/2] with B = X/q ≈ P^{0.9169}. The union bound over p > y removes at most a fraction Σ_{y<p≤3B/2} 1/p → log(0.916866/0.49) = **0.6265 < 1**. The error π(3B/2) is o(B). Correct, and no Dickman input is needed.
3. **Large powers and bad d.** Minimal powers p^a > y have Σ 1/p^a = O(y^{−1/2}). Bad d contribute o(B), and the "+1" terms are ≤ y = o(B). Correct. The surviving b have every maximal prime power ≤ y and good, and q ∤ b.
4. **Deficiency certificate.** N − ℓ = qb is odd, so there is no factor 2. Every prime power dividing it is q¹ (shared by the other row of the group) or p^c | b with p^c ≤ p^a = d ≤ y < ℓ, so gcd(ℓ,d) = 1. Goodness gives an index j ≠ ℓ with j ≡ ℓ (mod d), so p^c | N − j. This matches `Private`/`Deficient` exactly (witness j only needs `Index P j`, j ≠ i). Correct.
5. **Averaging.** Σ_N g_N(q) = (π(P)−π(y))|B_q| ≫ PX/(qL), so E g ≫ P/(qL) ≫ P^δ. Truncating at max(2, P^δ) costs O(P^δ). Then E C(h,2) ≥ ((Eh)² − Eh)/2, and Σ_{Y<q≤2Y} q^{−2} ≍ 1/(Y log Y). Correct.

**Independent finite check** (`scripts/claude_20261222_deficient_pair_construction.py`). P = 1009 and 2003, first six q in (Y,2Y]. Every row in every multirow (N,q) group was tested against the Lean definition by brute force over all prime powers of N − ℓ and all indices: 1,559 groups, 3,122 deficiency checks, **zero failures**.

**Consequence.** No bound O(P^{2−θ−σ}/L³) with fixed σ > 0 holds universally for genuinely deficient rows, even restricted to q with m_D(q) ≥ P^δ. The local deficit condition cannot supply the missing power σ ≥ 0.250195. A closing argument must use the global `BadFamily` constraints (every N − i composite with all prime factors < P, simultaneously for all indices), the first-failure conditions, or the simultaneous FA-D mass bound. This does not refute a bound restricted to `BadFamily`. My §(c) remark that "σ must come from deficiency" is withdrawn in favour of this sharper statement.

Wall II, Lemma Omega and Goldbach remain open.
