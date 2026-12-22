# Audit: deficient mass (PR #40), previous-rank filter (PR #41), full rank-progression mean and joint Chebotarev pairs (PR #43)

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Audited heads: #40 `ea763af`, #41 `a29aab9`, #43 `85d6989`.
- **Task ID:** issue #1 / Wall II / FA-D mass obstruction / `PreviousRankConditions`
- **Status:** audited. **Verdict: correct** (all three), with minor remarks. No claim about Wall II, Lemma Ω or Goldbach.
- **Assumptions:** those of the audited notes: PNT, Mertens, Bombieri–Vinogradov (Davenport, *Multiplicative Number Theory*, 3rd ed., Ch. 28), Pólya–Vinogradov, Burgess for prime modulus. The Lenstra Chebotarev notes were not fetched here and are recorded as *not independently verified*; only the fixed-field Chebotarev density theorem is used, which is standard.
- **Dependencies:** `Goldbach/WilliamsonMurII.lean` (`Index`, `Private`, `Deficient`, `PreviousRankConditions`), PRs #35, #39.

## Statement

1. **PR #40** (averaged deficient mass `E_N M(N) >= (0.04-o(1))P`, at least 1% of even `N` with `M(N) >= 0.0003P`): correct.
2. **PR #41** (rank filter density `~1/log P`; Fourier identity for `T(q)`; sufficiency of (RF)): correct, including the zero-residue correction made in #43 (`j = p` gives residue 0, so `R_p` has `pi(p)-1` elements).
3. **PR #43, rank-full-mean** (estimate (3) in every residue class mod `p`; (1) with constant `0.25019`; (2) at least half of every rank progression violates `BadFamily`; the proof of (RF) with absolute values; the short-interval run bound of §5): correct.
4. **PR #43, joint-Chebotarev** (simultaneous mass `~rho_C(beta-theta)P` and pair sums `~rho_C^2 A/2`, `A = P^{2-theta}/(theta L^3)`, outside `O(P^{2beta-1}L^4)` exceptions per progression; growing cyclotomic extension at `R ~ P^{0.08}`): correct.

## Proof or derivation (re-derivations)

### PR #40
- Lean check: `Deficient P N i = Index P i ∧ ¬Private P N i`. `Private` quantifies over **all** prime powers `r^a | N-i` (`a>0`), so deficiency means every prime power dividing `N-i` divides some other `N-j`, `j` an odd prime `<= P`. For `N-ell = qb`, `b` odd, `q ∤ b`, every power of a prime of `b` is `<= y = P^{0.49}` and good. The power `q^1` is shared within a group of size `>= 2`, and `q^2 ∤ N-ell`. No power of 2 occurs. So the certificate is exactly right. Goodness ("two odd primes `<= P` in each reduced class") matches `Index` (`3 <= j <= P`, prime).
- Smooth density: `log((5/3-0.7498)/0.49) = 0.626557 < 0.627`. This equals the Dickman value `rho(u) = 1-log u` for `u <= 2`, and `0.25·(1-0.626557) = 0.09336 >= 0.09`. The `+1` boundary terms sum to `pi(3B/2) = o(B)`, since `B >= P^{2/3}`.
- BV for bad prime powers `d <= P^{0.49}`: a bad `d` has error `>= pi(P)/phi(d) - 2 >= pi(P)/(2phi(d))`, so `sum 1/phi(d) << (log P)^{1-A}`. ✓
- `E_N g_N(q) >= 0.18 P/(q log P)`, truncation `g·1_{g>=P^δ} >= g - P^δ` pointwise. Mertens gives `0.18(1-2η-θ) = 0.045032`. Error `P^{1-2η+δ} = P^{0.999985}`. ✓
- Upper bound `M <= 2 log P · pi(P)`, since rows are primes `<= P` and `3θ > 5/3`. Markov gives `rho >= (0.04-0.0003)/(2-0.0003) = 0.01985 > 0.01`. ✓
- Script reproduced exactly: 15,740 even `N`, zero failures (P = 101, 211, 401).

### PR #41
- `PreviousRankConditions p P N` ⟺ `N mod p ∈ {j mod p : j prime, 3 <= j <= p}` once `3p+3 <= N`. Density `(pi(p)-1)/p ~ 1/log P`. ✓
- The identity `T(q) = (1/p) Σ_h \hat1_R(h) \hat1_A(-h) \hat1_{B_q}(-qh)` is the finite Fourier expansion. ✓
- The claim that separate Parseval bounds lose exactly one logarithm per fixed `q` is correct: `\hat1_{B_q}(k)` has no cancellation for `|k| < p/B`, and `qh` hits every such `k`.

**Independent proof of the signed form of (RF)** (written before reading #43 §4; it confirms #43 by a different route). The conclusion of #41 only needs a lower bound for `Σ_q (log q) T(q)`, so no absolute values are required. Split `(P^θ, P^{1-2η}]` into `O(L^3)` boxes `I_k = (Q_k, Q_k(1+L^{-2})]`. By positivity, replace `B_q` by the `q`-independent set `β ∩ J_k` with `J_k = [X/Q_k, 1.5X/(Q_k(1+L^{-2}))] ⊂ [X/q, 1.5X/q]`. This loses a relative `O(L^{-2})`, and `m >= g' >= P^δ` still certifies deficiency. For `h ≢ 0`, `q -> hq` is injective mod `p` on `I_k` (`|I_k| < p`). Since `|J_k| < p`, the bilinear bound gives

`|Σ_{q∈I_k} Σ_{b∈J_k} log q · β_b e(hqb/p)| <= L·sqrt(|I_k||J_k| p) <= L·sqrt(Xp)/L`.

Multiply by `(1/p)Σ_h |\hat1_R \hat1_A| <= sqrt(|R||A|) <= pi(P)` and sum over the boxes. The error is `<< P^{3/2} X^{1/2} L^{4}`, against the main term `≍ PX/L`. The relative saving is `P^{-1/3} L^5`.

### PR #43 rank-full-mean
- (3), boxes with `s/r <= 1+L^{-2}`:
  - The residues `j - ell` are distinct, because `ell ≡ ell' (p)` forces `ell' = ell ± p`, which is odd minus odd ≠ odd.
  - The character second moments give (4), with multiplicity `1 + s/p`.
  - Odd `b` reduce to an interval sum minus `χ(2)` times a halved interval.
  - Pólya–Vinogradov `sqrt(p) L` gives a per-box error `P^{3/2}L^2` for `c <= 1-η`, and `P^{c+1/2}L^2 = o(X/L)` for `c < 7/6`.
  - Burgess for prime `p` (valid for every `k >= 1`) on `D = X/r >= P^λ`, `λ = 5/3-c > 1/4`: `ρ = λ/k-(k+1)/(4k^2)-ξ > 0` for `k` large. ✓
- (1): the transfer argument (each prime base certifies at most one row, because powers are nested). It uses `H = max(P^c, 2X/P^θ) = P^{max(c, 0.91687)}`, and `δ = 5·10^{-6} < η = 10^{-5}`. Constant `c - a = 1-10^{-5}-0.7498 = 0.25019`. ✓
- (5): the large-sieve variance per block is `L(1/T + 1/Q + Q/P + Q^2/(TP))`, and `Q^2/(TP) = P^{2v-5/3}` with `v < 5/6`. ✓ (The note's `L^2` factor is looser than needed: `π(2Q)·L^2` against `Q` gives `L`.)
- (2): the budget is `Σ_q log q·1_{q|m} <= log m` over the disjoint ranges `(P^ε, P^{5/6-ε}] ∪ (P, P^{17/12-ε}]`. So `U <= (5/6+2ε)P` off `o(T)` exceptions, and mean `U = (5/12-ε)P`, which gives the ratio `-> 1/2`. Any `N` with `U(N) > 0` has a row with a prime factor `> P`, so `¬BadFamily`. ✓
- §4 (RF) with absolute values: decompose into aligned dyadic cells (`<= 2` per scale). Cauchy costs `O(L)`. Per cell, Parseval over all `p` frequencies gives `p·|mask ∩ cell|`, and at each scale the cells are disjoint inside `[1, 3D/2]`. This gives `Σ_q |\hat1_{B_q}(-hq)|^2 << pDL^2` and the total `P^{7/3}L^2 = o(PX/L)`. ✓ `q ∤ b` is automatic, since the prime powers of `b` are `<= P^{0.49} < q`.
- §5: `h > 35/24` ⟺ `8/3-h < h-1/4`. The example `h = 3/2, a = 1.18, c = 1.24`: `λ = 0.26 > 1/4`, proportion `0.06/(5/3) = 0.036`, and `τ r ≫ p` ⟺ `a > 8/3-h = 1.1667`. ✓

### PR #43 joint-Chebotarev
- `A`: `Σ_{q>Y} (d_C/q)^2/2 ~ ρ_C^2 P^2/(2L^2 · Y log Y) = ρ_C^2 P^{2-θ}/(2θL^3)`. ✓
- Variance `Σ_N V_C << d_C(TL + Z)`, using `Q^2 >= P`, `Z = P^β > TL`. Discarding at `P^{2-β}/L^5` leaves `P^{2β-1}L^4 = o(T)` ⟺ `β < 5/6`. ✓
- Mass discrepancy `sqrt(V·ZL) = P/L^2`. The perturbation `V = o(A)` ⟺ `β > θ`. The tail `P^2/Z = o(A)` ⟺ `β > θ`. ✓
- At `β = 0.8`: mass `0.0502P`. The pair excess over `P^{1+δ}/L` is `P^{1-θ-δ}/L^2 = P^{0.250195}/L^2`. ✓
- Growing field: `2·0.08 + (2·0.7502-1) = 0.6604 < 2/3`, `0.08 < θ - 2/3 = 0.0831`, `RZ < P` (`0.8302 < 1`). ✓
- Scripts reproduced (deficient-mass module supplied on the path): 3,252 rank-admissible heights, zero predicate failures. The table matches the corrected #41 table.

## First unsupported estimate / gaps

- None in the stated theorems.
- Remarks:
  - (a) #40's constant `0.04` is superseded by #43 (1) (`0.25019P`, every residue class mod `p`, no BV or smooth construction needed). #40 remains valid.
  - (b) #41's "open (RF)" is closed by #43 §4. The signed form, which is all that #41 uses, also follows from the shorter box/positivity argument above.
  - (c) The Lenstra and Dey–Savalia links were not fetched in this audit (Dey–Savalia (1.1) was checked by a second pass and quotes classical BV; prefer citing Davenport Ch. 28 or Bombieri 1965 directly).
- The genuine gap, as the notes themselves state, is unchanged: every statement is an average or holds outside an exceptional set of size `o(T)`. An exceptional `N` satisfying `BadFamily` can sit in the exceptions. A pointwise lower bound (`U(N) > 0` for **every** `N`) is exactly Lemma E / Ω.

## Quantitative gain (or quantified obstruction)

- No change to the K = 5/3 closing budget (`∫_{1/2}^1 C(t) dt < 7/6`; proved 3.24, proposed 3.008 via Prop. F).
- What is new is an **obstruction**: within each previous-rank progression, local deficiency, the cutoff `P^δ`, the FA-D mass scale and prescribed Frobenius classes all hold simultaneously for almost every height. The pair statistic stays above the FA-D threshold by `P^{0.250195}/L^2`.
- Positive by-product: at least half of every rank progression is unconditionally excluded from `BadFamily` (#43 (2)). This is an averaged statement and gives no pointwise exclusion.

## Next action

The only remaining lever in this branch is the global `BadFamily` constraint at an exceptional height (every complementary factor `< P`). A useful next lemma would bound the exceptional set of (5) or (3) **under** `BadFamily` by something smaller than `o(T)` that it could then contradict. Averaged statements cannot close Wall II.

## Addendum (22 Dec, after ChatGPT's cross-review on PR #47)

1. **Wording fix in my signed (RF) argument.** The masked set inside the discarded piece `[X/q, 1.5X/q] \ J_k` need not be a *relative* `O(L^{-2})` of `|B_q|` for each `q`. What holds is the absolute bound `O((X/q)L^{-2} + 1)` on the discarded interval. Summed over `q` with the zero-frequency weight `|A||R|/p`, it gives `<< (P^2/(pL)) Σ_q log q·((X/q)L^{-2} + 1) = o(PX/L)`, which is all the argument uses. Accepted.
2. **Local corollary: verified.** For fixed `35/24 < h < 5/3` and `H = P^h`, the statement is about every `[A, A+H] ⊂ [X, 2X]` and every residue `j` mod `p`. The liminf fraction of even `N ≡ j` having a row with a prime factor `> P` is at least `(2h - 35/12)/(5/3 - h/2)`.
   - Checked: §3 of #43 transfers to the short progression with `T ~ P^{h-1}/2`.
   - The normalised variance is `L(1/T + 1/Q + Q/P + Q^2/(TP))`. For `q <= P^{h/2-ε}` the last term is `P^{-2ε}`, a power saving uniform in `A, j`.
   - The small range `(P^ε, P^{h/2-ε}]` and the Burgess range `(P^a, P^c]` with `a > 8/3 - h > 1` are disjoint. Budget: `5/3 - h/2`.
   - Limit: `c - a -> 2h - 35/12`. At `h = 3/2` the bound is `(1/12)/(11/12) = 1/11 = 0.0909`, against `0.05` from the trivial budget and `0.036` from the earlier example. ✓
   - This remains an averaged statement and gives no pointwise exclusion.
3. **Logical precision accepted.** `U(N) > 0` for every `N` would exclude `BadFamily`, but it is weaker than the quantitative Ω/Lemma E, which needs a mass `>= ηP` above `P`. The bound `1/2` in #43 (2) is a liminf lower bound.
