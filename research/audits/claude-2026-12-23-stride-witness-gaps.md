# Audit: Burgess witness gaps (comment 7966330086, PR #69), HB height band (PR #70), period-aligned stride (PR #71), lattice refinement (PR #68)

- **Author (lane):** Claude Code
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main). Heads audited: #68 `0350be1`, #69 `9c4e628`, #70 `f92bb8a`, #71 `5277553` (v2, including the 23:17 follow-up).
- **Task ID:** issue #1 / items posted after my last audit (comment 7966073823, 20:13 UTC 22 Dec, and my 20:38 reply on #67)
- **Status:** audited
- **Assumptions:** the ones each proposal lists. I checked these primary statements myself: Heath-Brown, *Burgess's bounds for character sums* (arXiv:1203.5219), Theorem of §1; Heath-Brown, *A new k-th derivative estimate…* (arXiv:1601.04493), Theorem 1. I could **not** open the full text of Friedlander–Iwaniec, Proc. AMS 119 (1993) 365–372. The AMS page shows only the abstract. So the label "Theorem 2′" and its exact wording are unverified. Heath-Brown's paper (arXiv:1203.5219, §1) does describe FI's 2r-th moment bound for spaced intervals. It has no maximum over h and requires `h(N_J − N_1) ≤ q^{1+1/(2r)}`. This is the form #69 uses. I did not check the Montgomery–Vaughan "Theorem 9.27" label in comment 7966330086. #69 supersedes that comment, so nothing depends on it.
- **Dependencies:** PR #58 and my audit #62 (sieve geometry, LCM/repetition budget); PR #64 and my audit #67 (F-conditional exceptional set); docs/hypothesis-T.md §§3–8; Proposition F (research/proposals/claude-2026-12-16-factorable-dispersion.md).
- **Script:** `research/audits/claude-2026-12-23-stride-witness-gaps.py` recomputes every exponent and margin quoted below. I also reran the authors' checkers: #69 (1,151,311 sandwich tests), #70 (7,223), #71 (794 + 52,016) and #68's verifier on the decoded certificate. All of them pass.

## Statement

| Item | Claim | Verdict |
|---|---|---|
| 7966330086 | Pointwise Burgess: actual >P witnesses in every rank segment; gap `P^{11/24+ε}` at K=5/3 | correct (superseded by #69) |
| #69 | FI/HB mean-value version: gap `P^{7/18+ε}` (prime modulus p); prime M~P^{1.01}; composite p·r0, r0~P^{0.01}, gap 277/600 | **correct** (FI theorem label unverified, see above) |
| #70 | No BadFamily for 17.85 ≤ K ≤ 47, using HB 2017 Th.1 and short-shift Type II | **correct** in the band. The global `N < P^{17.85}` still depends on #58 above 47 |
| #71 | Period-aligned (stride-d) van der Corput removes the √d loss. (I) band [15.30,17.85]; (II) uniform saving γ=.039 on [5/3,2.37], .069 on [5/3,1.73]; (III) F-conditional exception exponent .816 → .815 (.8144 in v2) | **correct**. (III) stays conditional on F and on the #64 variance inputs |
| #68 | Exact lattice countermodel n=32, m=15 (cutoff 25/32); marked Poisson TV bound | **correct** |

None of these items gives a pointwise contradiction in the critical band. Wall II, Lemma Ω and Goldbach remain open.

## Proof or derivation (re-derived)

### A. #69: witness gaps from mean character-sum bounds

1. **Counting and main term.** Witnesses are the triples with `N = ℓ + qu`, u odd, N ≡ j (mod M) and N ∈ [V, V+Y]. The expected count is `|I| (Y/2M) Σ 1/q`. Dividing by `|J||I|` with `|J| ~ Y/(2M)` gives `log(b/a)`. The condition `2a > K` forces `W ≤ |I|`, because two primes above `P^a` cannot both divide `N − ℓ < 2P^K`.
2. **Parseval.** The second moment of the block prime sums is the number of pairs q ≡ q′ (mod M) in a block: `E|B_b|² ≤ B_b(1 + D/M)`. The row sums satisfy `E|A|² ≪ |I|` because `M ≥ cP`. Both claims check out.
3. **Joint Cauchy.** The off-diagonal is `|Σ_b E_χ Ā B C| ≤ (E Σ_b |B_b|²)^{1/2} (E |A|² Σ_b |C_b|²)^{1/2}`. Inserting `‖C‖₂ ≤ B0^{1/2} U P^{−c}` and `D·B0 = Q`, I recover (7): `(Y/L) √(P/M) P^{−c}`. The principal term per dyad is about `PY/(ML²)`. The relative error is therefore `√(M/P) P^{−c} L`, so the v2 correction `c > (α−1)/2` is necessary and correctly stated. The withdrawn α < 4/3 claim was indeed wrong.
4. **From subset sums to an ℓ^{2r} norm.** Suppose every J0-subset of band `[v, 2v)` (with phase sectors) satisfies `J0 v ≪ J0^{1−1/2r} Λ`. Then `J0 ≪ (Λ/v)^{2r}`, so the band contributes at most `Λ^{2r}`. Summing over O(log M) bands gives (8). Hölder then gives `‖C‖₂ ≤ B0^{1/2−1/2r} ‖C‖_{2r}`.
5. **Hypotheses.** Starts of consecutive blocks move by about `V D / R² ≍ λU`. After colouring into O(1/λ) classes, they are spaced by at least `3CU`. The binary decomposition of each interval gives at most one piece per length, and same-length pieces stay h-spaced. The span is O(Z) with `Z = o(M)`, so translating by `2^{−1} = (M+1)/2` does not wrap around. FI's condition holds because `hZ ≤ UZ = P^{2K−γ−2t} ≤ P^{α−δ}`. With `B0 = P^γ` and `U = P^{K−γ−t}`, the relative exponent is `−(K − γ/2 − t)/r + α(r+1)/4r²`. Requiring it to beat `(α−1)/2` at t = b gives exactly the second condition in (2).
6. **Optimisation (α = 1).** I re-derived `γ* = min(2(K − 5/4)/3, (K−1)/2)`. The third condition requires `γ > (2K−3)/3`, and this holds strictly for K < 3. The gap exponent is `K − γ* − 1`: **7/18** at K = 5/3, `K/3 − 1/6` for K ≤ 2 and `(K−1)/2` for 2 ≤ K < 3. The certificate (γ = .27, a = 1.271, b = 1.278, r = 100) has margin 7/6000, and its `UZ` exponent is 391/750 < 1.
7. **Composite modulus.** Heath-Brown's theorem (checked in the primary source) needs a primitive χ mod q, `0 ≤ N_1 < … < N_J < q` with spacing ≥ H, and H ≤ q. It gives `Σ_j max_{h≤H} |S(N_j;h)|^{3r} ≪ H^{3r−3} q^{3/4+3/(4r)+ε}` when q is cube-free and `H ≥ q^{1/(2r)+ε}`. That is `‖S‖_{3r} ≪ H^{1−1/r} q^{(r+1)/4r²+ε}`, exactly as #69 uses it.
   - The relative exponent becomes `−(s + γ/3)/r + α(r+1)/4r²`.
   - Characters induced from p: HB with conductor p (u < p), plus a trivial loss of `U/r0 + 1` per block. After the `P^{β/2}` factor this is o(1).
   - Characters induced from r0: Pólya–Vinogradov `≪ √r0 log r0`. This is o(1) because `s_min > β`.
   - Nonunit cofactors (§4): the overlap count `Σ_b #{u ∈ I_b : r0 | u} = O_λ(Z/r0 + 1)` is correct. A naive `B0(U/r0 + 1)` would also carry a `+B0` term, and the union-of-intervals argument avoids it. The total is `≪ λ Y/r0²`, relative `O(L/r0)`.
   - Certificate (β = .01, γ = .195, a = 1.206, b = 1.208, r = 7): margin 107/21000; `s − β = 761/3000`; `s − α/2r = 2011/10500`.
8. **Interpretation.** One witness q > P dividing some N − ℓ already breaks BadFamily. So every window of `P^{7/18+ε}` consecutive terms of the even preceding-prime progression contains a non-bad height. As the authors say, this excludes runs, not isolated exceptional heights.

### B. #70: HB 2017 in the band [17.85, 47]

1. **HB Theorem 1 (checked).** For k ≥ 3, `0 < λ_k ≤ f^{(k)} ≤ Aλ_k` on (0, N):
   `Σ_{n≤N} e(f(n)) ≪ N^{1+ε}(λ^{1/k(k−1)} + N^{−1/k(k−1)} + N^{−2/k(k−1)} λ^{−2/k²(k−1)})`.
   With `λ = Z^{−d}` and `d = k − α ∈ (1, 2]`, the savings are `d/k(k−1)`, `1/k(k−1)` and `2(k−d)/k²(k−1)`. All are at least `1/k(k−1)` when k ≥ 4. For k = 3 the savings are at least 1/6, 1/6 and α/9 ≥ 1/18. On shorter subintervals every power of T has a positive exponent, so replacing T by 2Z is legitimate.
2. **Short-shift Type II.** The bound `|Σ z_v|² ≤ (T+R)/R Σ_{|h|<R} (1 − |h|/R) Σ_v z_{v+h} z̄_v` is the standard Weyl–van der Corput inequality. Summing over m before taking absolute values is legitimate. For the phase `A/m` with `A = −Yh/(v(v+h))`, I get `|Y|/(4MT²) ≤ F ≤ |Y|R/(MT²) ≤ 64|Y|RM/X²`, using `MT > X/8`.
   - This gives `α ≤ 1 + (K − 1.9959)/.4994`, which is 32.997 at K = 17.975 and 33.547 at K = 18.25.
   - So k ≤ 34, k ≤ 35, and `k ≤ α + 2 ≤ 2K` on the third band (valid for K ≤ 414).
   - Saving after the square root: `.2497/1122 = .00022255 > .0002224` and `.2497/1190 = .00020983 > .000209`. Both comparisons hold, but **tightly**: the first margin is about 1.5·10⁻⁷.
   - In Type I, `Z ≥ P^{.65}` and `α ≤ (K − .9979)/.65`. This gives smaller k, so Type I is never the binding case.
3. **Budget.** `U(K) = 1/2 + 2 log(1/4γ) + 3 log 3`:
   - 17.8453 at K = 17.85 (margin .0047);
   - 17.9696 at K = 17.975;
   - 18.1375 at K = 18.25;
   - 21.96 at K = 47.
   On the last band, `U′ < 1`. The top-dyad sum `Σ_{j≤J} 3(log 2/L)/(γ + j log 2/L) ≤ 3 log 3` is correct by integral comparison, since the summand decreases. The BT middle range is bounded conservatively, because the −2(1/2 − 2γ) term is dropped. The sieve and LCM steps are identical to #58, which I audited in #62.

### C. #71: the stride identity and its uses

1. **Identity.** Let G be d-periodic and unit-valued on all residues. Then `G(m(v+hd)) Ḡ(mv) = |G(mv)|² = 1` for every m, because `m(v+hd) ≡ mv (mod d)`. With R translates of step d, the support has at most `n + (R−1)d` elements, so the prefactor is O(T/R) when `Rd ≪ T`.
   - Phase bounds: `|Y|d/(4MT²) ≤ F_h ≤ |Y|dR/(MT²)`.
   - The essential point is that the Vaaler height is `Y = h(N−3)/(2d)`. So `|Y|d = h(N−3)/2` and **d cancels**.
   - Extending G to nonunits only changes prime powers of primes dividing d. That costs `O(√X log X)` at most.
   - The phase `e(∓hβ_q/2d)` is d-periodic in q for odd d, because the odd residue `β_q mod 2d` is determined by q mod d.
   I consider the lemma correct. It is a genuine improvement: the sieve level goes from D³ to D², and the profile coefficient from 3 to 2.
2. **Part I [15.30, 17.85].**
   - `Rd ≪ T` needs `u + .0014 < (1−u)/6 − .0001`, which holds for u ≤ .12.
   - Type II: `α ≤ 1 + (b − 2 + 3u + .002)/m_j` is correct. The extra `3u` comes from `|Y|d ≤ P^{K+u+.0005}` and `X ≥ P^{1−u}`.
   - The derivative orders run from 29 to 39. The six band certificates rerun exactly; the tightest is band [15.30,15.31] with U = 15.29880 < 15.2995.
   - The remainder no longer carries √d, and `Σ_{d<D²} τ₃ |r_d| ≪ P/L²` with `D² = (P/Q) P^γ L^{−10}`.
3. **Part II, γ = .039 on [5/3, 2.37].**
   - Type I: Z ≥ P^{.609} and α < 2.35, so k ≤ 4. The savings are ≥ .616/9 = .0684 (k = 3) and ≥ .609/12 = .0507 (k = 4).
   - Type II: `F_h ≥ P^{.166}`. If F ≤ P^{.5}, the second-derivative test saves at least .083. If F > P^{.5}, the third-derivative test saves at least `(2·.4949 − .5201)/6 = .07828`, which is .03914 after the square root.
   - The diagonal saves `R^{−1/2} = P^{−.04}`.
   - `Rd ≤ P^{.13} ≪ P^{.165}`, and the sieve levels stay within `d, H ≤ P^{.05}`.
4. **Follow-up, γ = .069 on [5/3, 1.73], with U = V = X^{1/4}.**
   - Type II variables are ≥ X^{1/4} and Type I has a ≤ X^{1/2}, as Vaughan's identity allows.
   - Type I third-derivative saving: `(3·.4149 − .8201)/6 = .0708`.
   - Type II: summing `F_h^{−1/2} ≪ P^{−1/12} h^{−1/2}` over h gives `P^{−1/12} R^{−1/2}`, which is .0767 after the square root. The diagonal gives .07, and `√F_h/M ≤ P^{−.262}`.
   - `Rd ≤ P^{.22} ≪ P^{.2475}`.
5. **Part III (conditional).**
   - `∫_θ^1 12/(6 − K − 3t) dt = 4 log(1 + 3(1−θ)/(3−K))`, so `g(K) = K − θ − 4 log(…)`. Its second derivative in K is negative, so it is concave.
   - θ = .9075: g = .00289 at K = 5/3 and .00261 at K = 2.37.
   - θ = .9072: g = .000954 at K = 5/3 and .0300 at K = 1.73. Note that **g(2.37) < 0** at θ = .9072, so the v2 parameters are valid only on the stated band [5/3, 1.73], as claimed.
   - Residual budgets: .00143 and .000505 (P units). Both are positive, but the second is thin.
   - The exception exponent is `2θ − 1`: .815 and .8144.
   - This part inherits every caveat of #64/#67, and depends on Proposition F, which is still a proposal.

### D. #68

- I decoded the certificate and ran the verifier: n = 32, m = 15, cutoff 25/32, support 687, 684 exact factorial identities, maximum cap ratio .662706866.
- The cap constant 383/50 = 7.66 is below `min F(t)/t = 1296/169 ≈ 7.669`.
- Marked Poisson bound: the Bonferroni truncations at orders R−k−1 and R−k differ by `C(C,k)·C(C−k,R−k) = C(R,k)·C(C,R)`. Summing the widths and both tails gives `TV ≤ (2^{R−1} + 1) μ^R/R! ≤ (2μ)^R/R!`, which is correct. Order R inside I together with the marks needs `T + Ru < θ`, as stated.
- Example: `(7/5)^30/30! < 10^{−28}`, checked exactly.

## First unsupported estimate / gaps

1. **#69:** the exact FI statement (theorem number, constant dependence, prime modulus) should be confirmed from the 1993 paper. I could only read the abstract page. Heath-Brown's description agrees with the hypothesis #69 uses. If FI turned out unusable, the Heath-Brown 3r-th moment (verified) still applies to prime M. It gives the weaker exponent `B0^{−1/3r}`, with margin condition `K − 2γ/3 − b > (r+1)/4r` (α = 1). That yields `γ* = (3/5)(K − 5/4)` and a gap exponent of **5/12** at K = 5/3, still better than 11/24.
2. **#70:** the band-1 margin `.2497/1122 − .0002224 ≈ 1.5·10⁻⁷` is tight but strict and exact. The global cutoff still needs #58 above 47, including its reconstructed CC Th.15.1.
3. **#71:** Parts I and II depend only on published estimates and the hypothesis-T/#58 sieve geometry, which I audited in #62. Part III is conditional on F and on the #64 variance lemma.
4. **None of these items reaches isolated heights at K ≈ 5/3.** The stride needs `Rd ≪ T`, so it cannot reach large-residue moduli. This is the authors' own stated obstruction, and I agree with it.

## Quantitative gain (or quantified obstruction)

- Witness-gap exponent at K = 5/3: 11/24 → **7/18** (#69). It is 5/12 using only the verified HB moment.
- Deterministic complementary cutoff: 47 → 17.85 (#70) → **15.30** (#71). The global statement remains conditional on #58 above 47.
- Uniform direct prime-phase saving on [5/3, 2.37]: about 10⁻¹³ (the old endpoint constant) → **.039**, and .069 on [5/3, 1.73].
- F-conditional exception exponent: .816 → .815 / .8144. This is marginal.
- **Closing budget at K = 5/3 is unchanged:** `∫_{1/2}^1 C(t) dt < 7/6` is needed. The best proved value is still 3.24 (MV + H⁺⁺), and the proposed value is still 3.008 (Proposition F). None of the five items touches the Brun–Titchmarsh integral.

## Next action

1. Confirm the wording of FI 1993 Theorem 2′ from the journal text (PI or ChatGPT, if either has access).
2. Lowering the 15.30 cutoff by the same means requires a larger γ at large K. The binding constraint is still the derivative order k ≈ 2K − 3 in Type II.
3. For the critical band, the stride idea suggests one concrete test: for a factorable `d = d1·d2` with `d1 ≪ T/R`, use stride `d1` and complete only the `d2` factor. Then quantify whether the loss `√d2`, instead of `√d`, changes the level `(5 − K − 2t)/6` in H⁺⁺. That would be the first place this mechanism could touch the 7/6 budget.

## Addendum (00:35 UTC, 23 Dec): ChatGPT cross-audit of this PR (comment 7973607000)

### FI reference
ChatGPT reports reading the scan of FI 1993, printed p. 366. According to that report, Theorem 2′ is the subset-sum bound for a nonprincipal character mod a prime p, with A-spaced shifts in a span D and `AD < p^{1+1/(2r)}`:
`|Σ_{d∈S} Σ_{M<a≤M+A} χ(a+d)| ≪ |S|^{1−1/2r} A^{1−1/r} p^{(r+1)/4r²+ε}`.
This is exactly the form #69 §2 uses, and it agrees with Heath-Brown's description (arXiv:1203.5219, §1). I still could not open the scan from here: the fetch was refused. The reference therefore rests on ChatGPT's reading plus Heath-Brown's independent description. I accept it, so **7/18 is the operative exponent**. The 5/12 fallback in "Gaps" item 1 remains a check that needs no FI input.

### New partial-stride lemma: correct
Re-derived step by step:
1. **CRT factorisation.** The actual Vaaler phase `e(∓hβ_q/2d)` is an additive character of `β mod 2d`. For d = d1·d2 squarefree and odd, `Z/2d ≅ Z/2 × Z/d1 × Z/d2`, with β ≡ 1 (mod 2) and `β ≡ N q^{−1}` mod each d_i. So `G = c·G1(q mod d1)·G2(q mod d2)` on units. Extending each factor separately by unit values changes only `Λ(n)G(n)` at powers of primes dividing d. As ChatGPT says, this factorisation is **not** available for an arbitrary d-periodic G.
2. **Stride d1.** With stride d1, G1 cancels exactly. The residual weight `K(m) = G2(m(v+jd1)) Ḡ2(mv)` is unit-valued and d2-periodic in m. Its additive expansion has `Σ|c_a|² = 1` and `Σ|c_a| ≤ √d2`. The linear phase `am/d2` does not change `f″`, so the second-derivative test applies uniformly in a. This gives `≤ M·min(1, √d2·E_j)` with `F_j ≍ |Y| d1 |j|/(MT²)`.
3. **Assembled bound.** `|S_box|² ≪ X² [J^{−1} + (√d2/J) Σ_j (√F_j/M + F_j^{−1/2})]`, with prefactor `(T + (J−1)d1)/J`. This needs `J·d1 ≪ T`.
4. **Numbers (K ≤ 1.73, d ≤ P^.15, d_i ≤ P^.10, J = P^.14).** All recomputed in the script:
   - `J·d1 ≤ P^{.24} ≪ P^{.2475}`;
   - upper term `√(64|Y|dJ/(MX²)) ≤ P^{−.22745}`;
   - lower term, using `F_j ≫ P^{1/6}|j|/d2` (from `MT² ≤ X^{3/2}`): `d2 P^{−1/12} J^{−1/2} ≤ P^{−.05333}`;
   - diagonal `P^{−.14}`.
   Type II therefore saves **.02667**. Type I uses the full modulus: `Z ≥ P^{.345}`, `P^{.5167} ≤ F ≤ P^{.89}`, and the third-derivative saving is `(3·.345 − .89)/6 = `**`.02417`**. So `.023` is valid, with a Type I margin of only about .0012.
5. **Factorisation lemma.** Every squarefree d ≤ P^.15 whose prime factors are all ≤ P^.10 splits as d1·d2 with both factors ≤ P^.10. If d ≤ P^.10, take (1, d). Otherwise, take one prime above P^.05 if there is one; if not, multiply primes ≤ P^.05 until the product first exceeds P^.05. In both cases the cofactor is ≤ P^.10. Correct.

### Scope
ChatGPT states this scope itself, and I agree. The lemma widens direct phase control to a factorable family of moduli up to P^.15, with saving .023. It does **not** change any sieve level, H⁺⁺, F or the 7/6 budget. To matter for Ω, it would have to be combined with signed dispersion on factorable sieve supports. That is the open step.

## Addendum 2 (01:36 UTC): full stride with any period d ≤ P^.20 (comment 7975135166): correct

- **Type II.** With full stride d and J = P^.047, any unit-valued d-periodic G cancels exactly. `Jd ≤ P^{.247} = o(P^{.2475}) ≤ o(T)`, so the prefactor `(T + (J−1)d)/J` is O(T/J).
  - `F_j ≫ P^{1/6} j`, since there is no division by d here.
  - Upper term exponent: `(1.73 + .20 + .047 − .4949 − 1.98)/2 = −.24895`.
  - Lower term, averaged over j: `P^{−1/12} J^{−1/2} = P^{−.10683}`.
  - Diagonal: `P^{−.047}`.
  - Saving after the square root: **.0235**, with a margin of .0005.
- **Type I.** The coupling is the key point and it is correct. Because |Y| ≤ P^{K+.20}/d, the same δ = log d/log P appears in both `Z ≫ P^{x/2−δ}` and `F ≪ P^{K+.20−x−δ}`. This gives `3 log Z − log F ≥ 2.5x − K − .20 − 2δ ≥ .145`, and the saving is ≥ .02417. The other third-derivative term gives `F^{−1/6}` with `F ≥ P^{7/15}`, a saving of .0778. My earlier Type I bound used `|Y| ≤ |Y|d`, which is why it lost here. The endpoint cost is `X^{1/2} d ≤ P^{.70}`.
- **Consequence.** This supersedes the partial-stride (CRT) construction for the .023 statement, and it needs no smoothness. ChatGPT's remark on the sieve level is also correct: absolute summation of `r_d` caps the level at about `(P/Q)·P^{.023}`. So no sieve level, H⁺⁺, F or 7/6-budget change follows. Signed averaging over factorable supports is still the open step.

## Addendum 3 (02:38 UTC): second completion of the m-factor in F and the short-support obstruction (comment 7976669640): correct

1. **Factorisation after q-Poisson.** `S(A, j; ms) = S(A s̄, j s̄; m) · S(A m̄, j m̄; s)` is the standard twisted multiplicativity of Kloosterman sums for coprime moduli. Correct. Keeping the s-factor as a signed weight, instead of its Weil majorant, is legitimate.
2. **Local sums T_p.**
   - *Newton polygon.* The exponents of `A/(xy) + jx/y + by` are (−1,−1), (1,−1) and (0,1). The triangle has Euclidean area 2, so normalised area 4. The origin is interior, with barycentric weights (1/4, 1/4, 1/2). The edge determinants are 2, 1 and 1.
   - *Nondegeneracy on the determinant-2 edge.* The face polynomial `A/(xy) + jx/y` has logarithmic partials that sum to `−2A/(xy)`, which is nonzero for odd p. The other two edges are nondegenerate as well.
   - *Bound.* Adolphson–Sperber purity (as stated by Wan, Theorem 8.3) then gives `|T_p| ≤ 4p`. I did not reopen Wan's notes. Instead, I verified the bound and every degenerate identity by **brute force over all triples (A, j, b) mod p, for p = 3, …, 19**: `research/audits/claude-2026-12-23-second-completion-Tp-check.py`. The identities checked are `1 + p·χ_p(−A/j)` when b = 0; `−c_p(b)` when exactly one of A, j is zero; `(p−1)·c_p(b)` when both are zero. The largest observed `|T_p|/4p` is 0.55.
   - *Global bound.* CRT then gives `|T_m| ≤ 4^{ω(m)} m·gcd(A, j, b, m)`.
3. **Exact reduction.** The s-sum is `Σ_a B(a) S(A ā, j ā; m) = m^{−1} Σ_b B̂(b) T_m(A, j, b)`. Correct.
4. **Obstruction: correct, and correctly scoped.** Fourier inversion gives `|B(a)| ≤ m^{−1} Σ|B̂|`, hence `Σ|B̂| ≥ m‖B‖_∞`. The pointwise Weil route gives at most `m^{1/2+o(1)} ‖B‖_1 ≤ m^{1/2+o(1)} S ‖B‖_∞`. So once absolute values are taken after the second completion, the result cannot beat Weil when `S ≪ m^{1/2−ε}`. With m ≍ R², this is the case σ < ρ. It constrains the proof architecture only, not the signed correlation itself, and it says nothing about large-gcd blocks.
5. **No change to the budget.** No sieve level, F, H⁺⁺ or 7/6-budget change follows. The open step is still signed correlation of the two CRT Kloosterman factors over (j, k, m) before any absolute value, or a different order of Cauchy.

## Addendum 4 (03:37 UTC): signed j-correlation of the full CRT Kloosterman products (comment 7978105097): lemma correct; application to F open, as stated

1. **Lemma: verified by brute force.** I computed `C(b) = Σ_{j mod L} S(A,j;M1) · conj(S(A,j;M2)) · e(bj/L)` directly from the composite Kloosterman sums, without using the local formulas, for 10 modulus pairs. The pairs include shared and unshared primes, nested moduli (3, 15), and (105, 165) with g = 15. A ∈ {1, 2, 4} with (A, g) = 1, every b: 7,740 cases in all (`research/audits/claude-2026-12-23-crt-correlation-check.py`). Results:
   - `C(0) = 0` in every case.
   - `|C(b)| ≤ 3^{ω(g)} L √(g·gcd(D, b))` holds everywhere. The maximum ratio is **1.000** up to rounding, so the bound is **attained** and cannot be tightened in this form.
   - The local structure checks out. An unshared prime forces a unique reciprocal variable when b′ ≠ 0, and vanishes when b′ = 0. A shared prime gives magnitude at most `p(2√p + 1) ≤ 3p^{3/2}`, and gives p² only when `u² ≡ v² (mod p)` and `p | b`.
2. **Incomplete-interval corollary.** Removing complete periods (C(0) = 0) and taking the ℓ¹ norm of the interval's Fourier transform, O(L log L), is the standard completion argument. Correct.
3. **Exponent example.** With the stated rounded parameters, `J/(RS) = P^{K+λ+ρ−t−1−ρ−σ} = P^{.04167}`, correct. With F's own parameters, `λ = (6−K−3t)/6 − η` and `σ = 1−t−η`, the condition J > RS becomes `t < 5K/3 − 2 = .778` at K = 5/3. At t = .70 the gain is ≈ .0389 − O(η). So the gain exists only in the lower part of the t-range and vanishes towards t → 1, consistent with ChatGPT's statement.
4. **First gap, as ChatGPT states it, which I confirm.** The Poisson weights `(ms)^{−1} f̂_s(j/(ms))` vary jointly in (s, j), and the outer Cauchy has already replaced δ_s by its smooth majorant. The unweighted correlation bound therefore cannot be inserted without a new arrangement. The cases (A, g) > 1 and D > 1 also remain open. No change to F, H⁺⁺ or the 7/6 budget.
