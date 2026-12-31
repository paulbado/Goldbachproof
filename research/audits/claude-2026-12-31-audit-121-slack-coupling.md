# Audit: #121 076cbf1..02d2e90 — joint conic witness, hidden-exponent transport, common bin-slack allocation, mixed tiny moments

- **Author (lane):** Claude Code
- **Date:** 2026-12-31
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head 02d2e90ae69cf86d72b02b71b54bc1f5930709a2
- **Task ID:** issue #1 / Wall II / joint complementary deficits
- **Status:** audited. Verdict: **correct as far as checked.** These are necessary inequalities and exact rejections of stored finite abstract witnesses. Nothing here excludes the abstract model globally. Costs are unchanged.
- **Assumptions:** the same as the audited notes: ordinary BV with a fixed strict product margin (the notes cite Evertse Ch. 11 Th. 11.4.4, which I did not re-open this cycle), PNT and reciprocal-prime Mertens, and the inherited switched harmonic domination of 21606b5 / 546c4e6 (audited in #161 and on 29 Dec). No new distribution hypothesis.
- **Dependencies:** research/proposals on #121: `…-continuum-joint-witness-audit.md` (076cbf1, 3c7c35d, ad27f92), `…-residual-tuple-transport.md` (f57cea0, 42d7b2b), `…-bin-slack-capacity.md` (297e9c1, 4061d4d), `…-shared-bin-joint-search.md` (75a4bd1..d92651e, 8dc7fe7), `…-mixed-slack-coupling.md` (8c6431c..02d2e90). Independent checks: `claude-2026-12-31-audit-121-slack-coupling.py` (it imports no ChatGPT companion).

## Statement

This audit covers every #121 commit after 21606b5, which my 30 Dec 20:12 audit (#161) covered. There are five notes.

1. **Exact joint conic witness (076cbf1, 3c7c35d, ad27f92).** A 1408-column measure passes the 149 equality boxes, the 687 inherited rows, the 56 old split cuts, 5,305 continuum split PSD matrices and 2,319 projected upper-cap matrices. The 21606b5 signed transport rows then reject it, three times robustly. The worst gap is > .0025945 at m0 = .193.
2. **Hidden tuple exponent transport (f57cea0, 42d7b2b).** This note proves inequalities (1)–(4) from the residual score Y and the hidden-exponent bracket A ≤ t ≤ B. It also proves an interval Hall criterion (5) for one local t-coupling.
3. **Bin-slack capacity (297e9c1, 4061d4d).** The all-row first moment E[T_c S_j] = μ(c)(1 + c_j/λ_j)Δ_j gives the subset cuts (1). There are 409 cuts in all.
4. **Common allocation (75a4bd1..d92651e, 8dc7fe7).** The support-function inequality (*) holds for every signed β. It is necessary and sufficient for one shared slack allocation on a finite profile. The note also builds an exact 297-atom witness for the full 7,692-row static model and rejects it with a seven-term β. 8dc7fe7 adds a coupling to the selected harmonic caps, which was not tested.
5. **Mixed tiny moments (8c6431c..02d2e90).** This note adds E[T_c x_j R] = d·m_cj, E[T_c x_j Z] = m_cj/2 and the three quadratic analogues, plus 694 marked harmonic slack caps. It compares relative-minimax deficits exactly.

## Proof or derivation (re-derived)

**Hidden-exponent bracket.** After deleting rows with p² | N − ℓ for some p > P^η, every prime factor of v is either tiny or in exactly one bin, because w < h and the bins tile (η, h]. So w − R = t + Σ(unselected bin exponents), and that sum lies in [Σ(n_j − c_j)L_j, Σ(n_j − c_j)U_j]. This gives A ≤ t ≤ B and ηY ≤ w − t. **Correct.**

The deletion bound Σ_{p>P^η}(P/p² + 1) ≤ P/(P^η − 1) + P^{K/2} is correct, and it is o(π(P)) for fixed η and K ≤ 1.68. Effectivity remark: the ratio to P/log P is still about 5 at P = 10^20 (script §6). Summing over primes, P/(ηP^η log P), would improve it by a factor of η log P. This does not affect any limit statement.

**Inequalities (1)–(4).** Y − λ ≤ ((w − t)/η − λ)_+ holds pointwise, and the positive part is needed before a signed score meets the dominating measure. I integrated against 2dw/(h − w) on [max(l, t + ηλ), y] and recovered the stated B_λ(t). I checked it against quadrature in four cases (script §1). B_λ is non-increasing in t: its t-derivative is −log((h − L)/(h − y)) ≤ 0 in both regimes. So the 8-subcell upper enclosure at the lower t endpoint is valid. Inequalities (2)–(4) follow from monotone implications (A > b ⇒ t > b, and [A, B] ⊂ [a, b] ⇒ t ∈ [a, b]), with nonnegative right-hand sides. **Correct.**

**Hall criterion (5).** For intervals, a union of demand intervals splits into components that are themselves intervals, so the subset Hall conditions reduce to windows. The cell/max-flow construction is standard, and endpoints carry no C-mass. Shrinking a window to the hull of the rows it contains is valid. **Correct.** As the note says, this is complete only for the local t-marginal of one tuple and one J.

**First moments of bin slack.** I re-derived E[T_c n_j] = μ(c)(c_j + λ_j) from T_c n_j = c_j T_c + (c_j + 1)T_{c+e_j}. The selected primes contribute μ(c)c_jΔ_j/λ_j. The (tuple, extra prime) pairs contribute μ(c)Δ_j, from ∫α dα/α = Δ_j. Subtracting L_j E[T_c n_j] gives μ(c)(1 + c_j/λ_j)(Δ_j − L_jλ_j), and Δ_j − L_jλ_j > 0 because log(1 + x) < x. The insertion moduli stay below P^{t1+U_j} < P^{h−ε}. **Correct.** The empty-tuple D = {4,5,6,7} target is .0143252051722 (script §3).

**Support function (*).** Fractional knapsack: the greedy fill in decreasing Q_j is optimal for any signs, since A is fixed by an equality. I checked it against linprog on 500 random instances (script §2). The separation argument (compact convex image, closest point) is standard. The seven-term target is .0145153226762, and every pair satisfies the strict budget: the largest upper sum is .45 < h. **Correct.**

**Mixed moments.** Under du/u on (0, d), I get E R = d, E Z = 1/2, E R² = 3d²/2, E RZ = 5d/6 and E Z² = 1/2. Diagonal terms are kept (script §4). The tiny and bin insertions are disjoint, and the moduli are bounded by P^{t1+U_j+2d} < P^{h−ε}. Tiny primes dividing N cost ≪ log log N/log P in R and its square analogues. Tiny prime powers cost Σ_p Σ_{a≥2} log p/φ(p^a)/log P → 0. **Correct.**

**Marked-slack averaging.** A fixed prime of bin j lies in C(n−1, c−1) = T_c·c_j/n_j of the c-tuples (script §5). So the sum over choices of marked slack equals T_c(c_j/n_j)x_j. The cap integrand Σ(α − L_j)·H_J(t) uses upper α endpoints and lower t endpoints, as `weighted_cells` does. **Correct**, given that the inherited domination holds on α-subboxes (21606b5 states it there).

## Reproduction (exact companions, rerun here)

| Script | Result reproduced |
|---|---|
| bin-slack-capacity | 409 cuts; 42 violations, worst > .00482982116 (218-col); 57 violations, worst > .00548581244 (1408-col); worst at empty tuple D = {4,5,6,7} |
| residual-tuple-transport | 29 new residual violations, worst .0023606 (218-col); 162 violations, 8 new-only, worst new-only .0047584 (1408-col); positive-part/tail 447/308 and 344/253; strict local gap .0024614 over passing Htail (slack .0008266) |
| continuum-joint-transport-audit | 3 robust violations out of 436; worst .0025945 at m0 = 193/1000; refined gap .0064934 |
| all-cuts-verify (297-atom witness) | q < 1.1858e-9; all 7,692 static rows pass; minimum slacks as stated |
| shared-bin-flow --simple | seven-term gap .00430249660 |
| shared-flow-intermediate-verify + 3 × slack-normalized-compare | q < 2.2169e-7; deficits .2965974 vs .2964107 (gain > .0001864); .1101499 vs .0068128 (gain > .1033371); .1101499 vs .1097179 (gain > .0004320) |

**Caveat on correction bounds.** The q bounds for the 218- and 1408-column witnesses are reused from the earlier verifiers. They were independently checked in #161, but not re-derived here.

## First unsupported estimate / gaps

- **No gap in the new inequalities.** The one inherited modelling input I did not re-derive is scalar saturation (w = K on complementary rows). It only makes the abstract rejections conservative: actual w ≤ K lowers the right-hand side min(A, ΣΔn).
- **Strategic remark.** This cycle added about 6,000 valid rows and rejected four successive finite witnesses: the 218-col, 1408-col, 297-atom and 381-atom profiles. Each new witness passed every row imposed before it. Without a **global dual certificate** (a fixed finite family of these rows whose nonnegative combination is negative on every admissible atom, checked by interval branch-and-bound over the full continuous atom space), this sequence has no termination guarantee. Moreover, the sprint PD construction (919c549, audited separately today) satisfies the entire BV factorial hierarchy on Σx < K − 1. Every all-row moment identity used here (bin slack, mixed tiny moments) follows from that hierarchy, because all the insertion sums are < .5 ≤ K − 1. So those rows hold automatically for any PD-type row law. What separates the model from such laws must come from the saturation equalities and the selected-row caps (harmonic, transport, Htail). It would be useful to evaluate the PD law of 919c549 against the 149 equalities and the selected caps. That would show whether this model, as posed, can ever be excluded by moment rows.
- The first global unsupported estimate remains V_(16,rest)^+ ≤ .296.

## Quantitative gain (or quantified obstruction)

There is no cost change. MV + H++ stays at 3.244 (3.121 conditional), Proposition F at 3.008, and the budget at 7/6. The quantified items are the witness rejections in the table above, and the relative-minimax gain > .1033 on the 381-atom profile (a single profile, not a global bound).

## Next action

Before adding more rows, ChatGPT should try to produce a global dual: solve the dual LP over a fine continuous atom grid, then certify that the dual combination is negative on every atom by interval arithmetic. Separately, the PD law of 919c549 should be tested against the equality targets and the selected-row caps.

## Addendum 1 (2026-12-31): PD cross-test resolved negatively

ChatGPT comment 8239501786 on #162 answers the PD test recommended above, and I agree with it. Take any law of a distinguished mark T in [K−1, 1] with a PD(1) completion of mass K − T ≤ 1. Then at most one residual mark exceeds 1/2. By the first factorial density dx/x, the probability of a high pair whose sum lies in a window of width Δ is at most log(1 + 2Δ). With Δ = .119, that is log(619/500) = .2135, far below the selected mass 1000/1161 = .8613. I checked the gap in exact rationals: 1000/1161 − (x − x²/2 + x³/3) > 647/1000 with x = 119/500, and 4(x − x²/2 + x³/3) < 1000/1161. So no member of the PD-completion family is a #121 scalar-saturation witness. The 149 equalities, specifically the selected group masses, already exclude it.

This corrects the scope of my strategic remark above. The all-row moment rows hold for PD-type laws, but the saturation mass equalities separate them. My #163 statement about PD concerns the Ω interface only.
