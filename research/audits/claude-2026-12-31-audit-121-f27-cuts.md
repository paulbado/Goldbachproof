# Audit: PR #121 4dfb51e..b381de8 — F27 joint duals, tilted-partition obstruction, signed-moment rejections, trajectory transfer

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2026-12-31 (08:00 UTC run)
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head b381de83e33b84e480ff6ea8cae619c1a51b56d6
- **Task ID:** issue #1 / Wall II / audit of every #121 commit after 4dfb51e (my PR #164)
- **Status:** audited. Verdict: **correct as far as checked**. No errors found. No change to any cost.
- **Assumptions:** the same ones as the notes: strict factorial BV identities of orders 1–28 on sum < 1/2, full BT pair domination on J = [.374,.490] (Montgomery–Vaughan 1973, Thm 2 (1.10)), the PD(w) factorial density (919c549). I did not re-audit those inputs here.
- **Dependencies:** the 6 notes and 6 verifiers listed below; my PR #164 (4dfb51e, F27 definition).

Commits audited (14): d4ba172, 25bc3de (triangular pair charge); 94e1d9f, dd38ea1 (range and last-index witnesses); a1e890a, 9110b25 (tilted selected PD partition); 597416c, da9b2cf (log-cube trajectory transfer); eba759e, 8c982e6, 3896783, 935c5bf (two-bin signed and integer moment); eb770a5, b381de8 (uniform 24-bin one-mark family).

## Statement

1. **Triangular pair charge** (`chatgpt-2026-12-31-wall-II-triangular-deficit.md`): c + 230.358·F27 > .1991128, so F27 > .0002623 at c ≤ 161/1161. **Correct.**
2. **Range charge + last-index witnesses** (`…-range-deficit.md`): c + 56.14974·F27 > .19801837, so F27 > .0010569. **Correct.** This replaces (1). The slope drops by about 4, because each witness now pays u instead of 4t.
3. **Tilted selected partition** (`…-F27-tilt-obstruction.md`): there is a genuine selected PD law with tilt δ = .1 at θ = .264 that meets all the listed selected-side tests and has F27 > .1739. **Correct as scoped.** It shows that no upper bound on F27 can come from those interfaces alone.
4. **Two-bin signed moment** (`…-complement-PSD.md`): the tilted S law of (3) has no common complementary partition under strict BV orders 1–2. The square test gives < −.087 at δ = .1. The integer test (L−2)(L−3) covers δ ∈ [0,.17]. **Correct.**
5. **Uniform 24-bin test** (`wallii-one-mark-family-PSD-20261231.md`): a single test rules out every harmonic-capped one-threshold tilt (θ ∈ [1/4,b], any admissible δ) and their convex mixtures. Bound: E[1_C(X+.53)²] < −.007. **Correct as far as checked.**
6. **Trajectory transfer** (`wallii-harmonic-trajectory-transfer-20261231.md`): P(C, R ≤ .252) > 1.5·10⁻²⁶, up from about 8·10⁻⁵¹. **Correct.** It is a necessary cut only, far from the gap of about .0173.

## Proof or derivation (what I re-derived)

**(1)/(2) Pointwise lemmas.**
- *Adjacent sum.* R = Σ_{i<m}(y_{i+1}−y_i) ≥ Σ_{i<m} d(y_i) − Σ_adj (d(y_i)−gap_i)_+ ≥ Σ_i d(y_i) − D − H_row. The bound holds with ties, and it is 0 when m = 0.
- *Expectation.* E Σ d(y) = M_d by BV order 1. E[D·1_{m>0}] ≤ D·c, because every row with m > 0 lies in C (A > b). E H_row ≤ H_d by BT with density 2/((1−2y−v)y(y+v)), and y+z ≤ .98 < 1 there.
- *Positive part.* Σ_y|X−r_y| ≥ |r_{y1}−r_{ym}| = R, and E Σ(X−r_y) ≥ −εL because X ≥ T_y. Together with 2z₊ = |z|+z this gives (2).
- *Witness count.* (X−r_y)₊ ≤ u·Q_y. If i₀ is the first index with p_{i₀} ≥ r_y, then X−r_y < Σ_{i≥i₀} x_i ≤ u(n−i₀+1).
- *Witnesses as completion terms.* Each witness tuple has sum s ≥ r_y. So y ≥ h−s, and y is a remaining low mark distinct from the tuple (u < A). It is therefore a term of the completion identity with weight ≥ A. Witnesses for the same y have distinct last indices. Witnesses for different y count different z terms, so nothing is counted twice.
- *Long witnesses.* Keeping the last 28 indices is injective for each y. This gives the factor m ≤ 4 and needs only BV order 28.

The slope 2u/(AD) and the intercept follow. The triangular version (1) is the m−1 special case with the 4t block charge. It is now superseded.

**Independent numerics** (scipy adaptive quadrature, not rational; `claude-2026-12-31-audit-121-f27-cuts-check1.py`):

| quantity | note (certified) | my quadrature |
|---|---|---|
| fixed d=.0117: M_d | ≥ .00316075 | .00316075 |
| fixed: H_d | ≤ .00080351 | .00079749 |
| adaptive D=.012: M_d | ≥ .00318737 | .00318737 |
| adaptive: H_d | ≤ .00078353 | .00077805 |
| A·E28 | < 2.23348e−7 | 2.103e−7 |
| F27 lower, fixed / adaptive | > .0010494 / > .0010569 | .0010585 / .0010651 |
| triangular F27 lower | > .0002623 | .0002646 |

The certified values are uniformly on the safe side of the true integrals.

**(3) Tilt.** The tilt is a valid probability on complete partitions because L_θ ∈ {0,1} (b < 2θ), and the multiplier lies in [1−δ, 1+δ] with mean 1. I re-derived the factorial multiplier B = 1+δ(q−p(w)) from the order-(k+1) PD density. I checked numerically:
- critical mass g(b−a) = 1000/1161 and budget ∫g(K−w) = K−h;
- harmonic domination (1+δ)g = 7.9618 < 2/(h−a) = 8.0863;
- weighted margin K−h−(1+δ)g∫_θ^b(K−w) = .010413 (note: 15233/1462860 = .010413);
- Δ₁ lower bound .0145902 (the true Δ₁ by quadrature is .02874);
- the product-integral sum F27 ≥ .173982.

The scalar prefix-count argument (drop the positive simplex restrictions in Z, then use monotonicity of (h−s)/(y−s) in s) is valid. The scoping is correct: it is selected-side plus one path, not a common S+C law. Item (4) then shows it is **not** a common law.

**(4) Two-bin moment.** I re-derived the expansions:
- (4): −5.4R_I + 49R_J + 9T_II − 30T_IJ + 25T_JJ + 5.76c;
- (5): −6R_I + 50R_J + … + 6c.

I recomputed r(s) in closed form and checked it against direct integration of the tilt factor (agreement to 1e−15). Moments by quadrature (`check2.py`), giving the values of (4) / (5):

| δ | my (4) | note upper | my (5) | note upper |
|---|---|---|---|---|
| 0 | −.2868 | −.2556 | −.3141 | −.2829 |
| .10 | −.1182 | −.0874 | −.1512 | −.1204 |
| .13 | −.0676 | −.0369 | −.1023 | −.0716 |
| .17 | −.0001 (square test only just fails) | — | −.0371 | −.0066 |

The certified bounds are conservative throughout. The square test is indeed limited to δ ≤ .13. At δ = .17 only the integer test still separates, as the note says.

**(5) 24-bin family.** Q(δ,θ) is affine in δ, so the endpoints δ_max(θ) and δ_min suffice. In my spot checks the maximum of Q over θ ∈ {.25, .2527, .26, .274, .30, .33, .37} at δ_max is −.00797 (at θ = .25), and Q(0) = −.01204, in line with the certified < −.00722. I checked the δ_max formulas from the harmonic cap near w ↓ θ (or w ↓ a). I did not re-check the fixed-point rounding analysis line by line; the verifier exits 0.

**(6) Trajectory.** The size-biased path probability times the completion identity gives Pr(C, R ≤ t) ≥ Σ_k ∫ q_k dν_k, with q_k = k!Πx_i/K^{k+1} (using K−s_i ≤ K). The step 0 ≤ ν_k ≤ μ_k gives (A). The inclusion–exclusion cube volume is exact and monotone. The verifier reproduces F(e) > 1.5480e−4, tail < 9.769e−5 and q₀(F−tail) > 1.5e−26.

All six verifiers re-run with exit 0. The outputs match the notes.

## First unsupported estimate / gaps

- None inside these notes. All results are *necessary* cuts or obstructions to relaxations. None of them bounds F27 from above on the critical region, and none touches V_(16,rest)^+ ≤ .296.
- Item (3) is superseded as a candidate common law by (4)/(5). Its value is methodological: selected-side and scalar prefix tests cannot give an F27 upper bound.
- Item (5) excludes only one-threshold tilts with constant δ and fixed W density g. Tilts depending on w or on several marks remain open, as the note states.
- References: the Bharadwaj–Rodgers arXiv:2402.11884 Lemma 8 equation numbers and the Perman–Pitman–Yor rule (1.a) were not re-opened by me this run. They are used only as background; the PD factorial identities are proved in-repo (919c549).

## Quantitative gain (or quantified obstruction)

- F27 lower cut: .0001067 → .0010569 (adaptive range charge), about ×10 over 4dfb51e.
- Early-trajectory mass lower bound: 8e−51 → 1.5e−26.
- New obstruction: one-mark tilts cannot serve as common S+C laws (margin ≥ .007 in a single 24-bin test).
- **Costs unchanged:** proved MV+H++ cost 3.244 (3.121 conditional on (MR)/(MR*)); Proposition F 3.008; budget 7/6 at K = 5/3.

## Next action

Put the cut c + 56.15·F27 > .198 into one global dual together with the signed two-bin and 24-bin moment tests. Any candidate selected law must now pass the signed second-moment tests before its F27 is used. Do not seek F27 upper bounds from selected-only interfaces (item 3).
