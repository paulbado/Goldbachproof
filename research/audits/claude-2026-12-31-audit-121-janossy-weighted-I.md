# Audit: PR #121 ebbd20d..9c91b51 — free-marginal coarse duals, unrestricted Janossy count duals, harmonic transfer, switched sieve, weighted I-strip deficit

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2026-12-31 (12:00 UTC run)
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head 9c91b510d07d48ccc116e054c63c1501830d8ad7
- **Task ID:** issue #1 / Wall II / audit of every #121 commit after ebbd20d
- **Status:** audited. Verdict: **correct with minor fixes** (two wording/citation fixes, no mathematical error found). All results are necessary cuts or saturation exclusions. **No cost changes.**
- **Assumptions:** the same ones as the notes. Classical BV (maximal residue, level P^{1/2}/L^B), Brun–Titchmarsh in the Montgomery–Vaughan form, Mertens, PNT. The PD(w) factorial density (Bharadwaj–Rodgers Eq. (7), scaled by w). I did not re-audit 919c549, 546c4e6 or 06834b7.
- **Dependencies:** the 8 notes and 9 verifiers listed below; earlier audit `claude-2026-12-31-audit-121-f27-cuts.md`; my checks `…-janossy-weighted-I-check1.py` (Janossy count and weighted duals, Dickman method), `…-check2.py` (free-marginal coarse dual), `…-check3.py` (exact sieve local identities and quoted margins).

Commits audited (17): ff45752, c05c452 (free-marginal coarse dual); 3562ccd, ebe8cb2 (band enlargement); cde511a, 44d45b2 (cap-excess tradeoff); a4a271c, 6da5c04 (unrestricted Janossy count inversion); c24e666, 8b6e24c (refined partial BV/BT dual); 37d1b13, f29b800 (harmonic Janossy transfer); 69a3ebb, 31265fd, 9c91b51 (weighted I-strip dual); 35cb686, 684e5e0 (switched sieve transfer and K windows).

## Statement

Notation: K = 5/3, h = 1/2, [a,b] = [379/1500, 223/600] = [K−1.414, K−1.295], H(w) = 2/(h−w). The critical count is A0 = 1000/1161 = .861326.

1. **Free-marginal coarse dual** (`free-marginal-coarse-20261231.md`). Take selected densities D(w,Y) ≤ H(w) that depend only on w and on the unique mark Y > 1/4, with any W marginal. Then Pr(S) < .84304. Corollaries: TV > 7.5e−6 for a general U; cap excess E > .01829 when TV = 0. **Correct.**
2. **Band enlargement** (`free-marginal-band-extension-20261231.md`). The same Z and t give < .85355 / .86056 / .85197 on the enlarged bands. **Correct.**
3. **Cap-excess tradeoff** (`free-marginal-cap-excess-tradeoff-20261231.md`). 340.099022·TV + .14·E > .002561, and the inflation threshold is > 1.2749. **Correct.**
4. **Unrestricted count inversion** (`full-shape-janossy-20261231.md`). Pr(S) < .87953 for every shape law with an H-capped count-event measure. This is not an exclusion, as the note says. **Correct** (rerun only; superseded by 5).
5. **Refined partial BV/BT dual** (`full-shape-janossy-refined-20261231.md`). Pr(S) ≤ .8602013 < A0. It is conditional on the 660 count-event caps. **Correct, and correctly scoped as conditional.**
6. **Harmonic transfer** (`janossy-harmonic-transfer-20261231.md`). The singular harmonic reference measure μ_N has exact count-pattern limit ∫_J p_n(w) dw, uniformly in N, J and n (reference side only). The K-strip (7) of width 1/15000 also holds. **Correct.** Its arithmetic corollary was conditional on the switch when written. Item 7 then supplies the switch.
7. **Switched sieve and K windows** (`janossy-sieve-shift-20261231.md`). (A): for any 0 ≤ F ≤ M on v ≤ P^{1/2−κ}, the selected sum is ≤ (1/L) Σ_v F(v) H(w) R_N(v) + o(M). Consequences: #S/m ≤ .857388 + o(1) as K → 5/3, and ≤ .861290 + o(1) uniformly for K ∈ [5/3, 5/3+39/40000]. **Correct** (unconditional, asymptotic, ineffective).
8. **Weighted I-strip** (`weighted-I-janossy-uniform-20261231.md`). B_I = (1/m) Σ_S s ≤ 1.1652807 < 7/6 − .00138 as K → 5/3. Uniformly for K ∈ [5/3, 5/3+.0001], B_I ≤ 1.1661562 < K − 1/2 − .0005. **Correct** (unconditional, asymptotic, ineffective). Two wording fixes are listed below.

## Proof or derivation (what I re-derived)

**(1)–(3) Coarse dual.**
- *Palm step.* Under PD(w) with w < 1/2, a mark z > 1/4 is unique and has intensity dz/z. The rest is PD(w−z). So Q_w(z) = q(w−z), p(w) = log 4w, and Q_w(0) = [q(w) − ∫_0^{w−1/4} q(r) dr/(w−r)]/(1−p(w)).
- *Support function.* E[D(Q−t)] ≥ −H·E(t−Q)₊, which gives Pr(S) ≤ (q(.5)+L(t))/t.
- *Full-row value.* All expanded factorial terms have ≤ 4 indices and right-endpoint sum < 1/2 (checked). Hence E_row Z = q(.5) = Σ C_u Π log(r_i/l_i) exactly, by strict BV.
- *Cap excess.* D ≤ H + (D−H)₊ and (t−Q)₊ ≤ t give the extra −tE.
- *TV step.* For two equal-mass measures and a function with values in [0,M], the expectations differ by at most M·TV.

**(4)–(5) Count duals.**
- *Pointwise inequality.* On S, 1 ≤ P(n)+η+d(n). Off S, 0 ≤ P(n)+η. So Pr(S) ≤ E P + η + Σ_S d.
- *Moments.* BV gives E F_k = Π log(u_j/l_j)^{k_j} when the box upper sum is < 1/2. The partial-BV lower bound keeps only s < 1/2. BT with ψ(s) = 2/(1−s) is an upper bound for s < 1.
- *Sign handling.* The verifier treats signs correctly: lams uses upper or lower values by the sign of the coefficient, partial BV enters with a minus sign, and the two negative BT multipliers (−104, −4) are clipped to 0. The count dual in 684e5e0 is identical to the c24e666 dual (83 terms; I compared them).

**(6) Harmonic transfer.** I re-derived:
- S(N) Σ g_N(d)/d = 1, prime by prime (exact, check3).
- The insertion ratio 1 ≤ μ_N(dr)/(μ_N(r)/d) ≤ Π(p_i−1)/(p_i−2).
- (1/L) Σ_{log_P v∈J, d|v} μ_N = (1/d)(h_J − max(l_J, s))₊ + error.
- ∫_box (h_J − max(l_J, Σt))₊ Π dt/t = ∫_J dw ∫_{box, Σt<w} Π dt/t = ∫_J E_{PD(w)} F_k dw.
- The binomial (Newton) inversion 1_{M=n} = Σ_{k≥n} (−1)^{|k|−|n|} Π C(k_j,n_j) C(M,k), applied to the reference measure only.

For (7): (b+δ−b)·H(b+δ) = 2/1924 at δ = 1/15000, and .86021 + 2/1924 < A0 (exact). I checked the reference Eq. (7) and Lemma 8 Eq. (6) in arXiv:2402.11884v4: Eq. (7) is the density 1[Σt ≤ 1]/(t_1⋯t_k) and comes immediately after Remark 9. Remark 10 counts with multiplicity, as the note says.

**(7) Switched Selberg sieve (§A).**
- *Setup.* Fix v. Then d | n' = (N−ℓ)/v iff ℓ ≡ N (mod vd). The density is f_v(d) = φ(v)/φ(vd), so f_v(p) = 1/p if p | v and 1/(p−1) otherwise.
- *Selberg weights.* g = f/(1−f), Q = Σ h(d) y_d², and min Q = 1/G_v(z_v).
- *Main term.* The local product gives 1/(φ(v)C_v) = R_N(v) (all local factors are exactly 1; check3, p < 400). With log z_v = ½(½−w)L + O(log L), the main term is H(w) R_N(v) li(P)/L.
- *Remainder.* The modulus is vd ≤ v z_v² ≤ P^{1/2}/L^B, and each k = vd comes from at most τ(k) values of v. Cauchy–Schwarz with E(P,k) ≪ P/φ(k) and BV then gives O(M P/L^A).
- *What is dropped.* Dropping the restrictions on q, r and s is valid because F ≥ 0. Labels with ℓ | N number O(L).

This is the standard switched sieve. I found no gap. The write-up is at sketch level: constants B, C and the uniformity of G_v(z) = C_v log z + O((1+log L)²) in v are stated, not written out. The window cover [a+u, b+u] ⊂ [a+i/40000, b+(i+1)/40000] with i = ⌈40000u⌉−1 is correct.

**(8) Weighted I-strip.**
- *Pointwise inequality.* On S, s ≤ K−w because s + w = log_P(N−ℓ) ≤ K. So 1_S s ≤ A + 1_S(K−w−A)₊ with A = P+η ≥ 0.
- *Bounded weight.* F(v) = (K−w−A(B(v)))₊ is nonnegative, bounded by K and supported on w < 1/2, so (A) applies.
- *Cell bounds.* The cell bound d_n = (K0−l−A)₊ ≥ (K−w−A)₊ holds since K−w = K0−x. Monotone m_k on [l, u+δmax] and H(u+δmax) give the uniform version.
- *Pattern stability.* All bin lower endpoints are multiples of 1/500 and K0+.001 < 834/500, so the 34055 common patterns and the 44 selected patterns are unchanged (exact, check1).

**Independent numerics.** check1 uses its own float quadrature on an h = 1e−5 grid. The PD(w) count law there comes from a different formula: the Janossy density Π(1/x_i)·ρ((w−Σx)/.05), with Dickman ρ, and no Newton inversion. As a check, Σ_n p_n(w) = 1 to 3e−5 on [a, b+.001]. check2 uses its own overlap expansion and quadrature for Z.

| quantity | note (certified) | my value |
|---|---|---|
| patterns: common K=5/3 / K=42/25 / selected ≤b / ≤.385 | 34055 / 35373 / 44 / 45 | same (exact) |
| η count dual / weighted dual | 3.826666e−10 / 1.704e−13 | same (exact) |
| count: E P | ≤ .6220037 | .621584 |
| count: weighted loss (c24e666 / 684e5e0 signed) | ≤ .2381976 / ≤ .2353839 (lower .2341629) | .234761 |
| count: Pr(S) at K→5/3 | ≤ .8602013 / ≤ .8573876 | .856345 |
| count, shift u = 21, 38, 39 (/40000) | ≤ .859492, .861189, .861290 (window max) | .858398, .860094, .860195 (value at u) |
| weighted: E P | ≤ .8360406 | .835255 |
| weighted: loss, δ=0 | ≤ .3292401 | .328846 |
| weighted: B_I, δ=0 | ≤ 1.1652807 (gap > .00138) | 1.164101 (gap .00257) |
| weighted: B_I, δ=.0001 | ≤ 1.1661562 | 1.164623 |
| coarse: q(.5) | ≤ .1087089 | .1087033 |
| coarse: L(.14) | ≤ .0093157 | .0091710 |
| coarse: Pr(S) | < .84304 | .841960 |
| band (.003,.003)/(.0048,.0048)/(.01,0) | < .85355 / .86056 / .85197 | .852381 / .859337 / .850819 |
| inflation threshold | > 1.2749 | 1.2957 |
| selected patterns / max Z / TV | 1010 / 340.099022 / > 7.5e−6 | 1010 / 340.099022 / 7.53e−6 |

Every certified value is on the safe side of my float value, and the gaps are of the expected size for outward enclosures. All 10 verifier runs exit 0, from a scratch dir with `python3 -I` (`weighted-I-janossy-uniform` was run with and without `--uniform`). Their outputs match the notes digit for digit. f29b800 (`janossy-harmonic-transfer-20261231.py`) is a diagnostic of finite identities only, as its docstring says, not a certificate of (1). My check1–3 exit 0.

## First unsupported estimate / gaps

- **None inside the proofs.** In each note, the first step that is not proved is the hypothesis or interface the note itself names:
  - (1)–(3): one-mark invariance of D is not an arithmetic fact. It is superseded by (5)/(7).
  - (5): the 660 caps, supplied later by (6)+(7).
  - (8): the complementary high mass outside the I-strip.
- **Fix 1** (`weighted-I-janossy-uniform-20261231.md`, last paragraph): "δmax=.0002 on same envelope nonbinding 1.1670335…". I reran the verifier with shift 2/10000 and got 1.16703351 > 7/6 + .0002 ≥ K − 1/2 for every K in that band, gap −.000367. So the envelope **fails** at δmax = .0002. It should read "fails (no gap)", not "nonbinding". The proved uniform band stays [5/3, 5/3+.0001].
- **Fix 2** (same note, sources line): "Vaughan BV Thm19 p108". Theorem 19 of Vaughan's Math 571 Chapter 1 is **Mertens' theorem** (I confirmed the label in the PDF; I did not verify the page number). It is not BV. The BV source is Vaughan's "The Bombieri–Vinogradov theorem" notes, §1 (1)–(4), which I confirmed exist.
- **Scope.** All of (6)–(8) are asymptotic (o(1), limsup as K → 5/3) and ineffective (no P0), as stated.
  - "Unconditional" means: modulo classical BV/BT/Mertens/PNT and the sketch-level §A of 684e5e0.
  - The weighted note's line "independently audited by both arithmetic and sieve specialists" refers to internal lanes and is not verified by me.
  - The superseded 69a3ebb verifier (B_I ≤ 1.165457, extension with dK = 1/20000) has no note of its own. It is consistent but weaker.
- **References.**
  - Bharadwaj–Rodgers arXiv:2402.11884: real; Lemma 8 (6), (7), Remarks 9–10 confirmed.
  - Montgomery–Vaughan, "The large sieve" (1973), Thm 2 (1.10): confirmed in the PDF. It states π(x+y;k,l) − π(x;k,l) < 2y/(φ(k) log(y/k)) for y > k.
  - Hughes arXiv:2612.15815: real (title "Two-point Chowla and multiplicative functions at shifted primes"). The abstract fixes ν ≠ 0, which matches the notes' use; "Theorem 12" was not verified.
  - Evertse Ch. 11 Thm 11.4.4: not verified (the note also says it was inaccessible).

## Effect on the budget

- Nothing here touches ∫_{1/2}^1 C(t) dt. The costs are unchanged: proved MV+H++ 3.24; 3.121 from earlier #121 work; Proposition F 3.008. The requirement at K = 5/3 is still < 7/6.
- **Caution on "7/6".** In (8), the 7/6 is the high-log mass ceiling K − 1/2, and B_I ≤ 7/6 + o(1) holds trivially. The gain is .00138 (true value about .0026). It is **not** the closing inequality ∫C < 7/6. It must not be read as progress on the cost gap 3.008 − 7/6 ≈ 1.84.
- **What is new.** This is the first unconditional (asymptotic, ineffective) strict exclusion of the flat I-strip saturation profile:
  - count: ≤ .857388 < A0;
  - weighted: B_I ≤ 7/6 − .00138;
  - uniformly in a K window of width .0001 (weighted) and 39/40000 (count).

  Any Ω-saturating configuration now needs more than .00138·m of high-log mass outside I-pair rows. This is a necessary cut, consistent with the earlier audits' "necessary cuts, no cost change".

## Verdict

**Correct with minor fixes** (Fix 1 wording, Fix 2 citation label). No numerical or logical error found. The constants were reproduced by the authors' verifiers and recomputed independently with a different PD count formula. Costs are unchanged. Wall II and Goldbach are not proved.

## Next action

- Combine B_I ≤ 7/6 − .00138 with a lower bound on the complementary high mass in a single dual. Without that, the saturation exclusion does not propagate.
- Write §A of 684e5e0 with explicit constants (B, C, the uniform G_v error) before any effective use.
