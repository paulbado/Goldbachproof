# Average Brun–Titchmarsh for the large residue `N = P^K` (Proposition H)

**Status.** The proof below is complete. Each step uses a standard lemma, cited with its source. It should still be audited
independently before it is quoted as a theorem. It does **not** close Wall II. It raises the exponent of Theorem E
(`wall-exponent.md`) from 0.7210 to **0.7387** at `K = 5/3`. Origin: proposal by I. O. Bado (16 Dec. 2026); written in full here.

Notation: `L = log P`; `n_N(q) = #{ℓ prime, 3 ≤ ℓ ≤ P, ℓ ≡ N (mod q)}`; `e(x) = e^{2πix}`; `ā` is an inverse of `a`, the modulus
being clear from context; `ξ > 0` is small and fixed; `A ≪ P^{o(1)} B` hides divisor functions of integers `≤ P^3`.

## Statement

> **Proposition H.** Fix `ε > 0`, `½ < t < 1` and `λ` with `0 < λ < λ_H(K,t) = min(2(1 − t), (5 − K − 2t)/6)`. Uniformly for
> even `N` with `P^{5/3} ≤ N ≤ P^{2−ε}`, `K = log N / L`, and `Q = P^t`:
>
>     Σ_{Q<q≤2Q, q prime} log q · n_N(q) ≤ (2/λ + o(1)) · P log 2 / L.

`N` is not fixed: only `N ≤ P^2` and `n = N/2` enter, through `τ(n) = P^{o(1)}` and the height `V ≪ N/P`.

## 1. Sieve set-up

*Primes q dividing N.* Here `n_N(q) ≤ 1`, and these `q` contribute at most `log N`. From now on `q ∤ N`.

*The sieve.* Put `D = P^λ`, `z = D^{1/2}`. Since `λ < 1 < 2t`, we have `z < Q`.

Let `W ≥ 1_{[0,1]}` be smooth, supported in `[−δ, 1+δ]`, with `Ŵ(0) = ∫W ≤ 1 + 3δ`. Let `ρ_d` be Selberg's weights: supported on
odd squarefree `d ≤ z`, `ρ_1 = 1`, `|ρ_d| ≤ 1`, and minimizing the quadratic form below. Then
`1_{(ℓ, Π_odd(z)) = 1} ≤ (Σ_{d|ℓ} ρ_d)²`, and every prime `ℓ > z` is odd and coprime to `Π_odd(z)`. Hence

    n_N(q) ≤ z + Σ_{d₁,d₂} ρ_{d₁}ρ_{d₂} A_{[d₁,d₂], q},     A_{d,q} = Σ_{ℓ odd, d | ℓ, ℓ ≡ N (q)} W(ℓ/P).

Put `α_d = Σ_{[d₁,d₂]=d} ρ_{d₁}ρ_{d₂}`. Then `α_d` is supported on odd squarefree `d ≤ D` and `|α_d| ≤ 3^{ω(d)}`. For prime
`q > z`, `(d, q) = 1`.

*Poisson.* The conditions `ℓ ≡ 1 (2)`, `ℓ ≡ 0 (d)`, `ℓ ≡ N (q)` define one class `c` modulo `r = 2dq`. By CRT,
`c/r ≡ 1/2 + n d̄/q (mod 1)`, where `d̄` is the inverse of `d` mod `q`. Poisson summation gives

    A_{d,q} = (P/2dq) Σ_{h∈ℤ} (−1)^h Ŵ(hP/2dq) e(h n d̄ / q).

The term `h = 0` gives `P Ŵ(0)/(2dq)`.

*Main term.* By the defining property of Selberg's weights (Halberstam–Richert, *Sieve Methods*, Thm 3.2; Friedlander–Iwaniec,
*Opera de Cribro*, §7.2),

    Σ ρ_{d₁}ρ_{d₂}/[d₁,d₂] = 1/G(z),     G(z) = Σ_{d≤z, d odd} μ²(d)/φ(d) = ½ log z + O(1).

So the main term for `q` is `P Ŵ(0)/(2q G(z)) = (2Ŵ(0)/λ)(1 + O(1/L)) P/(qL)`. By Mertens, summing `log q` times this over
primes `q ∈ (Q, 2Q]` gives `(2Ŵ(0)/λ + o(1)) P log 2/L`. Letting `δ → 0` yields the stated constant.

*Trivial pieces.* The term `z` contributes `≤ 2Q L z ≪ P^{t+λ/2}L`. This is `o(P/L)` because `λ < 2(1 − t)`.

It remains to show

    R := Σ_{q~Q prime} log q Σ_{d≤D} α_d (P/2dq) Σ_{h≠0} (−1)^h Ŵ(hP/2dq) e(h n d̄/q)  ≪  P^{1−η}

for some `η > 0`.

## 2. Truncation and separation of variables

Split `d` into dyadic blocks `d ~ E` with `E ≤ D`, and `h` into dyadic blocks `|h| ~ H'`. Since `Ŵ(y) ≪_A |y|^{−A}`, the blocks
with `H' > H := 4EQ P^{ξ−1}` contribute `O(P^{−100})`. In particular, every block with `EQ ≤ P^{1−ξ}/4` is negligible.

On a remaining block, `f(h,d,q) = (P/2dq)·Ŵ(hP/2dq)` is the restriction of a smooth function on `[H',4H']×[E/2,4E]×[Q/2,4Q]`. It
satisfies `x_i^j ∂_{x_i}^j f ≪_j (P/EQ)·P^{jξ}`, because `y^j Ŵ^{(j)}(y) ≪_j 1`. Mellin inversion in the three variables
(e.g. Iwaniec–Kowalski, §§1.4–1.5, with a smooth dyadic partition) gives

    f(h,d,q) = ∫_{|u|≤P^{2ξ}} c(u) h^{iu₁} d^{iu₂} q^{iu₃} du + O(P^{−100}),     ∫|c(u)| du ≪ (P/EQ) P^{O(ξ)}.

The twists `h^{iu₁}`, `d^{iu₂}`, `q^{iu₃}` are absorbed into coefficients bounded by `P^{o(1)}`. Hence the block is bounded by
`(P/EQ) P^{O(ξ)} sup |T|`, where

    T = Σ_{q~Q} β_q Σ_{d~E} a_d Σ_{0<|h|≤H} ν_h e(h n d̄/q),

with `β_q` supported on primes, `|β_q| ≤ L`, `|a_d| ≤ 3^{ω(d)}` and `|ν_h| ≤ 1`.

## 3. Cauchy–Schwarz on q, and reciprocity

Fix a smooth `w ≥ 0` with `w ≥ 1` on `[1,2]` and `supp w ⊂ [1/2,3]`. For every integer `q`, put
`X_q = Σ_{d~E,(d,q)=1} a_d Σ_h ν_h e(h n d̄/q)`. For primes `q ~ Q` this is the inner sum of `T`, so

    |T|² ≤ (Σ_q |β_q|²) · Σ_{q∈ℤ} w(q/Q)|X_q|² ≪ Q L² · Σ_{d₁,d₂,h₁,h₂} |a a ν ν| · |Σ_{(q,d₁d₂)=1} w(q/Q) e(n(h₁d̄₁ − h₂d̄₂)/q)|.

Write `g = (d₁,d₂)`, `d₁ = gu`, `d₂ = gv`, `m = guv`, `k = h₁v − h₂u`. Because the `d`'s are squarefree, `g, u, v` are
pairwise coprime, and `h₁d̄₁ − h₂d̄₂ ≡ k m̄ (mod q)`. For `(m, q) = 1`, additive reciprocity `m̄/q + q̄/m ≡ 1/(mq) (mod 1)` gives

    e(nk m̄/q) = e(−nk q̄/m) · e(B/q),     B = nk/m.

*Height.* Here `u, v ∈ (E/g, 2E/g]` and `|k| ≤ 8HE/g`, while `m ≥ E²/g`. So `|B|/Q ≤ 4nH/(EQ) = 16 n P^{ξ−1}`. Hence
`V := 1 + |B|/Q ≪ P^{K−1+ξ}`, uniformly.

## 4. Completion lemma

> **Lemma C.** Let `m ≥ 1`, `A ∈ ℤ`, `B ∈ ℝ`, `V = 1 + |B|/Q`. Then
> `S = Σ_{(q,m)=1} w(q/Q) e(A q̄/m + B/q)` satisfies
> `S ≪ P^{ξ} τ(m) (A,m)^{1/2} (Q/√(mV) + √(mV))` if `A ≠ 0`, and `S ≪ Q` if `A = 0`.

*Proof.* Group `q` by its class `a` mod `m`, and apply Poisson to each class:
`S = m^{−1} Σ_{j∈ℤ} f̂(j/m) S(A, j; m)`, with `f(x) = w(x/Q)e(B/x)` and `f̂(y) = Q∫w(u) e(B/(Qu) − Qyu) du`.

- *Size of `f̂`.* The phase has `|φ''| ≍ |B|/Q` on `supp w`. The second-derivative test (Titchmarsh, Lemma 4.5, with partial
  summation for `w`) gives `f̂ ≪ Q V^{−1/2}`.
- *Decay of `f̂`.* If `|Qy| ≥ 8(V + P^{ξ})`, then `|φ'| ≥ |Qy|/2` and `φ^{(i)} ≪ V`. Integration by parts (Blomer–Khan–Young,
  Lemma 8.1) gives `f̂ ≪ P^{−100}`.
- *Number of frequencies.* So only `|j| ≤ J = 8m(V + P^ξ)/Q` matter.
- *Exponential sums.* For `j ≠ 0`, the Weil–Estermann bound gives `|S(A,j;m)| ≤ τ(m)(A,j,m)^{1/2} m^{1/2}`. For `j = 0`, `S(A,0;m)` is
  a Ramanujan sum, bounded by `(A,m)`.

Altogether,
`S ≪ m^{−1}QV^{−1/2}[(A,m) + (1 + J)τ(m)(A,m)^{1/2}m^{1/2}] + P^{−90}`. When `A ≠ 0`, `(A,m)/m ≤ ((A,m)/m)^{1/2}`. This gives the
claim. `□`

## 5. Summing the gcd factors

Apply Lemma C with `A = −nk`.

*Diagonal `k = 0`.* Then `h₁ = us`, `h₂ = vs`. The number of tuples is
`≪ Σ_g Σ_{u,v≍E/g} Hg/E ≪ EH log E`, and their contribution is `≪ QEH log E`.

*Off-diagonal `k ≠ 0`.* We have `(nk, m) ≤ (n,g)(n,u)(n,v) · g · (h₁,u)(h₂,v)`, because `(k,u) = (h₁,u)`, `(k,v) = (h₂,v)` and
`(k,g) ≤ g`. We use `Σ_{|h|≤2H} (h,u)^{1/2} ≤ 4Hτ(u)` and `Σ_{u≤U} (n,u)^{1/2} ≤ Uτ(n)`.

- *Term `Q/√(mV) ≤ Q/√(guv)`.*

      Q Σ_g (n,g)^{1/2} [Σ_u (n,u)^{1/2} u^{−1/2} · 4Hτ(u)]² ≪ P^{o(1)} Q Σ_g (n,g)^{1/2} H² E/g ≪ P^{o(1)} QEH².

- *Term `√(mV)`.*

      V^{1/2} Σ_g g (n,g)^{1/2} [Σ_u u^{1/2}(n,u)^{1/2} · 4Hτ(u)]² ≪ P^{o(1)} V^{1/2} Σ_g g (n,g)^{1/2} H²(E/g)³ ≪ P^{o(1)} E³H² V^{1/2}.

Therefore `|T|² ≪ P^{o(1)+O(ξ)} Q (QEH² + E³H²V^{1/2})`.

## 6. Conclusion

Use `H = 4EQP^{ξ−1}` and `V ≪ P^{K−1+ξ}`. Each block contributes

    (P/EQ) P^{O(ξ)} Q^{1/2} H (QE + E³V^{1/2})^{1/2}  ≪  P^{O(ξ)} (Q E^{1/2} + Q^{1/2} E^{3/2} P^{(K−1)/4}).

With `E ≤ P^λ` and `Q = P^t`, both exponents are `< 1` exactly when `t + λ/2 < 1` and `t/2 + 3λ/2 + (K−1)/4 < 1`, i.e.
`λ < λ_H(K,t)`.

Take `ξ` small in terms of the margin `λ_H − λ`. There are `O(L²)` blocks, so `R ≪ P^{1−η}`. Together with §1 this proves the
proposition. `□`

## Consequence for Theorem E

Take `C(t) = min(2/(1−t), 2/λ_H(K,t))`, and on `t ≤ 2/3` also Iwaniec's `8/(6 − 7t)`. Its range of validity is still to be
confirmed in the 1982 paper; it equals Montgomery–Vaughan at `t = 2/3`. Solving `½ + ∫_{1/2}^{θ} C = K` gives:

| profile at `K = 5/3` | `θ*` |
|---|---|
| Montgomery–Vaughan (Theorem E) | 0.7210 |
| + Iwaniec | 0.7336 |
| + Proposition H | **0.7387** |
| + Proposition H′ (profile `λ_A`, §7) | **0.7486** |
| Hooley 6/(2 − t), if transferable | 0.7651 |
| Wall II | 1 |

The proposition beats `1 − t` exactly for `t > (K+1)/4` (= 2/3 at `K = 5/3`).

## Open points

1. Independent audit, especially of §2 (Mellin separation: constants, plus the `O(L)` dyadic blocks in `h`) and of the Selberg
   main term.
2. The range of Iwaniec's constant `8/(6 − 7t)`.
3. Proposition H′ (§7): write it in full with the same care as H.
4. The loss `P^{(K−1)/4}` comes from the reciprocal phase. Averaging Kloosterman sums over `m` with spectral methods
   (Deshouillers–Iwaniec) is the natural way to remove it.

## 7. Proposition H′: van der Corput differencing before completion (profile `λ_A`)

**Status: argument audited, consistent; same technical caveats as H (Mellin separation, sieve coefficients).**
Origin: continuation sent by I. O. Bado.

    λ_A(K,t) = min( 4(1−t)/3, (4 − 3t)/5, (13 − K − 9t)/14 ).

**Argument.**
1. *Weyl–van der Corput differencing.* For `S(m,k)` as in §3 and `1 ≤ R ≤ Q`:
   `|S|² ≪ Q²/R + (Q/R) Σ_{1≤a≤R} |S_a|`.
2. *Shape of the differenced sum.*
   - The modular phase of `S_a` is `nk(1/X − 1/(X+a))/m`. For a prime `p | m` with `p ∤ nka`, this rational function has two
     simple poles. Weil's bound for rational additive sums, plus a linear term from completion, gives `≪ √p` per prime. By CRT,
     the loss is `C^{ω(m)}`; primes `p | a` cost an extra `√((a,m))`.
   - The archimedean height drops to `V_a ≤ 1 + P^{K−1} a/Q`.
3. *Bound for `S_a`.* Completion gives `|S_a| ≪ P^{o(1)} √((nk,m)(a,m)) (Q/√m + √(m V_a))`. We use
   `Σ_{a≤R} √((a,m)) ≤ Rτ(m)`.
4. *Summing over tuples.* Over the `≍ E²H²` tuples `(d₁,d₂,h₁,h₂)`, with the gcd sums of §5:
   `Σ|S|² ≪ P^{o(1)} (E²H²Q²/R + Q²EH² + QE³H² V_R^{1/2})`. Then Cauchy–Schwarz gives `Σ|S| ≤ EH (Σ|S|²)^{1/2}`.
5. *Back to `T`.* We have `|T|² ≪ Q Σ|S|`. With the factor `P/EQ` and `H = EQP^{ξ−1}`, the block contributes
   `≪ P^{O(ξ)} (EQ R^{−1/4} + E^{3/4} Q + E^{5/4} Q^{3/4} V_R^{1/8})`. I re-derived this.
6. *Choice of `R`.* Take `R = P^r` with `r` just above `4(λ + t − 1)`. Then:
   - the second term requires `λ < 4(1 − t)/3`;
   - the third term, in the case `K − 1 + r ≥ t`, requires `λ < (13 − K − 9t)/14`;
   - in every case the third term requires `λ < (4 − 3t)/5`;
   - `R ≤ Q` requires `λ ≤ (4 − 3t)/4`, which is weaker than the previous condition.

**Comparison.** The second term `E^{3/4}Q` is worse than `QE^{1/2}` in H, because of the extra Cauchy–Schwarz. That is why H′
helps only where the reciprocal phase dominates. At `K = 5/3`, H′ beats both H and `1 − t` for `0.6 ≤ t ≤ 0.777`.

**Threshold.** Taking `C = 2/max(1 − t, λ_H, λ_A)`, with Iwaniec on `t ≤ 2/3`, I obtain **θ*(5/3) ≈ 0.7486**. The value
0.746183 given in the proposal corresponds to a less favourable combination of the profiles.

**Remaining obstruction.** The term `E^{5/4}Q^{3/4}V^{1/8}` comes from applying Weil's bound to each composite modulus
`m = guv` separately. The next gain must come from cancellation on average over `m` (Kloosterman/spectral methods), not from
further differencing steps.

## 8. Proposition H⁺: exact zero frequency and the size of `k` (profile `λ_{H⁺}`)

**Status: audited, correct.** It is a strict improvement of H for `t > (K+7)/10` (≈ 0.867 at `K = 5/3`). It does not change
`θ*`, which is ≈ 0.749 and lies below that range. Origin: proposal by I. O. Bado.

    λ_{H⁺}(K,t) = min( (5/2)(1 − t), (5 − K − 2t)/6 ).

**Three refinements, checked.**

1. **Lemma C⁺.** Keep the `j = 0` term of Lemma C as an exact Ramanujan sum, `|c_m(A)| ≤ (A,m)`. Bound the number of
   frequencies `j ≠ 0` by `O(mVP^ξ/Q)`; there are none if this is `< 1`. This gives, for `V ≥ 1`,

       S ≪ P^{O(ξ)} τ(m) ( Q(A,m)/m + √(mV(A,m)) ).

   This follows directly from the proof of Lemma C. It is stronger, because `(A,m)/m ≤ ((A,m)/m)^{1/2}`.

2. **Size of `k`.** For `k ≠ 0`, `(k,g) ≤ min(g, |k|) ≤ min(g, 8HE/g)`. Then, with the gcd sums of §5,

       Σ_{k≠0} (nk,m)/m ≪ P^{o(1)} H² Σ_{g≤2E} (n,g) min(1, HE/g²) ≪ P^{o(1)} H² (HE)^{1/2}.

   The diagonal `k = 0` still contributes `≪ QEH log E` (§5).

3. **Small primes of the sieve.** Replace the term `z` per modulus by
   `Σ_{ℓ≤z} Σ_{q | N−ℓ, q~Q} log q ≤ z log N`. This removes the condition `λ < 2(1 − t)` that came from §1.

**Block bound (re-derived).** The block contributes

    P^{O(ξ)} ( P^{1/2}Q^{1/2} + Q E^{1/2} (Q/P)^{1/4} + E^{3/2} Q^{1/2} P^{(K−1)/4} ).

- The first term (diagonal) is always `< P`.
- The second is `< P` iff `λ < (5/2)(1 − t)`.
- The third is unchanged.

**Strategic remark (correct).** Even with the third term removed, say by spectral methods, the profile stays
`λ ≤ (5/2)(1 − t)`, and `C(t) = 4/(5(1 − t))` still has a divergent integral at `t → 1`. Closing therefore also requires a
different dispersion architecture: the losses from Cauchy–Schwarz and from the diagonal must be overcome, not only Weil's bound
improved. Note that Lemma C⁺ does not improve H′: there, the zero frequency of `S_a` is a sum of a rational function with two
poles, which is `≍ √p` and not a Ramanujan sum.

| Proposition | Profile | Status |
|---|---|---|
| H | `λ_H` | complete proof (§§1–6), independent audit to do |
| H′ | `λ_A` | audited, same caveats |
| H⁺ | `λ_{H⁺}` | audited (§8) |
| H⁺⁺ | `(5 − K − 2t)/6`, non-degenerate as `t → 1` | audited (§9); **independent referee audit: correct, cosmetic fixes only**; written up as Theorem `thm:hpp` of the paper |
| H‴ | `min((4−3t)/5, (13−K−9t)/14, (12−10t)/13)` | audited (§10) |
| reduction of the full-range cost from 3.07 to < 7/6 | — | open |

## 9. Proposition H⁺⁺: the zero frequency oscillates, so the level no longer degenerates

**Status: audited, correct within the framework of §§1–6.** The caveats are the same: Mellin separation and the Selberg
coefficients. Origin: proposal by I. O. Bado.

    λ_{H⁺⁺}(K,t) = (5 − K − 2t)/6,     limit as t → 1⁻: (3 − K)/6  (= 2/9 at K = 5/3).

**Argument, checked.**

1. **The zero frequency is negligible off the diagonal.** In Lemma C, `f̂(0) = Q∫w(u) e(B/(Qu)) du`. The phase has derivative
   `≍ |B|/Q` and no stationary point, so `f̂(0) ≪_A Q(1 + |B|/Q)^{−A}`. For `k ≠ 0` and `m ≤ 4E²`,
   `|B|/Q ≥ n/(4E²Q) ≫ P^{K−2λ−t}`. This is a positive power whenever `2λ + t < K`. The condition is implied by
   `λ < (5 − K − 2t)/6`, since `5 + t < 4K` for `K ≥ 5/3`.

   *The large residue is essential here.* At `K = 1`, the condition `2λ + t < 1` would be worse than the trivial bound. So this
   gain does not transfer to the classical shifted-prime problem, and there is no conflict with the 0.679 record.

2. **Averaging the gcd over the frequencies.** We have `Σ_{1≤j≤J} √((a,j,m)) ≤ Σ_{d|(a,m)} √d ⌊J/d⌋ ≤ Jτ(m)`. Hence, off the
   diagonal, `|S(m,k)| ≪ P^{o(1)+O(ξ)} √(mV)`, and no factor `(nk,m)` remains.

3. **Block bound (re-derived).** The diagonal gives `QEH log E`. The off-diagonal terms give
   `≤ E²H² · 2E · V^{1/2} = E³H²V^{1/2}`. Hence
   `R(E,Q) ≪ P^{O(ξ)} (P^{1/2}Q^{1/2} + E^{3/2}Q^{1/2}P^{(K−1)/4})`. The only condition is `λ < (5 − K − 2t)/6`.
   The small sieve primes are handled as in §8.

**Consequences (recomputed).**
- `θ*(5/3)` stays at **0.7486009…**: H⁺⁺ coincides with H on `t ≤ (K+7)/10`.
- For the first time, the constant `C(t) = 2/max(1 − t, λ_A, λ_{H⁺⁺})`, with Iwaniec on `t ≤ 2/3`, is **integrable up to
  `t = 1`**. Its total cost `∫_{1/2}^{1} C(t) dt` compares with the closing budget `K − ½` as follows:

| `K` | cost `∫_{1/2}^{1} C` | budget `K − ½` | ratio | `C(1⁻) = 12/(3−K)` |
|---|---|---|---|---|
| 5/3 | 3.0784 | 1.1667 | 2.64 | 9.0 |
| 1.75 | 3.1880 | 1.25 | 2.55 | 9.6 |
| 1.85 | 3.3298 | 1.35 | 2.47 | 10.4 |
| 1.95 | 3.4849 | 1.45 | 2.40 | 11.4 |

Closing Wall II by this route now requires dividing the whole-range cost by about 2.4–2.6. The truth would be `C ≡ 1`, i.e. a
cost of `½`. What remains is a *quantitative* gap, no longer a divergence. The limiting term is `E^{3/2}Q^{1/2}P^{(K−1)/4}`: Weil's
bound applied to each `m` separately, with the archimedean height `V ≍ N/P`. This is exactly where an average over `m`
(Kloosterman / spectral methods) or a van der Corput differencing (as in H′) must act on the whole range.

## 10. Proposition H‴: determinant lemma and the zero frequency after differencing

**Status: audited, correct** (same caveats as H, H′). Origin: proposal by I. O. Bado.

    λ_{H‴}(K,t) = min{ (4 − 3t)/5, (13 − K − 9t)/14, (12 − 10t)/13 }.

The constraint `4(1 − t)/3` of H′ is replaced by `(12 − 10t)/13`.

**Determinant lemma (checked).** Fix `g` and `k ≠ 0`, with `u, v ≍ U = E/g` and `0 < |h_i| ≤ H`. Then

    Σ_{h₁v − h₂u = k} √((nk,m))/√m ≪ H P^{o(1)}.

*Proof.* Put `x = h₁v`, `y = h₂u = x − k`. For each `x`, at most `τ(x)τ(y)` tuples correspond.

- *Common factors with `k`.* `(k,u) = (h₁,u)` and `(k,v) = (h₂,v)` both divide `x`. Since `uv` is squarefree,
  `(k,uv) | (k,x)`.
- *Common factors with `n`.* Let `n₀` be `n` with the primes of `k` removed. Then `(nk,uv) = (k,uv)(n₀,uv)` and
  `(n₀,u)(n₀,v) ≤ (n₀,y)(n₀,x)`.
- *Summing over `x`.* By AM–GM, divisor expansion and `(k,n₀) = 1`,
  `Σ_{0<|x|≤X} √((k,x)) (n₀,x) ≤ X τ(n₀) Σ_{a|k} a^{−1/2}`. The same bound holds for `y`, since `(k,y) = (k,x)`.

Take `X ≍ UH` and divide by `√(uv) ≍ U`. `□`

**Zero frequency after differencing (checked).**
1. *Phase.* The archimedean phase of `S_a` is `B(1/x − 1/(x+a))`. It has height `V_a ≍ N|k|a/(mQ²)` and is monotone without
   a stationary point. Hence `f̂_a(0) ≪_A Q(1 + V_a)^{−A}`.
2. *Average over the shifts.* Over `a ≤ R`, this gives `Q√((nk,m))/√m · min(1, Y/R)`, with `Y = mQ²/(N|k|)`.
3. *Sum over tuples.* With `m ≍ E²/g`, the determinant lemma and `Σ_k min(1, Y₁/|k|) ≪ Y₁ log P`, the sum over the tuples with
   `k ≠ 0` is `≪ P^{o(1)} HE²Q³/(NR)`.

Compared with H′, the term `E^{3/4}Q` gains the factor `min(1, PQ/(NR))^{1/4}`.

**Block bound and optimisation (re-derived).** Each block is bounded by

    P^{O(ξ)} [ P^{1/2}Q^{1/2} + EQ/R^{1/4} + E^{3/4}Q·min(1, PQ/(NR))^{1/4} + E^{5/4}Q^{3/4}(1 + NR/(PQ))^{1/8} ].

This requires:
- `r > 4(λ+t−1)` and `r > 3λ + 5t − K − 3`;
- `10λ + 6t < 8`;
- `10λ + 5t + K + r < 9`.

Eliminating `r` gives exactly `λ_{H‴}`. The side conditions `r < t` and `r ≥ 0` are weaker.

**Numbers (recomputed, K = 5/3).** The best level improves on `0.75 < t < 0.82`, for example 0.3067 → 0.3145 at `t = 0.77`. The
full-range cost goes from 3.07844735 to **3.06933431**; the budget is 7/6. `θ*` is unchanged (0.7486009…).

**Assessment.** The elementary gains of this architecture are essentially exhausted: H, H′, H⁺, H⁺⁺ and H‴ together bring the
cost to 3.07, still 2.6 times the budget. The next step has to be a *signed* average of Kloosterman sums over the moduli
`m = guv`. Sums of Kloosterman sums (Deshouillers–Iwaniec) or the spectral large sieve (Pascadi) must enter before Weil's bound
is applied to each modulus and before the successive Cauchy–Schwarz steps. The determinant lemma is the natural way to group the
coefficients for that.

## 11. Signed dispersion coefficients (Proposition J) and the size of the missing cancellation

**Status: Proposition J audited (correct). Section on the needed savings: conditional computations, re-done.** Origin: proposal
by I. O. Bado.

**Proposition J.** Define `B_{m,k} = Σ_{[d₁,d₂]=m, h₁v−h₂u=k} α_{d₁}ᾱ_{d₂}ν_{h₁}ν̄_{h₂}`. On `m ≍ M`:

    |B_{m,k}| ≪ P^{o(1)}(1 + HE/M),     Σ_{m~M, k≠0} |B_{m,k}|² ≪ P^{o(1)} E²H²(1 + HE/M).

*Proof, checked.*
- For fixed `(g,u,v)`, the solutions of `h₁v − h₂u = k` are `(h₁ + us, h₂ + vs)`, so there are `≤ 1 + 2H/u ≍ 1 + Hg/E` of
  them.
- We have `g = d₁d₂/m ≍ E²/M`.
- There are at most `3^{ω(m)}` pairs `(d₁,d₂)` with `[d₁,d₂] = m`.
- The ℓ² bound follows from `Σ|B| ≤ E²H²`.

**Kuznetsov shape (checked).** After completion, `𝓑 = Σ_{m,k,j} (B_{m,k}/m) S(−nk, j; m) 𝒲_{m,k,j}`. The weight depends on
`Z = 4π√(n|kj|)/m` through `x₀∫w(x₀u/Q) exp(i sgn(k) Z(u + 1/u)/2) du`, which is the Bessel transform of Kuznetsov's formula with
modulus `c = m`. The obstruction is that `B_{m,k}` depends on the modulus `m` itself, whereas Kuznetsov and Deshouillers–Iwaniec
need coefficients on the arguments `(a, b)`, or smooth or factorable weights in `c`. Pascadi's Theorem 4.1 (level-dependent
phases) allows some dependence on `c`, under precise conditions that remain to be checked here.

**Required saving (recomputed).** A saving `P^{−δ}` on `𝓑` gives the level `λ_δ = (5 − K − 2t + 2δ)/6`, capped at 1.
At `K = 5/3`:

| δ | 0 | 0.5 | 1 | 1.5 | 2 |
|---|---|---|---|---|---|
| cost `∫_{1/2}^{1} C` | 3.0693 | 2.1297 | 1.5742 | 1.2458 | 1.0400 |

The cost equals the budget 7/6 at **δ* = 1.66286**.

**Square-root cancellation is not enough.** Square-root cancellation over the `E²H²` tuples would give `|𝓑| ≪ E²H P^{(K−1)/2}`.
The block bound becomes `P^{1/2}E^{1/2}P^{(K−1)/4}`, hence `λ < (3 − K)/2 = 2/3`, a cost of about 1.5, still above 7/6.

**Structural limit of the sieve route.** The Selberg upper bound sieve at level `P^λ` gives the constant `2/λ ≥ 2`, which is the
parity barrier, even at `λ = 1`. The condition `∫_{1/2}^{1} 2/λ(t) dt < K − ½` therefore forces a mean level close to 1:
- with a constant level, `λ > 1/(K − ½) = 6/7 ≈ 0.857` at `K = 5/3`;
- the minimal possible cost is 1, against a budget of 7/6.

So the sieve route can close Wall II only with Elliott–Halberstam-type information (level ≈ 0.86 to 1, for every modulus scale
`t`), consistent with Corollary EH. The margin above the parity limit is only 7/6 versus 1.

**Remark on first bad families (correct).** If `(P, N)` is the first bad family and `p′` is the prime preceding `P`, then
`(p′, N)` is not bad. Since no row is prime, some row has a prime factor `r ≥ p′` with `r < P`, i.e. `r = p′`. A first bad family
is therefore never `θ`-bad for `θ < 1`. Theorem E measures the distribution; it is not a structural step towards first families.

## 12. Spectral methods on the signed coefficients `B_{m,k}`: what they can and cannot do

**Independent audit of H⁺⁺ (16 Dec. 2026).** A separate referee pass, which had not seen the derivation, re-derived every step.
- CRT phase: checked on 2000 random cases.
- Truncation, separation, Cauchy–Schwarz, reciprocity, height `V`, zero frequency, gcd averaging, block bound: all re-derived.
- Selberg normalisation: `G(z) − ½ log z ≈ 0.840` numerically.
- Small primes: checked.
- Toy computation at `P = 10⁶`: the true ratio is 1.06–1.11 against the bound 6–10.

Verdict: **correct**, with constant-level fixes only (`|h| ≤ 2H`, `V ≤ 32nP^{ξ−1}`, and `V ≥ P^ξ` stated off the diagonal). The
paper's Theorem `thm:hpp` already uses these constants. Its separation of variables (Lemma `lem:sep`) uses Fourier inversion
in logarithmic variables with `∫|γ| ≪ 1`, so it has no `P^ξ` loss.

**Pascadi, *Sums of Kloosterman fractions and applications* (arXiv:2611.34917).**
- Theorem 1.1: for arbitrary `α, β` and `|a| ≪ N^{4/3}`, `Σ_{m,n≤N} α_m β_n e(a m̄/n) ≪ ‖α‖‖β‖N^{11/12+o(1)}`.
- Theorem 1.2: the trilinear version with `a ≤ A ≪ N^{1/14}`.
- Theorem 4.1: a large sieve over exceptional Maass forms, averaged over levels.

*Obstruction 1 (size of the multiplier).* In our sums the multiplier is `a = hn`, with `n ≍ P^K`. The variables have size
`≤ P^t ≤ P`. The condition `|a| ≪ N^{4/3}` would need `K + λ + t − 1 ≤ 4t/3`, which is false for every `K ≥ 5/3`. The ratio
`NH/(EQ) = P^{K−1}` measures the excess. This is the same large-residue effect that, in H⁺⁺, *helps* the zero frequency.

*Obstruction 2 (Kuznetsov regime).* After reciprocity and completion, the sums are
`Σ_{m,k,j} (B_{m,k}/m) S(−nk, j; m) 𝒲`, with Bessel parameter `Z = 4π√(n|kj|)/m`. At the relevant frequencies
`|j| ≍ n|k|/Q²`, one has `Z ≍ n|k|/(mQ) ≍ V ≍ P^{K−1}`, which is large. In that regime the Kuznetsov transform concentrates on
spectral parameters `≍ Z`, and the Deshouillers–Iwaniec bounds give no saving over Weil. In addition, `B_{m,k}` depends on the
modulus `m`, whereas Deshouillers–Iwaniec require coefficients on the arguments and a smooth weight in the modulus.

**The usable structure: well-factorable sieve weights.** The coefficients `α_d` come from the sieve. Iwaniec's linear sieve
weights (Rosser–Iwaniec) are *well-factorable*: for every factorization `D = RS`, they split as a bounded number of
convolutions `γ * δ` with `γ` supported on `r ≤ R` and `δ` on `s ≤ S`. Their upper-bound constant at level `D` is the same
`2/λ` as Selberg's, since `F(s) = 2e^γ/s` for `s ≤ 3`. This is the mechanism by which Bombieri–Friedlander–Iwaniec and Fouvry
pass the level `1/2` for a fixed residue.

In our setting it allows a different arrangement: put `r` with the modulus `q` (moduli `qr`, smooth in `q` after
Cauchy–Schwarz), and keep `s` outside. This changes the shapes of the Kloosterman sums before Weil is applied, and it is the
concrete next step. **Not done yet; no gain is claimed.**
