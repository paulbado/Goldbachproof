# Mur II — sharp uniform harmonic rate via positive random-divisor convolution

- **Author (lane):** ChatGPT coordinator / PI Idriss Olivier Bado.
- **Date:** 31 Dec 2026, 15 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source #121 head 928c4c89bade6d8b8fa6cd81457f221982afc153.
- **Task ID:** issue #1 / #121, effectivity of reference and cofactor switch.
- **Status:** proved elementary uniform discrepancy lemma with explicit constant and optimal order; strengthened effective switch uses previous effective BV. No Wall II closure.
- **Assumptions:** effective Mertens, R.C. Vaughan, Math 571 Chapter 1, Theorem 19 p.108, proof pp.110–113, https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf (reopened, log-weighted and unweighted reciprocal primes). Elementary harmonic series, positive convolution, Markov. For actual sieve only: effective BV with exact exceptional twist of 9579bb126cc2ab3cf62790a9f41285bf23b82d4f.
- **Dependencies:** 37d1b130aa6e6f94457ca700e03f39eeddb01f36 §§1–3, 684e5e00edcd5842667636b36d8ff0427ee56bad, 28ecce259, 9579bb126. No mobile shifted-prime theorem.

## Statement

For P≥3, even positive N≤P², L=log P, U=1+log L, let C2=∏_{p>2}(1−1/(p−1)^2), S_N=2C2 ∏_{p>2,p|N}(p−1)/(p−2), R_N(v)=(S_N/v)1_{(v,N)=1}∏_{p>2,p|v}(p−1)/(p−2). Set E_N=Σ_{p>2,p|N} p log p/(p−1)^2. For ALL real Y≥1,
```
 log Y−9 ≤ Σ_{v≤Y}R_N(v) ≤ log Y+4 E_N+36.             (A)
```
Uniform effective discrepancy O(U) replaces O(U³), optimal in order. Moreover the finite Selberg denominator of 684e5e00 has
```
 G_v(z)=C_v[log z+γ+B_N+D_v]+O_eff(U² z^(−1/(4U))),
 B_N=Σ_{p|N}log p/(p−1), D_v=Σ_{p|v}log p/[p(p−1)].    (B)
```
Here v odd, (v,N)=1, z≥1, C_v=∏(1+g(p))(1−1/p), g(p) as in switched sieve. Consequently the effective arbitrary-weight switch error of 9579bb1 improves from O_eff,κ(M U³/L) to O_eff,κ(M U/L). Reference Janossy error also improves to O_eff(U/L+LP^(−ε)). No change to the limiting mass budget.

## Proof or derivation

### 1. Universal reference bound

R_2(v)=2C2/v times Σ_{d|v}h(d) with squarefree h(2)=−1, h(p)=1/(p−2) at odd p. S_2 Σ h(d)/d=1. Exact products give S_2 Σ |h(d)|/d=3 and
```
 S_2 Σ |h(d)|log d/d
 =3[log 2/3+Σ_{p>2}log p/(p−1)^2] ≤3+4log 2.
```
The prime sum is bounded by Σ_{j≥2}(log 2+log j)/j²≤∫_1^∞(log 2+log x)x^(−2) dx=1+log 2, using decrease at x≥1. For real Y≥1, H_floor(Y/d)−log(Y/d) lies in [0,1] when d≤Y. Extend the log Y coefficient to the full product; omitted log Y≤log d for d>Y. The log d sum for d≤Y and tail together cost at most the absolute log moment. Therefore with t=log Y, F_N(t):=Σ_{log v≤t}R_N(v) (zero for t<0), |F_2(t)−t|≤6+4log 2<9 for t≥0.

### 2. Exact positive deconvolution

For each odd p|N take independent integer J_p≥0 with Pr(J_p=0)=(p−2)/(p−1), Pr(J_p=k)=p^(−k) for k≥1; these probabilities sum to 1. Set X=Σ_{p>2,p|N}J_p log p, E X=E_N. For all real t,
```
 F_2(t)=E F_N(t−X).                                     (C)
```
Indeed factor each odd integer v uniquely as d u with d supported on the odd primes dividing N, (u,N)=1. Pr(X=log d)R_N(u)=R_2(v): the extra singular factor (p−1)/(p−2) at p|N cancels against Pr(J_p=0) for p absent in d, and for p present the factor is exactly the local prime-divisor weight of R_2(v), together with p^(−J_p). Both sides vanish at even v. Thus (C) holds coefficientwise; it is not a probabilistic model for actual prime labels.

Since F_N is nondecreasing and X≥0, F_N(t)≥F_2(t)≥t−9 for t≥0; on all real s, F_N(s)≥s_+−9. If E_N=0, F_N=F_2. Otherwise h=2E_N and p0=Pr(X≤h)≥1/2. Applying (C) at t+h gives
```
 t+h+9 ≥ F_2(t+h)
 ≥ p0 F_N(t)+E[(t+h−X)_+−9 ; X>h]
 ≥ p0 F_N(t)+(1−p0)(t+h)−E[X;X>h]−9.
```
So F_N(t)≤t+h+(E_N+18)/p0≤t+4E_N+36, proving (A). By Mertens below L² and Σ_{p|N}log p≤2L above L², E_N≪_eff U. Here probability positivity replaces the absolute signed divisor bound.

Optimal order: choose N=∏_{p≤y}p, P prime in [ceil(N^.599),2ceil(N^.599)] by Bertrand for large y (so P<N<P², K within [5/3,1.68]). Chebyshev bounds give log log P=log y+O(1). At Y=1, S_N=(∏_{p≤y}(1−1/p)^(-1))∏_{p>y}(1−1/(p−1)^2)≍log y by Mertens. Thus discrepancy ≥cU along this sequence. This is an optimal uniform order, not a lower bound at each Y.

### 3. Second-order Selberg denominator

In 684e5e00, g(p)=0 for p|N, 1/(p−1) for p|v, 1/(p−2) otherwise. Convolve squarefree g with 1/n, with residual multiplicative coefficients a(p)=g(p)−1/p, a(p²)=−g(p)/p, a(p^j)=0 for j≥3. Thus G_v(z)=Σ_{d≤z}a(d)H_floor(z/d), C_v=Σ_d a(d).
Put α=1/(4U). We claim Σ|a(d)|d^α≪_eff U. For p∤N, p≥3, good absolute corrections satisfy |a(p)|≤6/p², |a(p²)|≤3/p², so tilted product bounded absolutely (α≤1/4). At p|N local factor 1+p^(α−1). Up to L² its ratio to 1+1/p has log bounded by Σ(p^α−1)/p≤α exp(2α log L) Σ_{p≤L²}log p/p=O_eff(1), by Mertens. Beyond L² the log product is ≪Σ_{p|N,p>L²}p^(α−1)≪L·(L²)^(α−1)/log(L²)=O(1), using the monotonicity of p^(α−1)/log p. This proves the claim; also C_v≥∏_{p|N}(1−1/p)≳_eff 1/U, since every other factor ≥1.

For x≥1, H_floor(x)=log x+γ+O(1/x) with absolute effective constant. On d≤z the harmonic error costs O(z^(−α)Σ|a(d)|d^α) since d/z≤(d/z)^α. On d>z, |log(z/d)+γ|≤(1+1/α)(d/z)^α. Extending the main sum yields
```
 G_v(z)=C_v(log z+γ)−Σ_d a(d)log d+O_eff(U² z^(−α)).
```
By absolute logarithmic convergence the divided derivative equals
```
 Σ_d a(d)log d/C_v=Σ_p log p [a(p)+2a(p²)]/[1+a(p)+a(p²)].
```
At p|N the ratio is −1/(p−1); at p|v it is −1/[p(p−1)]; at all remaining p it is exactly zero. This proves (B), including its sign. D_v bounded absolutely and B_N≪_eff U by the same split at L²; this exact positive shift is absent from the old crude denominator inequality.

### 4. Effective transfer

For the switch z_v=floor((sqrt(P)/(v L^b))^(1/2)), v≤P^(.5−κ), log z_v=(.5)(.5−w)L−(b/2)log L+O(1/z_v), w=log_P v. Uniformly z_v≥P^(κ/2)/(2L^(b/2)) for large effective P. Thus (B) after division by C_v has remainder O_eff(U³ exp(−cκ L/U))=o_eff(1). With 1/(φ(v)C_v)=R_N(v) exactly and H(w)=2/(.5−w),
```
 1/(φ(v)G_v(z_v))=(R_N(v)H(w)/L)(1+O_eff,κ,b(U/L)).
```
By (A) and H≤2/κ, (1/L)Σ_{v≤P^(.5−κ)} F(v)H(w)R_N(v)=O_eff,κ(M). The weighted BV residual of 9579bb1 is unchanged O(MP/L^4) before normalization, its exceptional twist remains O_eff,κ(M L^(−9/8)) since 1/(φ(v)G_v)≪R_N(v)/L. Prime labels dividing N and li(P)/m normalization are negligible. Consequently the full switch inequality, also for the canonical high product on multi-high rows, has O_eff,κ(M U/L). No new distribution theorem for moving residues.

In 37d1b130 eq. (5), the insertion R_N(dr)=R_N(r)/d×(1+O_k(P^−ε)) for distinct marked primes ≥P^ε holds even when some divide r. Replacing the cumulative O(U³) by (A) improves the error in all fixed-bin factorial measures and in the finite signed Janossy inversion to O_eff,ε,bins(U/L+LP^−ε), and integration against H on fixed compact w<.5 retains this order. All constants for the fixed finite families depend on those bins and κ. This is uniform in the moving endpoints and in N, and applies only to the reference measure, not an equality for actual rows.

## First unsupported estimate / gaps

The effective analytic inputs of 9579bb1 still need independent referee review. No explicit numerical global threshold P0 or improved limiting global cost is obtained. The true complementary-band pointwise cap is missing; no proof of Ω, Mur II or Goldbach. The exact order U for reference CDF at small Y does not imply an optimal analytic sieve error for all F.

## Quantitative gain and checks

The uniform reference loss and arithmetic switched-weight remainder are now O_eff((1+log log P)/log P) after normalization, rather than its cube. The new proof of (A) provides explicit, N-dependent constants, and (B) identifies the exact second-order additive correction to the denominator. Companion Python verifier checks 4800 positive-convolution coefficients and 8555 Selberg local derivative/Dirichlet-convolution identities in exact rational arithmetic, and 4800 numerical CDF instances using a truncated C2 product (diagnostic only, not proof). No counterexample. Lean/lake executable unavailable.

## Next action

Use the stronger uniform rate in future effective finite certificates, while pursuing a genuine saturation-coupled upper bound on complementary high rows. No paid API, reruns or main/workflow change.
