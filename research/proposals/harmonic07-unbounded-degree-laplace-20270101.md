# Mur II — remove degree bound from effective composite dispersion; uniform low-factor Laplace test

- Lane: harmonic/referee; PI Idriss Olivier Bado, 1 January 2027, 07 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, source branch 44c574a76bddc2d7825f8e198d8eb5536a59c4a3 at cycle intake; direct parent harmonic06 3792f4c91c5c853d873172a49c92c38e7a33b61d. Issue #1 through 8273108429, no new external PR audited at intake.
- Status: unconditional explicit extension for actual primes; pointwise, but only a low-factor Laplace observable, not angular W, F, Ω, or Goldbach.
- Task: eliminate artificial bounded-degree hypothesis and control analytic transforms of the low factor-log sum. Not an assertion of exact complete moments (poly06b gives a high-degree support obstruction).
- Primary sources: Sedunova 2018 Theorem 1.2 and Corollary 1.5 pp102–103 (https://www.numdam.org/item/10.5802/pmb.24.pdf), Montgomery–Vaughan 1973 Thms1–2 (https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Rosser–Schoenfeld 1962 Cor1 / Thms9,12. Exact equations and their use already audited in harmonic06; no new external theorem needed.

## 1. Unrestricted multiplicitative degree

In harmonic06 (1) and (2), remove Ω(q)≤10 and Ω(d)≤10 entirely. The same constants and threshold are valid. Proof: the ordered tuple sums used there are already majorized by infinite geometric series with ratio V'≤.51. They bound all finite products, including powers, of primes ≤sqrt(P), without restriction on the number of factors. The only explicit use of degree ≤10 was the nonreduced actual-count term 2kL/sqrt(P). In fact for every q with gcd(q,N)>1, choose any fixed p|gcd(q,N): a prime label ℓ that is congruent to N modulo q must be divisible by p, hence ℓ=p. There is at most ONE label even when q has arbitrarily many factors. Thus 2L/sqrt(P) suffices. All other estimates of harmonic06 (1), B_e, A, D0 and divisor collisions work for all degrees, including when the degree grows with P: the geometric majorants are uniform and the divisor multiset bound depends only on log|N−M|. Therefore retain the conservative constants

    Σ_{eligible 1<q≤sqrt(P)} t_q |A_q−1/q| ≤ (924 log L+1165)/L,
    # {1≤|N|≤P²: |F_w−C_w|≥ε} ≤3360(λ/ε)^2 P^(2β−1),

with the same assumptions on L,Q=P^β and fixed signed weights |w_d|≤λ t_d (now for all d≤Q). This is not a simultaneous estimate for arbitrarily N-dependent signed weights.

## 2. Concrete pointwise Laplace inequality

Take P real, log P=L≥10^12, P^(5/3)≤N≤P², N integer, c=.071 and τ=.1. For a genuine odd prime label ℓ≤P let

    S_c(N−ℓ)=Σ_{3≤p≤P^c,p|N−ℓ} t_p,  t_p=log(p)/L.

Then, with m=π(P)−1,

    |m^(-1) Σ_ℓ exp(−τ S_c(N−ℓ))
       − exp(∫_0^c (exp(−τt)−1)/t dt)| < 2.8·10^−9.     (LAP)

Proof. Since 1≤N−ℓ≤P², S_c≤2. Expand exp(−τS_c) exactly as a divisor product with squarefree coefficients

    w_d=prod_{p|d}(exp(−τt_p)−1),  w_1=1.

For d>1, |w_d|≤τ^{ω(d)}t_d≤τ t_d. Truncate at d≤sqrt(P). Since 7c=.497<.5, any omitted squarefree d has ≥8 prime factors. For each row, the absolute omitted sum ≤Σ_{j≥8}(τS_c)^j/j!≤exp(.2)·.2^8/8!. For the full reciprocal reference Euler product J_P=prod_{p≤P^c,p odd}(1+(exp(−τt_p)−1)/p), the same omitted bound uses τ V_c≤τ(c+7/L)<.0072, where V_c=Σ_{p≤P^c}t_p/p. Both estimates are uniform, positivity not needed for the signed sum. Thus by unrestricted (1),

    |E exp(−τS_c)−J_P|≤τ(924 log L+1165)/L
       + exp(.2)·.2^8/8! + exp(.0072)·.0072^8/8!.

For the finite reference, set f(t)=(exp(−τt)−1)/t with f(0)=−τ. It is negative increasing (use f=−∫_0^τ exp(−at) da). Stieltjes integration against ν, whose cumulative error is ≤7/L, gives |Σ_{p≤P^c}(exp(−τt_p)−1)/p −∫_0^c f(t)dt|≤7τ/L; the endpoint absolute value plus total variation is τ. Let x_p=(exp(−τt_p)−1)/p. Then |x_p|≤τ t_p/p≤1/2. The Taylor correction |log(1+x_p)−x_p|≤2x_p². Since log² n≤3 sqrt(n) for n≥2 (maximize s² exp(−s/2) at s=4), Σ_{n≥2} log²n/n²≤6. Consequently |log J_P−∫ f|≤7τ/L+12τ²/L². Both log quantities are nonpositive, so exponentiation is 1-Lipschitz there.

At L≥10^12, use log(10^12)<28, exp(.2)<1.23, exp(.0072)<1.01 and monotonicity of log L/L; rational upper sum is <2.8·10^−9, as checked. No asymptotic or unknown effective threshold is used, and no exceptional heights are permitted in (LAP). This is a low-only Laplace bound, not a joint low-high one. It does NOT imply all-degree exact moment equality; the explicit truncation tail is positive.

## First open lock

A test mixing low and high factors in the angular band must retain divisor products >sqrt(P), where (1) does not apply. For the actual angular W the method yields sparse exceptions by (2) but not emptiness. The near-HL plus full low-degree composite obstruction poly06 underlines why low-only transforms do not alone settle the joint deficit. Obtain prime-specific signed mixed dispersion or prove F and broad row constraints. Lean unavailable, finite rational/algebraic checks only; no paid calls or main/workflow modifications.
