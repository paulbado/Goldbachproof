# Mur II / Ω — forced high singletons with a unique medium prime

- Author/lane: ChatGPT sieve/distribution, PI Idriss Olivier Bado; independent of paid sprint.
- Source/date: 2026-12-31 18 UTC; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head a74edae65e03098bf568bc38b745bf9b6d3668db; mathematical parent 58821bd7447dd4485e1631a2b5163cb5086c272e (sieve-factorable-joint-deficits-20261231.md).
- Task: issue #1, narrow-b joint full-high saturation, selected-prime decomposition of singleton sector.
- Status: new asymptotic necessary bound conditional on inherited F and switched-cofactor estimates; unconditional long-block arithmetic average. No pointwise cap or closure of Ω/Mur II/Goldbach.
- Dependencies: all six-deficit estimates of 58821bd, specifically local F upper measure on [.92,1], absence of terminal atom, common switched residual cap, ordinary maximal-residue BV, BT, PNT, Mertens. Original Iwaniec 1980 factorability scan not independently reaudited here; any unresolved hypothesis in inherited F remains a dependency.

## Statement

Use actual rows n=N−ell for odd prime ell≤P, m=π(P)−1, N even, K=log_P N∈[5/3,1.68]. Let D be product of all distinct prime factors q in (sqrt(P),P] of n, j=ω(D), s=log_P D, v=n/D, w=log_P v, b=Pr(j≥2). Assume P→∞, E s≥K−.5−o(1), limsup b≤.31. All limit points have K<1.6687, b>.308 and defect Δ_F<.001333 by 58821bd.

NEW: every such sequence has liminf of fraction of labels represented by

    N−ell = q r d, q,r prime, P^.932 < q ≤ P,
    P^.38035 < r ≤ P^.5,
    P^(1/6−o(1)) ≤ d ≤ P^.35635 < r

strictly greater than **.0616**. Each tuple is uniquely determined, q its exact singleton high prime, r largest prime of cofactor. No smooth selection or divisor-count multiplicity. This is distinct from generic smooth .4553 of 58821bd.

On any even-height block inside [P^(5/3),P^1.6687] of length H≫P^1.5/(log P)^2 (ratio tending to infinity), without saturation, the mean fraction of the exact marked cohort is

    log(1/.932) log(.5/.38035)+o(1) = .019261686...+o(1).

Heights with cohort fraction ≥.0616 occupy at most .313+o(1) of any such block. This is only a local average, not a pointwise upper bound. A uniform pointwise cap ≤.0616 would close the narrow-b branch subject to inherited inputs; this is about 3.20 times the exact long-block mean.

## 1. Low-mark marginal

Fix a=.38035, k(n)=# distinct primes r dividing n with P^a<r≤P^.5. Ordinary BV gives E k=λ+o(1), λ=log(.5/a), uniformly N. Source primary author exposition R. C. Vaughan, [The Bombieri–Vinogradov theorem, §1 (1)–(4) and Theorem 1](https://personal.science.psu.edu/rcv4/Bombieri.pdf), reopened this cycle. Use max over reduced residue classes and partial summation from ψ or θ to π; for fixed η>0 use moduli ≤P^(.5−η), safely within P^.5/log^B P. Mertens gives log((.5−η)/a); 1/(r−1) differs from 1/r by o(1) in sum. If r|N only ell=r can contribute, and O(log N) such moduli plus omitted reciprocal mass O(log N/P^a) are negligible. The additional strip (.5−η,.5] has normalized incidence O(η)+o(1) by BT coefficient 2/(1−t); then let η→0. This does not assert BV at exact sqrt(P). The residue is allowed to vary with both N and r by the maximum.

## 2. Price marks outside target on one common budget

Let T=.932, z=.92, u=.072, K1=1.6687, g=.012. Then T−z=z−K1+2a=g, a−u>g, za/K1>g. Let S be fraction of singleton rows with high exponent t>T and X fraction of these with ≥1 low mark. Such a row has at most one mark because T+2a>K1. T is not an atom by the inherited local F upper measure. With the notation of 58821bd, D_cap+D_H is the weighted deficit of singleton capacity on [z,1]; all six defects are nonnegative and sum≤Δ_F(K,b). Thus

    S ≥ F(K,T)−(D_cap+D_H)/(T−z),
    F(K,T)=∫_T^1 12 dt/[t(6−K−3t)].

Count other low marks using SAME defects:

- j≥2: low marks divide v, w≥ka. If k≥1, (w−u)_+≥k(a−u)≥kg. Their total incidence≤D_tail/g.
- j=0: k≤K1/a; their incidence≤K1 D_zero/(az)≤D_zero/g.
- j=1,t≤T: allow one free mark, even if k=0. When k≥2, t≤K−ka, so (z−t)_+≥z−K1+ka≥(k−1)g since z−K1+2a=g and a>g. Count≤(1−b−S)+D_low/g (overcounts zero rows harmlessly).
- j=1,t>T: at most one mark, exactly X.

Adding and substituting S gives

    λ ≤ X+(1−b−S)+(D_tail+D_zero+D_low)/g,
    X ≥ λ−1+b+F(K,T)−Δ_F(K,b)/g.       (1)

No double spending D_cap+D_H and D_low. D_w discarded harmlessly. Finite inequalities valid using s+w≤K and then limits (uniform o(1), k bounded). From 58821bd, ∂_b Δ_F=K−u−z>g and ∂_K Δ_F≤−.665; F increases with K. Hence RHS decreases with b and increases with K; minimum at b=.31,K=5/3. Primitive F=12/(6−K) log[(6−K−3T)/(T(3−K))]. Rational atanh logarithm certificate gives F(K0,T)>.58926379, λ>.27351621. Therefore X>.27351621−.69+.58926379−.001333/.012>.0616. Strict margins survive compact limit points. This is necessary, not a claim of existence of saturated sequences.

## 3. Unique tuple and exact block mean

For q>P^T,r>P^a dividing n, q²>N and qr²>N since 2T>K1 and T+2a>K1. d=n/(qr)≤P^(K1−T−a)=P^.35635<r and d≥(P^K0−P)/P^1.5=P^(1/6−o(1)). No other high prime and no duplicate mark; q,r unique. Conversely every marked top singleton has this expression. Thus X(N) exactly equals

    (1/m) Σ_ell Σ_{P^T<q≤P, P^a<r≤sqrt(P)} 1_{N≡ell mod qr}

(q,r primes). On any even-height block B inside height interval, for each fixed ell,q,r the congruence has one class modulo 2qr, with count |B|/(qr)+O(1), absolute error≤1. Therefore

    (1/|B|) Σ_{N∈B} X(N) = (Σ_q 1/q)(Σ_r 1/r)+O(π(P)π(sqrt(P))/|B|).

Error uniform initial height and ell. PNT and Mertens prove exact long-block mean .019261686...; Markov gives proportion with X≥.0616 at most .313+o(1) since .01927/.0616<.313. No Goldbach representation assumed. At one height error P^1.5/log² P is catastrophic. Cannot simply transpose the congruence average to a pointwise assertion or assert that factorization weights are well-factorable. This is a genuine arithmetic target of constant-order typical density, not an invented pseudorow.

## Verification / first remaining lock

Companion sieve-marked-singleton-frontier-20261231.py gives exact rational logarithm enclosures and row cost comparisons on finite synthetic rows; compares actual factor tuples and independent even-height congruence counting. Lean/lake absent. Finite searches are diagnostics, not proof of the inherited analytic inputs. First unsupported estimate: uniform actual pointwise shifted prime count for this unique q r d sector with cap .0616. Ordinary BV for qr is unavailable: exponent >1.31235 and up to 1.5. Fixed-shift averaging and generic independent sieve weights do not supply this bound. Other b>.31 branch and independent uniform Ω/Mur II remain open. No paid calls, reruns, workflow or main edits.
