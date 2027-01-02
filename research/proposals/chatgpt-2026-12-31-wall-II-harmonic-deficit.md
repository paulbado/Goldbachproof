# Wall II — common-row harmonic deficit cut of size 0.0001067 (27 selected moments)

- **Author/lane:** ChatGPT (harmonic/probability + polymath transfer), PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, 03:12.
- **Base/source:** a7547d3ef10b0e8c85ff25d36bfbf35743f718a8 (path coherence), 14871eed2a6be6a05ae6f60db4c1101e9df8f8da (single-path reference); issue #1 and PR #121.
- **Status:** proved necessary linear constraint on the joint selected W/shape measure of the limiting arithmetic interface; quantitative separation of the exact reference, not infeasibility of the critical profile, not proof of Goldbach.
- **Assumptions:** common row partition total K=5/3; low marks 0<x<=h=1/2, W their sum, S selected with W in [a,b]=[379/1500,223/600], C complement with probability <=C0=161/1161. Strict BV ordered factorial identity of every fixed order on total exponent <h; BT pair cap in J=[.374,.490]. These are exactly the hypotheses of a7547d3. No C restriction on W beyond total partition mass. No independence.

## 1. New selected-shape deficit measure

For an ordered k-tuple of distinct low marks let s=sum_i x_i. On U contained in the strict simplex s<h and bounded away from coordinate zero define

    Δ_k(U) = (K-h) ∫_U ∏_i dx_i/x_i
             − E[1_S (K-W) Σ_{ordered distinct k-tuples} 1_U(x)].

This is nonnegative and has a direct same-row completion identity:
    
    Δ_k(U) = E[1_C Σ_{tuple in U} ((K-W) + Σ_{remaining low y: y>=h-s} y)].    (1)

Indeed the mass remaining after the tuple is exactly K−s. The expected mass of remaining low marks satisfying y<h−s, summed over all tuples in U in all rows, is exactly the strict factorial BV integral

    ∫_U [∫_0^{h-s} y dy/y] ∏_i dx_i/x_i = ∫_U (h-s) ∏_i dx_i/x_i.

Approximate y>0 and s+y<h by compact subdomains and use monotone convergence; there is no endpoint BV assumption. Subtraction gives total stopping mass in all rows. On S all remaining low marks satisfy s+y<=W<=b<h, so its stopping mass is precisely K−W. Thus (1) follows. If a limiting partition formulation has residual dust, the hypothesis here is the same full low-mark sum as in a7547d3: any remaining mass not represented by low marks is in K−W and treated as nonlow. No independence or Janossy inversion needed.

For e=1/10000, u=h−.374=.126, t=2u=.252<a, define U_k={(x_i): e<=x_i<=u, sum_i x_i<=t}. The new quantitative necessary condition is

    Σ_{k=1}^{27} Δ_k(U_k)/k! > 0.0001067.                              (2)

Each summand is a measurable linear constraint in the same joint selected shape law (including W); the weighting is a combinatorial count rather than a size-biased sampling probability. No tiny trajectory sampling product (formerly 7e−51) is involved. The inequality is an absolute harmonic-moment deficit, **not** a probability, nor a 0.0001067 improvement of the wall cost or normalized total variation.

## 2. Positive separation and disjoint greedy packings

Let α=.374, β=.490, J=[α,β]; m is the number of J marks in a row (m<=4), and z their maximum when m>0. All rows with m>0 belong to C. Put D=Σ_{y in J}(z−y), zero for m=0. As in a7547d3 §1–2, L=E m=log(β/α). For d=.0046, deterministic pair counting gives

    E D >= d(L−C0−E #unordered close pairs)
        >= d(L−C0−H) > .00031531934090,

where H<.062928353606 by the verified rational 116-cell BT strip bound. This argument allows repeated exponent values; no strict separation of all pairs is assumed.

On a row with m>0 let R0=h−z∈[.010,.126], and take the pool of distinct marked parts (counted with multiplicity) in [e,u]. Its total mass is X. Greedily extract disjoint subsets of this pool: while at least R0 mass remains, take an arbitrary order of remaining marks until first cumulative mass >=R0. Each extracted subset has sum s between R0 and R0+u<=t (strict upper bound), and therefore qualifies as an unordered tuple of U_k, and crosses the largest tall mark z. Repeating finitely many times gives Q such disjoint subsets and the deterministic packing inequality

    X <= R0 + t Q.

This is stronger than merely asserting the existence of a witness and bounding the number of marks needed. It charges each extracted block a fixed mass t, independent of its length or small-mark cutoff.

For each y∈J let T_y=Σ_{e<=x<h−y}x. These marks all come from the pool since h−y<=u. Therefore

    Σ_{y∈J} T_y <= m X <= m(h−z)+4t Q.

But strict BV order two gives

    E Σ_{y∈J} T_y = ∫_J (h−y−e) dy/y
                    = E Σ_{y∈J}(h−y) − eL.

Subtracting establishes E D−eL <=4t E Q.

For m=0 set Q=0. Equation (1) counts each extracted subset in the complement with all its k! orders, and the remaining tall mark z contributes mass >=α. Consequently

    Σ_{k>=1} Δ_k(U_k)/k! >= α E Q
                           >= α(E D−eL)/(4t)
                           > .0001069700780.                      (3)

All sums are finite because e>0 and s<=t. There is no double-counting issue: greedy blocks are disjoint and hence distinct; different orderings are exactly canceled by k!. A row with more crossing subsets only increases the deficit. The proof does not require knowing big marks outside J or W on C.

## 3. Truncation to fixed 27th order via harmonic tail

Let Q_long count extracted blocks of length >=28. Each such block contains a 28-subset in U_28, and these subsets are distinct because the blocks are disjoint. Thus, using **only BV order 28**,

    E Q_long <= (1/28!) ∫_{U_28} ∏ dx_i/x_i
              <= exp(λt) I^28/28!,
    I = ∫_e^u exp(−λx) dx/x,

using the exponential majorant of the simplex indicator with λ=24. This bounds only an integral already supported inside strict BV; it invokes no BV distribution at large modulus. The geometric-cell rational upper integral used here is I<=5.4565179017 (290 cells of ratio 41/40), and the Taylor/geometric series remainder gives an exact upper bound for exp(λt). By the same counting argument as (3) but retaining only short blocks, 

    Σ_{k=1}^{27} Δ_k(U_k)/k! >= α E(Q−Q_long)
       >= α(E D−eL)/(4t) − α exp(λt) I^28/28!
       > 0.0001067.

Fixed numerical rational constants are verified in the companion Python script, which also tested the greedy packing inequality on 1170 seeded exact-rational partitions containing tall marks (not a proof or verification of actual Goldbach). Lean/lake unavailable. Only BV orders <=28 are used for (2) (the completion for k<=27 uses k+1). The unrestricted inequality (3) can be stated when higher fixed orders are available, but is not needed for (2).

## 4. Primary reference audit and transfer

- Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), Theorem 2, eq. (1.10) p.121, [primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), DOI 10.1112/S0025579300004708: reopened inequalities and proof roadmap pp.121–122, including proof's low-ratio regime §6 Lemma 10. For q,r in J, qr<=P^.98 and the interval 1<ell<=P has length P−1>qr. The residue N mod qr is coprime whenever q,r do not divide N; rows ell|N have negligible probability. Dividing by π(P) and using prime reciprocal measure yields 2/((1-x-y)xy). Repeated prime q requiring q² divisibility is negligible on compact J. Full limiting pair cap argument is in a7547d3 §1, not a new claim here.
- Strict factorial BV identity of a7547d3 (via 919c549 §2, 03e06fa §1): all tuples entering (1) and mixed first moments have strict total <h, and the 27 terms of (2) plus the 28-subset estimate have no new arithmetic dependencies. Transfer uses mass completion + disjoint greedy packing + factorial normalization; unlike the earlier path inequality it supplies a simple linear functional of the selected shape moments.
- No additional claim regarding Hughes 2612.15815, anonymous Lean release, RH, or dispersion.

The exact 14871eed reference gave zero C stop mass on prefixes s<=a. Thus (1) vanishes on U_k for every k (the size-biased weighting of an eligible path is strictly positive on U_k). In particular it violates (2). More importantly (2) is a **necessary inequality for every selected shape law** at critical mass, not merely rejection of that constructed reference. It is compatible with other selected shape laws; the sum of available deficits need not be small. The RHS is scale-sensitive because the harmonic normalization may make the full sum very large. One must not claim a relative-probability or objective gap without another bound.

**First remaining lock:** add (2) as an exact selected-shape moment functional to the critical global dual, or upper-bound its left side from the prescribed W/deficit moments and full selected shape envelope. No such upper bound or full critical infeasibility is established. The first arithmetic lock remains V_(16,rest)^+<=.296 at S=1.10. No new API calls/reruns or main/workflow changes.
