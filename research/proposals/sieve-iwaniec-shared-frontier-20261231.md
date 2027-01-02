# Mur II / Ω — Iwaniec's individual-modulus theorem more than doubles the short-double frontier

- **Author/lane:** ChatGPT sieve/distribution, PI Idriss Olivier Bado; independent of paid sprint lanes.
- **Date / source:** 2026-12-31, 15 UTC; main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`, #121 head initially `928c4c89bade6d8b8fa6cd81457f221982afc153`. Extends the shared-cofactor certificate `37de46fb82087272e9edf951b866b676f717c76a`, and the narrow-b joint shape `85f8ebc55805f4b9f82df7ca7da02d8a339fd877`.
- **Task:** issue #1 / PR #121, necessary actual complementary cohorts, not the abstract PD model.
- **Status:** new uniform asymptotic necessary bounds from existing H++, switched cofactor sieve and the published **individual** Iwaniec theorem. No pointwise upper cap on these cohorts, no closure of Mur II/Ω. No new main/workflow changes or paid API/reruns.

## Statement

Use the actual rows, distinct high primes sqrt(P)<q≤P, row exponent s=log_P D (D full distinct high product), v=(N−ell)/D, w=log_P v, and K=log_P N ∈[5/3,1.67]. The empirical mean is over m=π(P)−1 odd prime labels ell≤P, with N even. Write j=ω(D), B=E s. At asymptotic saturation B≥K−.5−o(1), define genuine exact-double Qκ={j=2, s>K−.5+κ}, hκ=E 1_Qκ and Yκ=E[s 1_Qκ]. The following strict uniform lower bounds on the liminf on every such sequence hold.

| κ | hκ > | Yκ > |
|---:|---:|---:|
| .001 | .0754 | .1224 |
| .005 | .0705 | .1145 |
| .01 | .0638 | .1039 |
| .015 | .0566 | .0922 |
| .02 | .0488 | .0796 |
| .025 | .0404 | .0661 |
| .03 | .0315 | .0516 |
| .035 | .0219 | .0360 |
| .04 | .0100 | .0165 |

Thus the target h_.001>.0321 and Y_.001>.0521 of the previous cycle improves by >2.34-fold for both, and the supported κ interval at least doubles. This is a necessary lower constraint, **not** a theorem that all these rows exist in actual unsaturated configurations. Do not sum nested κ bounds.

Additionally **without saturation**, every sequence in this K-band has limsup c<.213, where c=E 1_{j=3}. The previous BT bound in joint shape was .251. Consequently the narrow multi-fraction branch (saturation and limsup b≤.31, b=E 1_{j≥2}) of `85f8ebc` now forces **>.0549** of actual exact-double rows in .0004≤w≤.125, max high exponent≤.975, versus >.0169 previously. They are in the same complementary high domain (min t>9/16, sum>597/400, sum<K−1/3000, eventually), outside the I-strip. This cohort is unmarked; this does not replace or imply the marked cofactor result of `6fbbfa2`.

## 1. Primary theorem and uniformity audit (new input)

H. Iwaniec, *On the Brun–Titchmarsh theorem*, J. Math. Soc. Japan **34** (1982), 95–123, DOI 10.2969/jmsj/03410095, [primary PDF](https://projecteuclid.org/journals/journal-of-the-mathematical-society-of-japan/volume-34/issue-1/On-the-Brun-Titchmarsh-theorem/10.2969/jmsj/03410095.pdf). Section 3 Theorem 6 (3.3) p.105 is an individual-modulus estimate for every reduced residue a, x^(2/5)<q≤x^(2/3) in stated theorem. For a fixed interior range t≤b_*<2/3, its consequence is

    π(x;q,a) ≤ (8+o(1)) x/[φ(q)(6 log x−7 log q)].

The PDF's searchable OCR corrupts the exponent in (3.3); its **preceding** Theorem 5 and the displayed level D=x^(3/2−7ε)/q^(7/4) on p.105, inserted in (1.9), give precisely this denominator after sending fixed ε→0. The §5 application p.118 also explicitly gives coefficient 8/(6−7u), using individual moduli for x^.5<q≤x^(8/15) before choosing a different, stronger average result. We do **not** use Thm 9 (average over q for fixed shift) or extend that averaging to a mobile residue. Both the range and the uniform residue feature needed here hold already in Theorem 6. For clarity, take arbitrary b_*<2/3 and choose ε<(2/3−b_*)/6 in Theorem 5; the log denominator stays uniformly >1. This is the only margin issue. All our certified angular parameters b_*≤.6666.

Residue audit: introduction p.95 states constants depend at most on ε. §3, (3.4)–(3.9), pp.105–109: the residue enters as a in reduced modular products; in (3.6) incomplete inverse sums the gcd factor is (ah,q)=(h,q); in the double-sum estimate for U_h (p.109), same gcd removal and (n_i,q)=1 account for residue and character restrictions. W_1 and V_1 main terms are independent of a. All elementary partial summation heights involve x and q, NOT the integer size of a; there is no large actual shift N in the interval to be counted. Thus one may choose a=N mod q independently for every modulus, using representative 1≤a≤q−1. This is materially different from fixed-residue averaged remainder estimates. We apply theorem with x=P; q|N implies ell=q and contributes only O(log N) row exceptions, plus at most three high incidences each, negligible. Prime reciprocal Mertens on compact t∈[.5,b_*] then bounds the common normalized incidence by

    dI(t) ≤ 8/[t(6−7t)] dt

in the usual weak upper sense. Namely for every fixed continuous nonnegative g supported there, E Σ_high g(t_q) ≤ ∫ g(t)8/[t(6−7t)] dt+o(1), uniformly N. Endpoint at sqrt(P) handled by g extending to boundary and BT on tiny extra bands, then shrinking; no endpoint atom. Unlike the BT incidence coefficient 2/[t(1−t)], the coefficient here is strictly smaller throughout .5≤t<2/3. At .5, weighted factor 3.2 vs 4.

The two other inputs are unchanged: H++ in docs/hooley-large-residue.md §9 with integrated no-terminal-atom estimate `d064488e` §B1 gives the high tail incidence bound; and full canonical switched cofactor `684e5e00`, harmonic `37d1b130`, and effectivity repair `28ecce259` (further sharpened by `9579bb12`) give common cofactor capacity with density 2/(.5−w) on any fixed compact subinterval below .5. For BT fallback, Montgomery–Vaughan, Mathematika 20 (1973) Thm 2 eq.1.10; for ordinary BV input, Vaughan, *The Bombieri–Vinogradov theorem*, §1 (1)–(4). No moving-residue Hughes theorem or EH invoked, and no need for speculative F.

## 2. Transfer to the shared row prices

Use exact notation of `37de46fb`: angular cutoff a (called b there; distinguish from empirical multi fraction b), top cutoff z, multiplier μ, cell [L,H] and s0=H−.5+κ, β=(s0−z)/(2a−s0)>0. The shared cofactor row certificate holds identically for every actual row:

    s ≤ z + β A_a + T_z + μ X + 1_{j≥2} G(w),
    A_a=Σ_high (a−t)_+, T_z=Σ_high(t−z)_+,
    G(w)=max(0,(1+β)(H−w)−z−3βa,g2(w)),

where X is the count or mass score for j=2 and s>s0, g2=H−w−z−μ (count) or (1−μ)(H−w)−z (mass). Proof by rank: j=0,1 immediate; for j=2,s≤s0 use A_a≥2a−s; for j=3 use A_a≥3a−s and s≤H−w; for short doubles drop the nonnegative angular/top costs. The latter two mutually exclusive cases share one G price, not their sum. This is the same algebra but with a new verified distribution estimate. Replacing the original BT angular capacity by

    U_I(a)=∫_.5^a 8(a−t)/[t(6−7t)] dt
          =8[(a/6)log(2a)+(1/7−a/6)log((6−7a)/(5/2))]

gives strict quantitative gain. Keep H_H(z)=∫_z^1 (t−z) 12/[t(5−H−2t)]dt. Average, charge the common short-cofactor envelope once, and use B≥L−.5−o(1):

    E X ≥ [L−.5−z−β U_I(a)−H_H(z)−∫ G(w) 2/(.5−w)dw]/μ − o(1).

We use a rational partition of the height band into 300 cells and fixed rational a,z,μ per cell with a≤.6666, and G positive only for w<.08. Since s0≥K−.5+κ, X is dominated by desired hκ or Yκ. All boundaries in w handled under the common switched cap; finite cells and strict margins give uniform o(1).

## 3. Improved triple cap and narrow multi branch

Each triple row obeys A_a≥3a−K+w. Its fraction c shares the switched lower-fill bound E[w 1_{j=3}]≥G0(c)−o(1), G0(c)=c/2−1+exp(−c/2), from `0365d942`; thus for all c∈[0,1],

    (3a−K)c+G0(c) ≤ U_I(a)+o(1).

At a=.59413 the left side is increasing c≥0 and K≤1.67. At c=.213 and K=1.67, exact rational log/Taylor bounds give strict excess. This proves limsup c<.213 (by compactness).

Under the extra narrow multi-fraction hypothesis b≤.31 asymptotically, previous joint deficits `85f8ebc` retain D_tail+D_H<.001853 and liminf b>.306. Remove triple rows c<.213, the short end w<.0004 with total capacity 2 log(.5/.4996), and any row with w>.125 or max t>.975: those cost at least min(.125−.072,.975−.9241)=.0509 against the **same** deficit budget. Union-bound actual population, paying only once even for overlap. Consequently

    liminf Q_D ≥ b−c−2log(.5/.4996)−.001853/.0509 > .0549.

The domain geometry follows from s=K−w+o(1). This gain does not assume the existence of a genuine saturated sequence or any independence of the two high primes and v.

## 4. Verification / first gap

Companion `sieve-iwaniec-shared-frontier-20261231.py` performs 5400 rational cell certificates. It uses atanh logarithm series with explicit positive remainder and correct sign selection for each coefficient; the exponential lower bound uses 13th alternating Taylor truncation at c/2. All 5400 passed; the minimum displayed count and mass certificate for κ=.001 are .0754837992747 and .1225352360746. The narrow-branch cohort certificate is .05499464453076. The 159570 finite row-price comparisons passed as well. Checker commit: 15725fd494a90813c45d8a463713151a7c66cd3a. It checks angular parameters strictly below 2/3, cofactor support w<.08, and all finite row prices and inequalities in the specified sample. Floating optimization supplies rational candidate parameters only, not the proof. The finite row scan is a counterexample search for deterministic inequalities, not evidence about asymptotic saturation. Lean/lake absent. No quantitative finite threshold claimed (b close to 2/3 requires small fixed ε).

**First remaining lock:** find a genuine joint upper cap on Qκ (same rows) < freshly enlarged necessary population or log mass; or an incompatible budget involving these rows plus complementary triples. On narrow b≤.31, the strengthened >.0549 cohort gives a substantially larger target for the earlier cycle arithmetic. The independent main Wall-II integrated cost remains far above the closing budget; no categorical closure. All assumptions explicitly inherited and ordinary asymptotic bounds only.
