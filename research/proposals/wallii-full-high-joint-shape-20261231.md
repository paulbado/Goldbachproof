# Mur II / Ω — retained joint full-high/single-high deficit forces marked short cofactors

- **Author (lane):** ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado; independent of paid sprint lanes.
- **Date:** 2026-12-31 UTC, 13:10–13:21 cycle.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`; branch snapshot `550adccfceaa2b0580cd84e570884810b1f6cd39`, after reviewing `0365d942`, `e3eea46`, `7fcafe8` and older PD constructions.
- **Task ID:** issue #1 / PR #121, common-row complementary high sectors, not the old selected-I LP.
- **Status:** new uniform asymptotic **necessary conditions for saturation** from the already-audited BV switched subset upper bound and H++ pointwise large-residue profile. No contradiction to general saturation is established. Ω, Mur II and Goldbach remain open.
- **Assumptions/dependencies:** ordinary maximal-residue BV and Mertens; arbitrary subset switched sieve `684e5e00edcd5842667636b36d8ff0427ee56bad`, uniform singular harmonic insertion `37d1b130aa6e6f94457ca700e03f39eeddb01f36`; full-high bathtub and singleton threshold `0365d942`; H++ in main docs/hooley-large-residue.md §9 plus no terminal atom from `d064488ee4a50143489b4349c3a786313fb71173`; shared BT triangle debit `7fcafe8902df7ecfdfdbe266744d1198a8de337a`. We do NOT need the newer factorable profile F, nor the stronger unmarked balanced dyad density, nor I-polynomial capacities. 
- **Primary bibliographic audit:** R. C. Vaughan, [The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), §1, Eq. (1)–(4), ordinary reduced-residue prime count (not a theorem for reflected moving targets). Montgomery–Vaughan (1973), [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Thm. 2 Eq. (1.10), BT on a progression with coprime residue and interval length y>k; proof §§3–6. Bharadwaj–Rodgers, [Large prime factors of well-distributed sequences](https://arxiv.org/html/2402.11884v4), Eq. (7) after Remark 9, gives the one-point PD intensity dt/t on 0<t<1 (and the ordered factorial density with sum cutoff for general k). We use it solely as cross-check of a harmonic reference shape, proved directly below; no level-one theorem for actual shifted primes imported.

## Statement

Let P→∞ through primes, even N, K=log_P N ∈[5/3,1.68], m=π(P)−1, each row an odd prime ell≤P. Let D be **all distinct** prime factors q of N−ell in sqrt(P)<q≤P, S=log_P D, v=(N−ell)/D, w=log_P v. Let a be singleton high rows' fraction, b fraction with ≥2 high factors, and B=E S. Every sequence approaching saturation (B≥K−.5−o(1)) has liminf b>.306 by 0365d942. This note proves a sharper **joint alternative** applying to every subsequence on which limsup b≤.31:

1. In fact limsup K<1.67. There is an actual positive fraction **>.054** (liminf) of multi-high rows with .001≤w≤.04, a prime p|v with p>sqrt(v), and all high q≤P^.96. The p is unique, automatically low (p≤P^.04), with exponent >w/2.
2. Simultaneously there is an actual fraction **>.0169** (liminf) of exact-double high rows with .0004≤w≤.125 and max(t_q,t_r)≤.975. They lie in the **complement** of the I-strip [1.295,1.414] of e3eea46: their smaller exponent exceeds 9/16, their sum exceeds 597/400, and their sum is below K−1/3000. Thus they are actual high-domain rows in bdf61a05, not selected arbitrary pair tuples.

Otherwise saturation has a subsequence with b>.31 in the limit, and these quantitative conclusions are not claimed for that subsequence. All fractions use the same prime-label normalization m. Conditions are asymptotic, not an effective finite threshold.

## Proof or derivation

### A. Retain both hinge deficits on common rows

Fix h=.5, u=.072, z=.9241. Pass to a subsequence with K,b,a convergent. Write μ for the limiting subprobability distribution of multi-high v's coarse attributes, and τ for the limiting **all-row** incidence distribution of high prime exponents t. The coordinate sets used below are compact or can be clipped at a fixed bound K≤1.68; their boundaries in the short w region have zero mass by the uniform switched upper bound. Any t≥z lies in the H++ range and there is no t=1 atom by d064488e. The assertion for every limiting subsequence implies the uniform liminf claims.

On w<h, the multi-high reference marginal is ν(dw)=H(w)dw, H(w)=2/(h−w), by 0365d942. Its full pattern refinement on the short sector is legitimate because the upper sieve majorizes every arbitrary subset of v, not only intervals. For w≤u, use joint attributes (w, E) where E means ∃p|v with p>sqrt(v); §B proves the refinement with ν_E(dw)=log(2)H(w)dw on compact positive w. On w close to 0 its total mass is bounded by H(w)dw, so all these measures can be taken with w∈[0,u]. Thus ν−μ is nonnegative on this space. 
Define

    M(u)=∫_0^u(u−w)H(w) dw=2u−2(h−u)log(h/(h−u)),
    G_K(z)=∫_z^1 (t−z) 12/[t(5−K−2t)] dt,
    D_w=∫_[0,u](u−w) d(ν−μ),
    D_tail=∫_(w>u)(w−u) dμ,
    D_H=E[1_multi ∑_(q high)(t_q−z)_+].

All deficits are nonnegative. In D_w the reference includes both E and its complement (sum of their densities H). The H++ log-weighted cap is converted to an **incidence** cap by dividing by t. For singletons, write t=z+(t−z)_+−(z−t)_+, discard the last nonnegative debit, and majorize the first positive part using the **all-row** τ cap minus the high-tail budget spent by multi rows. Hence B_single≤za+G_K(z)−D_H. This deduction would be invalid if one used a separate singleton incidence cap from a different array; H++ bounds the total actual labels simultaneously, so the subtraction is exact.

For multi rows S=K−w+log_P(1−ell/N)≤K−w. Use the same exact hinge at u, retaining both the unused reference capacity and the tail overshoot:

    B_multi ≤ (K−u)b+M(u)−D_w−D_tail.

Since a≤1−b, the resulting joint bound, **with all three costs retained**, is

    B ≤ z(1−b)+(K−u)b+M(u)+G_K(z)−D_w−D_tail−D_H.      (A)

The proof uses limiting measures, but follows equally by finite partitions and uniform errors with boundaries; no actual-prime distribution asserted from a PD law. In particular a row can have multiple low primes in the cofactor and repeated high factors; D is distinct high factors, all remaining powers stay in v. The sieve upper bound is valid for this canonical rough quotient.

Set Δ(K,b)=z(1−b)+(K−u)b+M+G_K−(K−h). For a limiting saturation point in b≤.31,

    D_w+D_tail+D_H ≤ Δ(K,b) ≤ Δ(5/3,.31)<.001853.          (B)

Indeed derivative in b is K−u−z>0. Uniformly over K∈[5/3,1.68], differentiation under the finite integral gives

    G'_K ≤ 12(1−z)^2/[2z(5−1.68−2)^2] < .022.

So ∂_K Δ≤b−1+.022≤−.668. An exact upper Riemann calculation gives G_(5/3)(z)<.025638294 and M<.010904924 (the companion uses the full rational approximations). Thus Δ(5/3,.31)<.001853 and Δ(1.67,.31)<0 with margin .00037. A saturation limit has K<1.67, strictly bounded away from it; this proves the stated height restriction. Replacing G by a flat 100/11 cap or discarding D_H would lose the sharper joint consequences below.

### B. Exact marked reference upper capacity, then a lower bound on actual marked rows by stability

For any interval J⊂[α,β] with 0<α≤β<.5, let E(v) be as above. The singular harmonic weight μ_N(v) of 37d1b130 has uniform cumulative ∑_(v≤Y) μ_N(v)=log Y+O((1+log log P)^3), Y≥1. It vanishes for (v,N)>1. A prime p>sqrt(v) dividing v is unique, since the product of two such distinct primes would exceed v. Insert v=pr, t=log_P p, so E iff log_P r<t, and t>w/2≥α/2. For p∤N we have exactly

    μ_N(pr) = [μ_N(r)/p] × (1+O(P^(-α/2))),

uniformly also when p divides r (in fact E excludes that). Use the cumulative to count r with log_P(pr) in J and t≤w<2t, including bounded r. Then reciprocal-prime Mertens, uniformly missing p|N at total reciprocal weight O(log P P^(-α/2)), yields

    (1/log P)∑_(w∈J,E(v)) μ_N(v) → ∫_J dw∫_(w/2)^w dt/t = |J| log 2.

This also follows from the k=1 density in Bharadwaj–Rodgers Eq.(7) scaled to mass w, but the direct insertion avoids any distribution hypothesis. Weighted by H(w) on compact J by Stieltjes integration, this is ν_E(J)=log 2∫_J H(w)dw, and complement has ν_Ec(J)=(1−log 2)∫_J H(w)dw. The arbitrary-subset sieve separately majorizes actual counts on E and Ec by those **nonnegative** reference sums; no upper bound is subtracted from another upper bound to assert equality for actual rows. This proves the claimed positive reference measure deficit D_w for these attributes.

Take J=[.001,.04], and define Q_E as actual multi rows in J with E and max high exponent≤.96. By the weighted reference debit,

    ν_E(J)−μ(J,E) ≤ D_w/(u−.04)= D_w/.032.

The subset of μ(J,E) failing max≤.96 has at least one high mark t>.96 and charges at least .96−z=.0359 per row to D_H. Consequently

    Q_E ≥ ν_E(J)−(D_w+D_H)/.032
        ≥ 2 log(.499/.46)log 2 − Δ(K,b)/.032
        > .054.

This is an actual shared-row lower bound on a marked short-cofactor complementary set, deduced solely from closeness to maximum saturation and upper capacities. Without the b≤.31 hypothesis, it does not follow: the previously constructed abstract PD families may have larger b, and this argument does not refute them.

### C. Force short exact-double rows, accounting for triple use of the same angular budget

Let c be the fraction of exact-triple high rows. There are no ≥4 high factors since 4h>K. The BT upper limit for incidence at h<t≤A=.59 is 2/[t(1−t)]. For each row, define the angular debit ∑_(q high)(A−t_q)_+. Its total mean is at most

    U=∫_h^A (A−t) 2/[t(1−t)] dt
      =2[A log(2A)+(1−A)log(2(1−A))].

Here BT applies to modulus q and reduced residue N mod q (discard q|N's exceptional prime label), interval length P>q. For a triple, angular debit ≥3A−S≥3A−K+w. The full canonical cofactor switch gives the triple subset (fraction c) the same bathtub lower bound on its w integral, namely c/2−1+exp(−c/2), by the top-fill proof of 0365d942. Thus independently of all two-row coefficients,

    (3A−K)c+c/2−1+exp(−c/2)≤U.

For K<1.67 the LHS strictly increases with c; exact rational log and alternating exp bounds show c=.251 violates this inequality already at K=1.67. Hence c<.251. This is the triple cap of 7fcafe8 recalculated on the different height range necessitated by (B).

Let Q_D be exact-double rows with .0004≤w≤.125 and max high exponent≤.975. The portion w<.0004 is bounded by ∫_0^.0004 H=2log(.5/.4996). Every other multi row outside the desired upper w/high-neighborhood either incurs D_tail≥.125−u=.053 per row or D_H≥.975−z=.0509 per row. Even if it fails both, use the **sum** of charges and pay it only once. Remove also the c triple fraction. Thus

    Q_D ≥ b−c−2log(.5/.4996)−(D_tail+D_H)/.0509
        > .306−.251−2log(.5/.4996)−.001853/.0509
        > .0169.

Uniform liminf b>.306 was proved in 0365d942; no numerical lower count assumed here. For each such row S=K−w+log_P(1−ell/N), uniformly log term=o(1), hence S≥5/3−.125−o(1)>597/400. If q<r, t_q≥S−.975>9/16 for large P; also S≤K−.0004<K−1/3000. It is in the named complementary high domain and not the selected I-strip. In particular B receives at least .0169(5/3−.125−o(1))>.026 of its normalized mass there. This does not contradict the known upper caps for this high domain; the inequalities (A)–(B) must be coupled with a new arithmetic upper bound.

## Verification, quantified obstruction, first remaining lock

The companion script (commit `38de910ce9d935773d4950932b40e618bace0e55`) uses rational atanh-series brackets for logarithms, alternating factorial series for exp(−x), and a 600-interval right-endpoint bound for the positive increasing incidence density 12/[t(5−K−2t)] on [z,1], integrating the linear factor exactly on each cell. Output: G upper .025638293393778593, M upper .010904923168621922, Δ upper .0018522165624005145, joint marked lower .05493432170499322, double lower .0170100362321255. Rational assertions, not decimal comparisons, certify the published weaker margins. Direct finite prime factor scans of 120 reproducibly sampled even N across P=101,503,1009,2003 checked the hinge identities, uniqueness of the dominant low mark, exact angular triple debit and double-sector geometry on 7756 occupied rows. These are consistency/counterexample searches on pointwise components, not a finite test of asymptotic H++, the harmonic switch or saturation. No Lean/lake executable was available.

The new cost (A) is distinct from the previous polynomial on I patterns: it is a common-row, full-high measure stability inequality retaining unused capacity, tail overshoot, and the shared total high incidence, and it forces actual complementary marked cohorts without assuming independence. The two consequences use the same budget (B); they are not summed as independent debits. The obstruction to further progress is twofold: saturation could have b>.31 (earlier PD countermodels have substantial multi fraction), and even at b≤.31 the forced cohorts have no yet-audited upper bound contradicting their .054 or .0169 required fractions. First unsupported estimate: an arithmetic marked upper cap with the high angular restriction on the short sector, or a simultaneous bound on all complementary cohorts sufficient to contradict (A) for every b. No uniform Ω margin, finite effectivity, Goldbach closure, API calls, rerun, workflow/budget or main modification.
