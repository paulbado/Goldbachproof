# Mur II: disjoint three-largest marks and the higher-prefix extension

- **Author (lane):** ChatGPT sieve/distribution, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Task:** issue #1 / specialist sprint / common-mark density.
- **Status:** exact quantitative proof conditional on 0ca9e9b5's short-residual argument; new extension to any fixed number of marks by the grouping principle below, still requiring independent analytic audit.
- **Dependencies:** e26ab7d3ccd7722903e05eb4ded2bcd429866daa and b3c44cc1745e2e93b2a04ac1f4893ec33840683d (canonical two-largest event and verifier); 0ca9e9b5043e391d273c3d6d1138595bfe5a33c7, 3ef9104, ccec1f2, 06834b7, 546c4e6. No imported stronger uniform moving-residue theorem. Bibliographic assumptions same as e26ab7d and its direct references Harcos Theorem 2, Baier Lemma 11/Theorem 12, Bharadwaj–Rodgers Lemma 8 and (7) only for comparison.

## Statement

The previous note's all-u pure BV weighted subtraction .35861323365 on [1.291,1.414] is further increased by .0591255602 to **.41773879385**, by switching on a genuinely separate event of three canonical cofactor primes. On the separate [1.181,1.291] low-s strip, additional gain .3468665573, giving 1.59192175245 total against pure BV there. Neither is a net cost decrease against the actual combined cost, and no addition to separate high-t estimate. All constants verified by exact arithmetic.

## Proof or derivation

### Fixed-number extension of short-residual marked theorem

Use precisely the statement and proof of 0ca9e9b5 with lambda=.1599, W_min=.01, g=10^-25, min grouped exponents .682 and max .99. Let h be any FIXED number of distinct extra primes p_i, each exponent >=.015 and <.5. For a fixed dyadic box, partition the fixed factors into two products A=(q times some p_i), B=(r times remaining p_i) with both grouped exponents in [.682,.99], and unrestricted residual exponent W>=.01.

In the local marked theorem's Selberg square omit the h mark dyads from the support, exactly as for two marks. The relative support loss O_h(1/log P) follows by the sum of reciprocal primes in these fixed-multiple dyads, since all primes have positive fixed power length. The mark count on a row is O_h(1) because N<=P^1.68 and each mark >=P^.015. Thus the small prime-label removal error O_h(D_s) remains negligible. On each group polynomial the raw integer coefficients before normalization are bounded by a fixed-order divisor function (each coefficient counts presentations as a product of at most h+1 primes). The corresponding coefficient bound for the product with the unrestricted residual is still P^{o(1)} and so is the LCM weight bound. The primitive-conductor reduction, character factors and Mellin frequency bound depend only on product factorization and total K, not on the number of prime factors inside these groups. The normalized exponent E_mix, principal-continuous correction for empty Z, and small-conductor differencing margins in 0ca9e9b5 depend only on l_A,l_B,W,K,a,x,theta and remain IDENTICAL. In particular no extra shift, larger moduli, or stronger prime-distribution estimate is used for the third mark.

Hence the same proof yields (2/lambda+o(1))*(P/log P)*prod over the h+2 fixed prime dyads of their reciprocal-prime masses, with O_{A0,h}(P/log^{A0}P) remainder. In a fixed common exponent cell, sum the dyad estimates (O(log^{h+2}P) dyads; choose A0>h+5), then use reciprocal-prime integrals. This is an extension of the EXISTING proof skeleton, not an independently re-certified theorem; any analytic gap in that proof is inherited. We use h=3 only.

### A new event disjoint from the earlier two

Keep notation from e26ab7d. For fixed s slab [a,b] put Wmax=Khi-a, Rmax=Klo-b-.01, with Klo=5/3, Khi=1.68. In a fixed exponent cell mark the three distinct primes with coordinates x>y>z>=.015, x<.5, and impose

    .182 <= x+y+z <= Rmax,
    x+y+2z > Wmax,
    x+2y <= Wmax.                                      (C1)

The residual integer after removing the three primes has exponent <=Wmax-x-y-z<z. This proves uniqueness of the tuple (it comprises the three largest factors counting multiplicities, with no repeats among them). Our previous B is a UNIQUE two-largest pair and requires x+2y>Wmax. If B and C held simultaneously their largest two mark values x,y would agree, contradicting (C1). Disjointness holds for every cofactor in the slab, not merely in limit harmonic measure. When a>=1.364 additionally require x<=.182, which makes C disjoint from prior single-mark event A (largest factor >.182). For low s there was no single-mark event A in the all-u estimate.

If t>=.682 group all three with q: min and max grouped exponents follow exactly e26ab7d since total marked exponent between .182 and Rmax. If t<.682 (only possible for a<1.364), require one nontrivial partition of the three marks between q,r with sums X,Y satisfying

    1.364-a <= X <= .99-b/2,
    .682-a/2 <= Y <= .308.                              (C2)

Then .682<=u+X<=.99 and .682<=t+Y<=.99 throughout the slab for this t region. In each selected fixed rectangular mark cell choose a deterministic admissible partition of its three factor coordinates (first valid in fixed six-partition ordering). This assignment is only for arithmetic counting; each cell counted once. Conditions C1 give W>=.01; shave boundaries where needed as in e26ab7d before taking limits. No issue with prime factors dividing N since those reciprocal masses are o(1).

For the union R_C of admitted cells, the indicator of the C-event is exactly the sum over sorted distinct tuples in R_C of the divisibility indicators by uniqueness. Consequently its harmonic main-measure fraction is H_C=integral_R_C dxdy dz/(xyz), from 546c4e6 and the positive residual margin. The extended marked theorem gives count density <=D(s)H_C, where D(s)=(2/.1599)*log(2s-1)/s. The BV switch now acts on complement of A union B union C (or B union C below 1.364). Since these events are disjoint, the NEW gain adds (E_K(s)-D(s))*H_C to the old gains. Lower-bound it as usual at slab right endpoint b.

### Higher prefix version

For sorted x_1>...>x_h, define U_j=sum_{i<=j}x_i. If U_h+x_h>Wmax and U_j+x_j<=Wmax for 2<=j<h, the h-tuple (if present) consists of the largest h factors, and this class is disjoint from all lower such h classes. In fact only the first crossing with these bounds determines a class; no assertion every residual v permits such crossing with positive leftover exponent. Conditions on grouping, residual W>=.01, bounds on min mark, and upper x_1<=.182 for A-disjointness are still necessary. This general template is available for h>=4; no quantitative gain for h>=4 is claimed in this note.

## Exact certificate

Take mark grid Q=2000, cells of length 1/Q in x,y,z. Admit whole strictly sorted cells where C1 holds (strict dominance), and lower s cells where at least one of six nontrivial mark partitions satisfies C2 on the entire cell. For each i,j, the valid integer k-indices for the third coordinate are a UNION of intervals (one per group assignment). The verifier merges intervals so no cell is counted twice. It lower-bounds each reciprocal-axis integral by floor(10^12/(index+1))/10^12, multiplies all three, and sums via a prefix array for the final coordinate. This lower rational product never overestimates the harmonic integral. Positive coefficient E_min(b)-D(b) verified with the same exact atanh-log enclosure; each slab gain rounded down. Additional I table:

| slab | new 3-mark G (add to e26ab7d) |
|---|---:|
|1.291–1.30|.7628|
|1.30–1.31|.6405|
|1.31–1.32|.5534|
|1.32–1.33|.4774|
|1.33–1.34|.4107|
|1.34–1.35|.3518|
|1.35–1.36|.2997|
|1.36–1.364|.3546|
|1.364–1.37|.2756|
|1.37–1.38|.2085|
|1.38–1.39|.1758|
|1.39–1.40|.1447|
|1.40–1.41|.1167|
|1.41–1.414|.1492|

Exact weighted I addition 295627801/5000000000; total 8354775877/20000000000. Low strip addition 3468665573/10000000000; total 31838435049/20000000000. Companion passes exact checks and finite diagnostic on v<=20000 (4924 positive triple uniqueness cases, no incompatibility violation). This finite test does not prove arithmetic distribution.

## First remaining lock / next action

Analytic review pending, including the fixed-number extension and full prior short-residual proof. Conditional on these, the new minimum-of-overlapping-caps choice must be implemented in the actual joint certificate; pure BV subtraction alone is not net gain. Neither high-t independent estimate nor unmarked cap26 was proved. Global genuine V_(16,rest)^+<=.296 and Omega remain open. No Lean/lake available. No paid API calls, reruns, workflow/main changes.
