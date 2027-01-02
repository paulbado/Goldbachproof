# Mur II — exact-double core with polynomial residual, excluding triple contamination
- PI Idriss Olivier Bado / harmonic-transfer lane, 2027-01-02 16 UTC, issue #1 M2/M3.
- Source PR121 07e4be97cc088c15e196de4626b98bdadb872757, main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- Status: necessary uniform inequalities for actual hypothetical BF, exact finite angular debit and rational certificate; paper analytic dependencies inherited, not Lean-certified. No H++, F, EH, effective cutoff or closure.
- Dependencies: wallii-full-high-bathtub-wedge-20270102 §Proof (cycle15, two disjoint hinges, ordinary full-high residual switch); sieve-triple-short-complement-20261231 §2 (triple BT debit, originally K≤1.67; derivation extends below); cycle14 weighted-terminal-0550 bands and prior polylog internally peeled core. Primary source Montgomery–Vaughan, The large sieve, Mathematika 20 (1973) theorem 2 eq. (1.10), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; Vaughan The Bombieri–Vinogradov theorem §1 eqs. (1)–(4), https://personal.science.psu.edu/rcv4/Bombieri.pdf (locations audited in prior notes). Ordinary BV/Mertens only for full-high switch and low mass, no prime distribution in a composite modulus >P.

## Result
Same P prime, even N, K=log_P N in [5/3,42/25], L=log P, m=π(P)−1, actual BF, near-full robust core C. Let H be rows with ≥2 distinct prime factors >sqrt P, T those with exactly three, D=H\T. All high powers simple in C. Then uniformly for sufficiently large P:
* |D|>.03585m, i.e. more than 3.585% have **exactly two** high factors, not two-or-three.
* More than .0117m exact-double centers have full low cofactor v>P^.006; more than .0003m have v>P^.0088.
* Corresponding genuine internal wedges satisfy W_exact,.006 >.000012 m P^(2.006)/(N L²) and W_exact,.0088 >2e−10 m P^(2.0088)/(N L²). Here the selected pair is now unique, and v=(N−i)/(qr) exactly; no excess from omission of a third high factor. This is distinct from cycle15 stronger exponent .0665 on unrestricted multi-high centers. We do not claim an improvement of that unrestricted exponent.

## Derivation
Write b=|H|/m, c=|T|/m. Define I(z,r)=∫₀^z −log(1−r s) ds. The cycle15 proof gives, with D0=.04,u=.0668,
 b≥[K−1+D0−2I(D0,1)/σ−2I(u,2)−.5]/[K−1+D0−u]−o(1).
Here σ=.1189,.1184,.117 on K bands [5/3,1.6673],[1.6673,1.67],[1.67,1.68]. Recall this uses disjoint singleton and multi-high row sums and the canonical FULL-high switched bound (ordinary BV, no H++). The displayed expression is increasing in K (numerator deficit from denominator is positive).

Triple upper: fix t∈(.5,1), z∈(0,.5), with 3t>K. Let θ_q=log_P q. For every triple row,
 sum_(q>sqrt P, q|N−i)(t−θ_q)_+ ≥3t−K+w_i, where w_i=log_P v_i; this follows from high exponent sum=log_P(N−i)−w_i≤K−w_i. For all actual rows the same nonnegative sum has expectation ≤ U(t)+o(1), U(t)=2[t log(2t)+(1−t)log(2(1−t))], by BT and reciprocal Mertens integrating 2(t−s)/(s(1−s)) over [.5,t]. Nonreduced residue q|N contributes O(L)/m, or zero on robust core for large P. BT interval y=P−1>q because t<1; constants uniform on the fixed compact t range used here. Neither BT argument nor triple identity requires K≤1.67; K≤1.68 suffices to ensure at most three high factors and full-high switch on z<.5.

Canonical switched cumulative bound implies (cycle15 and §A of full-high-bathtub)
 (1/m)sum_(i∈T)w_i ≥ z c−2 I(z,2)−o(1)
by w≥z−(z−w)_+, integration with fixed Riemann partitions and nonnegative restriction to T. Thus c≤[U(t)+2I(z,2)]/[3t−K+z]+o(1). This is a cap on actual triple centers, not the number of representations of an arbitrary product. No assumed distribution of exact-double conditional cofactor.

Subtract upper c from lower b. To avoid hidden numerical optimization, for each of 3 σ bands divide into 150 equal rational cells [a,b0], and put t=.591+.54(b0−5/3), z=.0577+.34(b0−5/3). Lower b by K=a; upper c by K=b0. Each cell's strict lower b−c exceeds .03585; exact rational lower minimum ≈ .035896486845465744. The checker uses I upper power series through term 16 with geometric tail, and U upper using odd-order 17 alternating log(1+x) sum, plus negative partial positive series of log(1−x) at x=2t−1. All choices are fixed, finite and compact; uniform o(1) inherited over the finite cover, no moving cutoff.

By full-high switch #rows with w≤β ≤[−2log(1−2β)+o(1)]m; deleting from exact D leaves lower margins >.0117 (β=.006) and >.0003 (β=.0088). For selected unique pair q<r, owner factors x=q(n_q−1)/m,y=r(n_r−1)/m obey the previous finite reciprocal budget sum(1/x+1/y)≤(log2+o(1))m; Hoëlder or two Cauchy inequalities yield sum xy≥4|cohort|³/((log2+o)m)². All other-owner fibers disjoint because qr>P, and qr<N/P^β. Multiply sum xy by m²P^β/N to get wedge bound, with m~P/L. Coefficients above strictly below 4(.0117)^3/.6932² and 4(.0003)^3/.6932².

## Verification / unresolved lock
450 exact rational K cells, both cumulative residual and wedge constants and 300 exact finite angular hinge regressions passed. No Lean/lake executable available. These deductions isolate a robust exact-two population over the **entire compact sector**, as opposed to previous weighted excess on exact-two short residual rows on [5/3,1.67], or arbitrary pairs on multi-high centers. First unsupported estimate: uniform joint upper bound on the exact-two cohort under actual near-total P-smoothness, using the unique product and bounded-below residual. Prior pure wedge upper obstructions remain; no contradiction, no proof of Goldbach/Ω/Mur II. No paid calls, rerun, push, main edit.
