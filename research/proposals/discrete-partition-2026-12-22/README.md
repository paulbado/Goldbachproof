# Arbitrary lattice partition countermodels — exact certificates

**Status:** finite lattice analogues, not continuous partition laws, not arithmetic BadFamilies, and not a closure of Wall II. This tests the full factorial hierarchy rather than the one-appendage or independent-core model classes.

Let \(K=5/3\), let \(n,m\) be positive integers, and write \(\Delta=K/n\). A partition \(p\) of \(n\) has counts \(C_j(p)\). The constraints are:

1. All parts \(j\le\lfloor 3n/5\rfloor\), hence all scaled parts \(j\Delta\le1\).
2. All factorial identities, with no restriction on the number of marked parts:
\[
E\left[\prod_j {C_j\choose a_j}\right] =
\prod_j \frac{1}{j^{a_j}a_j!},\qquad \sum_j ja_j\le m.
\]
3. For every lattice center \(j\Delta\in[2/3,1]\) the marginal \(E C_j\) is at most \(7.66\) times the length of its Voronoi cell intersected with \([2/3,1]\). This is a conservative lattice version of F's density cap, since \(\inf_{[2/3,1]}F(t)/t=1296/169>7.66\). No claim of a continuous density at fixed grid size is made.

## Exactly verified solutions

| n | m | cutoff mΔ | support | exact identities (including normalization) | max fraction of conservative marginal cap |
|---:|---:|---:|---:|---:|---:|
| 24 | 11 | 55/72 | 256 | 195 | < .6500 |
| 30 | 14 | 7/9 | 678 | 508 | < .6597 |

Each JSON contains a common positive integer denominator and a list of partitions with positive integer numerators. Run:
\`\`\`
python verify.py certificate-24-11.json certificate-30-14.json
\`\`\`
The verifier uses only Python's standard library, with exact integer comparisons and rational marginal checks. The certificate search was numerical, but these assertions are not numerical: all 703 identities, positivity, total mass, and cell cap checks passed exactly.

## Stable normalization for searching higher grids

For a partition \(p=(C_j)\), write the uniform permutation cycle-type probability
\[
w_p=\prod_j (j^{C_j}C_j!)^{-1}.
\]
Represent the unknown law as \(x_p=w_p y_p\), and divide the marked partition constraint by \(w_\lambda=\prod_j(j^{a_j}a_j!)^{-1}\). Exactly,
\[
\frac{w_p}{w_\lambda}\prod_j {C_j\choose a_j}=w_{p-\lambda},\qquad p\supseteq\lambda .
\]
Therefore the normalized constraints become
\[
\sum_{p\supseteq\lambda,\ \max p\le3n/5}w_{p-\lambda}y_p=1,\quad |\lambda|\le m .
\]
All coefficients are in [0,1] and RHS is 1, removing the factorially tiny targets that made the raw LP unreliable. I searched with \(0\le y_p\le20\) and minimized the maximum ratio to the conservative cells' caps. Then used a pivoted linear system of exact integers, fixed free coordinates to rational approximations, solved for remaining coordinates exactly, and independently checked the resulting probabilities. The cap on \(y_p\) is a search restriction only, not required by verification. The n=36,m=17 run timed out and n=30,m=15 returned an infeasible numerical result in the restricted search; neither is certified nonexistence.

## Why refining these certificates matters

Suppose such laws exist for a sequence \(n\to\infty\) with \(\liminf mK/n\ge\theta\) (and the cell cap). The decreasing scaled partitions live in the compact product space of nonnegative decreasing sequences of mass at most K. For any \(\delta<\theta\) their expected mass at sizes \(\le\delta\) is exactly \(\Delta\lfloor\delta/\Delta\rfloor\le\delta\) for sufficiently large n, by the first factorial moment. Thus a subsequential weak limit has mass K almost surely, not mass lost as dust.

For any fixed-order continuous test supported away from zero and strictly inside \(\sum t_i<\theta\), its factorial integral in the lattice law equals the ordered grid Riemann sum with weights \(1/(j_1\cdots j_r)\), including coinciding grid sizes via falling factorials of counts. Bounded continuous truncation on a region away from zero permits taking the weak limit; the Riemann sum tends to \(\int f\prod dt_i/t_i\). The uniform cell marginal cap passes to the limiting marginal on the interior (endpoint atoms excluded by the cell bound). Consequently an unbounded refining sequence would actually construct a universal continuous countermodel to the proposed moment-only obstruction. Two verified grids do not imply such a sequence.

The exact finite models demonstrate that the entire finite *lattice* hierarchy at cutoffs exceeding the .7652 appendage discriminator can be feasible without a distinguished appendage or PD core. Do not infer the same about the continuous hierarchy or the actual prime rows. They provide a sharp diagnostic: any genuine closure must either yield a continuous dual inequality robust under fine grids, or exploit additional arithmetic correlations excluded from the size-only relaxation. Independent audit and higher-grid work requested.