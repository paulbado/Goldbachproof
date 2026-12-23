# Mur II. Strong witness density on short windows inside every prime rank

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, prescribed rank versus exceptions at one height
- **Status:** proposed analytic corollary for audit, subject to the repository's H++ and top-tail inputs. No numerical P0. No proof for an isolated height.
- **Assumptions:** [Akbary and Hambrook, Cor. 1.4 (1.3), p.3](https://arxiv.org/pdf/1309.2730) with least-prime cutoff, ordinary PNT and partial summation. Pointwise H++ from docs/hooley-large-residue.md §9, manuscript theorem thm:hpp, in the precise form below. Short final tail via [#77](https://github.com/paulbado/Goldbachproof/pull/77) §1 at 638990b3e0fb23d77a4887353e685fc28301f0c3. The elementary progression sieve and sampling inequality are recalled below.
- **Dependencies:** [#83](https://github.com/paulbado/Goldbachproof/pull/83) at 62de7718a64cd419190f2738d59d77b8dd279565, only its Fourier identity, (4) and elementary sieve. Compare [#79](https://github.com/paulbado/Goldbachproof/pull/79) and [#64](https://github.com/paulbado/Goldbachproof/pull/64). No use of the signed proposals #80–81, EH or any mixed Burgess theorem.

## Statement

Let P tend to infinity through odd primes. Put L=log P, K=5/3, X=P^K, I the odd primes <=P, m=|I|. At each even height in [X,2X] let V(N) be the number of rows N-ell with ell in I having a prime divisor >P. Fix an arbitrary even step D comparable to P, including twice the preceding prime. Write H=ceil(P^h). A poor window comprises 2H consecutive terms of step D, all even and in the block, with average V at most .00015 P/L.

For each line of the table, the number of **pairwise disjoint** poor windows over all residues together is O(P^e L). The number of **all starts**, counting overlapping windows, is O(P^(e+h) L), still summed over all residues. In particular the latter bound holds even in the worst single prescribed residue.

| h | a | theta | e | e+h |
|---|---|---|---|---|
| .15 | .500 | .911 | .522 | .672 |
| .16 | .501 | .912 | 757/1500 | 997/1500 |
| .20 | .516 | .918 | .436 | .636 |
| .25 | .533 | .926 | .352 | .602 |
| .30 | .550 | .934 | .268 | .568 |
| 1/3 | .561 | .940 | 16/75 | 41/75 |

At h=.16 the exponent 997/1500 is below 2/3 by 1/500. Thus at h=.20 even in a prescribed parity-compatible rank only an O(P^(-23/750) L) fraction of possible starts can be poor. At h=.30 this improves to O(P^(-37/375) L). Every nonpoor window contains a positive fraction of heights each with at least .000075 P/L witnesses, since V<=m<2P/L eventually. For instance the fraction is at least .00003. The .15 row gives a packing result but no vanishing fraction in the worst residue by this calculation.

## Proof or derivation

### 1. A two-cutoff pointwise budget

Write t(q)=log q/L, n_N(q)=number of ell in I with q dividing N-ell. Define

    M(N)=sum_(P^a<q<=P^theta prime) log(q) n_N(q),
    M0=m sum_(same q) log(q)/q = (theta-a+o(1))P.

We claim, uniformly in the block,

    M(N)-M0 >= (g-o(1))P - 1.68 L V(N),
    g=K-.5-2 log(.5/(1-a))-(theta-a)-6 log(1+1.5(1-theta)).          (1)

The total log product over the rows is (K+o(1))P by PNT. Bases dividing N affect only ell=q and cost O(L²) including all powers. For other bases the sum of contributions with exponent j>=2 and q^j<=sqrt P is O(P/L) by the upper sieve below and convergence of sum_q log q/(q-1)². Above sqrt P use P/q^j+1, giving o(P) by the convergent series tail and O(sqrt(2X) L²) for the ones.

For a reduced class modulo q^j<=P^.561 one has the bound (2+o(1))P/(phi(q^j) log(P/q^j)). Indeed apply the elementary Selberg square of #83 §1 on progression indices of interval length U=P/q^j, using z=sqrt(U)/L^4. In that proof G>=phi(q^j)/q^j times the harmonic sum through z, and the coefficient bound d/phi(d)<<log L yields rounding error O(z² (log L)²). Restore at most z small primes, giving the stated constant. For q<=sqrt P apply Akbary–Hambrook with x=P, Q1=L^10, Q=sqrt(P)/L^10 on primes Q1<q<=Q. The sum of maximum counting errors is O((P/L^10+sqrt(P) Q+P^(2/3)sqrt(Q)+P^(5/6)L)L^(9/2))=o(P/L). The two omitted end bands cost o(P) by the upper sieve and weighted prime Mertens. Hence first powers through sqrt(P) cost at most (.5+o(1))P. The interval from .5 to a costs at most (2 log(.5/(1-a))+o(1))P by integrating 2/(1-t).

For clarity the only high-modulus inputs needed are the following upper bounds in units of P.

1. On every compact subinterval of [theta,1), H++ gives dyadic cost at t of at most (12/(5-K-2t)+o(1)) log(2)/L in the limiting level sense. One may take a fixed slight upper enlargement of K and a fixed level slack, then let both decrease to their limits. Here log N/L=K+O(1/L). The condition 2 lambda+t<log N/L for suppression of the zero frequency is strict at lambda=(5-K-2t)/6 since 5+t<4K.
2. Above 1-tau through 1 the switched two-form Selberg argument of #77 §1 gives cost at most 8(1/(2-tau-K)-1/(2-K))+o(1) for sufficiently small fixed tau>0. In its proof replace b by 1-tau and K there by log N/L. All cofactor and sieve lengths remain polynomial and the uniform coprimality summation is unchanged.

First sum on dyads through 1-tau, with boundary dyads of negligible cost by the progression bound at fixed distance from 1. Take the limiting levels, then tau to zero. Integration gives 6 log(1+1.5(1-theta)). First powers above P cost at most 1.68 L per witness row. This proves (1).

The script checks g>.0035 on all six lines by rational upper logarithm sums. Every H-term half-window inside a poor 2H-term window has average V<=.00030 P/L by positivity, so its mean M-M0 exceeds .001 P for large P. This applies to the H distinct starts at the first H terms.

### 2. The scale where fractions no longer fill the arcs

Split M-M0 into O(L) dyads R<q<=2R clipped to its support. On a dyad call the centered sliding H-term average E_R(n). Its exact expansion over primes q and 1<=b<q is

    sum_(q,b) (log q/q) A(b/q) F_H(Db/q) e(n b/q),

where A(x)=sum_(ell in I) e(-ell x) and F_H(x)=sum_(0<=i<H) e(ix)/H. Even if q divides D the identity is valid.

We give details of the variance because simply assuming the fractions equidistributed in arcs of length 1/(DH) would lose an essential term. Fractions in a dyad have spacing >=1/(4R²). By dual (4) of #83 with scale 2X,

    sum_(1<=n<=2X) |E_R(n)|²
      << (X+R²) L²/R² sum_(q,b) |A(b/q) F_H(Db/q)|².                (2)

Indeed a 1/(2X) arc has O(1+R²/X) points. The sampling inequality comes from averaging |F|² over each arc, adding the integral of 2|F F'| there and using Parseval, with the multiplicity as a factor. Split the circle again into DH equal intervals indexed by jH+r, 0<=j<D and 0<=r<H. On each interval the geometric factor is O(1/(1+min(r,H-1-r))). At fixed r the sum over j of the squared maxima of A is O(P m) by the same sampling inequality since D is comparable to P. Each interval contains at most O(1+R²/(DH)) fractions. Summing the squared geometric weights over r bounds the final sum of (2) by

    O((1+R²/(DH)) P m).

After Cauchy across dyads and m<<P/L, the number of disjoint poor windows is at most

    << L³ max_R (X+R²)/(R² H) (1+R²/(P H))
    << L³ ( P^(K-2a-h) + P^(-h) + P^(K-1-2h) + P^(2 theta-1-2h) ). (3)

Here each window used H distinct starts, each contributing at least (.001 P)². The maximum exponent is e in the table. To obtain the stated sharper logarithm, take the square root of (2) and sum norms by the triangle inequality before squaring. The count is then bounded by a constant times

    L/H (sum_R (sqrt(X)/R + 1) (1 + R/sqrt(P H)))²
       << L ( P^(K-2a-h) + L² P^(-h) + L² P^(K-1-2h) + P^(2 theta-1-2h) ).

Indeed the first and last geometric sums cost only their extreme terms. The two middle exponents -h and K-1-2h are strictly below e on each line, so the extra L² is absorbed. This proves the packing assertion. Select a maximal disjoint family of poor windows. Every other poor start is within fewer than 2H steps on either side of a selected start in the same residue. This proves the claim for all starts. Each compatible residue has order P^(2/3) possible starts, proving the stated fractions.

### 3. A separate route without H++

Set h=.32, a=.501 and theta=.992. Here retain only the switched two-form upper bound of #77 §1 above theta. The same proof gives (1) with

    g=K-.5-2 log(.5/(1-a))-(theta-a)-8(1/(1+theta-K)-1/(2-K)) > .081.

For this version use the much stronger poor-window threshold .02 P/L. The mean on any H-term subwindow is at most .04 P/L, leaving a discrepancy coefficient above .081-1.68(.04)>.013 before vanishing errors. No argument involving Kloosterman bounds or the high-modulus dispersion profile is needed. The four exponents in (3) have maximum 517/1500, from K-2a-h. The number of poor starts is O(P^(997/1500) L), a fraction O(P^(-1/500) L) even within one prescribed compatible residue. This separate estimate makes a different tradeoff between window length and witness count.

## First unsupported estimate / gaps

For h=.20 or .30 a sublinear exception count per residue still allows specific starts to fail. The term P^(K-2a-h) in (3) comes from arcs too short for Farey spacing alone to give a density saving. The method also needs the stated deterministic endpoint bounds. No inference is made about every isolated height.

## Quantitative gain (or quantified obstruction)

At h=.30, since .00015 is strictly below the .0004 threshold in #81, applying the .809 exceptional exponent of #81 alone and charging disjoint poor intervals by their length would give exponent .509. Here the exponent is .268 using the older H++ input. In contrast to #83, the threshold on the number of witnesses is of order P/log P. The price is allowing the whole prime range above P, restricting to the critical block, and invoking analytic upper estimates.

## Next action

Seek a gain against the sparse-arc term while retaining both cutoff choices. The companion checks all six budgets and exponent maxima as rational inequalities. It also compares 1,376 centered divisor averages with the exact Fourier expansion numerically, including the cases q dividing D. Lean verification in #83 concerns the shared finite packing step only.

## Critical-block stress test

With `--critical` the companion uses NumPy and a sieve of all multiples of primes >P. For P in {101,211,503,1009,2003,4001,8009}, D twice the preceding prime, h=.20, it scans all 995,142 valid starts over the seven critical blocks, including all compatible residues. The smallest observed window average of V times L/P was about .65757 at P=8009. There was no poor window. This finite observation neither supplies an effective P0 nor supports eliminating the exception term without proof.

## Refinements of the prescribed rank

For cP<=D<=C P^(1+d) the same sampling proof replaces P m by O(P^(1+d) m) in the first term of the final sum of (2), while D cancels out in the second term. Consequently the four exponents for the count of all starts, allowing the coarser L³ loss, are K+d-2a, d, K-1-h and 2 theta-1-h. There are at least order P^(K-1-d) starts in each compatible class for the parameters below. The script checks that all four exponents are below K-1-d by at least 1/600, with g>.014. Thus the poor-start fraction is O(P^(-1/600) L³) even for an arbitrary such refinement. The row threshold is the original .00015 P/L.

| h | d | a | theta |
|---|---|---|---|
| .20 | .020 | .521 | .922 |
| .25 | .045 | .546 | .935 |
| .30 | .070 | .571 | .947 |
| 1/3 | .085 | .586 | .956 |
| .40 | .120 | .621 | .972 |

At d=.1668, h=.4998, a=.66690 and theta=.99978 use the switched budget instead. The four disjoint-window exponents (subtract h from the above) are all at most -1/25000. Integrality therefore rules out every such poor window eventually. The standalone note chatgpt-2026-12-23-all-rank-windows.md gives a simpler direct proof with a stronger conclusion and a wider height band.
