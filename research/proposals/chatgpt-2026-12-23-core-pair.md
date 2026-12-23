# Mur II. A larger internally supported collection of deficient rows

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** #1, collective deficits CD3
- **Status:** conditional corollary of the analytic inputs below, including proposed #75. No unconditional exclusion of bad families.
- **Assumptions:** H⁺⁺, theorem thm:hpp of the paper and docs/hooley-large-residue.md §9 on compact intervals. The short top tail and LCM estimate use #71 at 5277553a6b6c4588c2cbda72e1133b86b58df792 part II with gamma=.039. Low-modulus and higher-power repetition use #58 §4 (BT and Akbary–Hambrook Cor. 1.4 (1.3), arXiv:1309.2730v2). PNT and Mertens. Geometric deletions assume (1) of #75, head e07b7dd149c037385aa99dbb774ceed12b1b4c73.
- **Dependencies:** PR #75 is the parent of this branch. [API Cycle 3](https://github.com/paulbado/Goldbachproof/actions/runs/51148832790) CD3 for comparison and graph pruning. No transfer to the entire original interval up to 1.67 is claimed.

## Statement

Let K=log N/log P tend to 5/3 from above, P prime and N even. If all odd prime rows N-ell (3<=ell<=P) have every prime divisor <P, then under the stated inputs at least **.22 P/log P** distinct deficient rows admit one selected prime pair q<r each with

    P^(.5+d) <= q < P^.79,   q P^d <= r <= P^(1-d),
    (N-ell)/(qr) >= P^d,     d=1/2000.

Inside this very collection each used prime v belongs to at least .015 P/(v log P) selected rows. Deficient means no private prime-power certificate. The raw proportion of rows with at least two bases above sqrt P is at least 7-sqrt(45)-o(1) before deletions. The latter bound does not need #75.

## Proof or derivation

Normalize counts by L/P with L=log P. Let s be the sum of log p/L of the distinct bases in (sqrt P,P] on a row. Under badness its aggregate is at least 7/6-o(1). Indeed the product of rows has log (K+o(1))P. The log LCM is o(P) because there are O(P/L²) primes below P/L and only O(P log L/L²) present bases above that cutoff by the top O(log L) dyads of #71 II. Each maximal power contributes at most KL. Of the remaining repeated log mass, higher powers cost o(P) and first powers up to sqrt P cost at most (.5+o(1))P by #58 §4. Repeated first powers above sqrt P are bounded above by the full distinct-base log sum.

Write p for the normalized count of rows with at least two bases and m=1-p+o(1) for the remaining normalized count. On these remaining rows s<=1. For every fixed 0<y<=1/3 the normalized count of such rows with s>=1-y is at most

    integral_(1-y)^1 12 dt / (t(10/3-2t)) + o(1) <= 9y + o(1).

Apply H⁺⁺ to the log-weighted first marginal on compact intervals with a fixed upper height 5/3+epsilon and then decrease epsilon to zero. Divide by t by partial summation. For t>1-tau use #71 II, at most 2 log(1+tau/.039)/(1-tau) in counts, then let tau decrease to zero. The second inequality uses t(10/3-2t)>=4/3 on [2/3,1].

Along any subsequence on which p converges to p0, the layer-cake integral of 1-s over nonpair rows has lower limit at least

    integral_0^(1/3) max(0,1-p0-9y) dy = (1-p0)²/18

by Fatou. Pair rows have s<=K. Thus 7/6 <= 1+(2/3)p0-(1-p0)²/18, giving p0>=7-sqrt(45)>.2917.

For any fixed polygon of sorted exponents t<u the normalized count of its pairs is bounded by the integral of 12/(tu) by #75 using upper sums. Put a=5/3, z=.79. Discard every row with any pair in any of these regions. Costs are limiting upper bounds up to o(1).

| Region | Cost bound | Upper decimal |
|---|---|---|
| t>=z | 3(a-2z)²/z² | .03611 |
| t<.5+d | 24d | .012 |
| u-t<d | 48d/3 | .008 |
| u>1-d | 24d(a-1+d-.5)/(1-d) | .00201 |
| a-t-u<d | 12d(a/2-(a-1-d))/((a-1-d)(a/2-d)) | .00181 |

The first triangle has area (a-2z)²/4. The second and third regions have one width d and other lengths at most .5 and a/2-.5 respectively. In the top strip t<=a-1+d. In the last strip t>=a-1-d and u>=a/2-d, and for each t the u-length is at most d. For the exact cofactor test use log(N-ell)/L=a+o(1) uniformly and enlarge the strip by any fixed slack before taking its limit.

Every remaining pair row has no base above P^(1-d) by badness and deletion of the entire top-strip row. At most one row per prime can have a private power of that prime since it must attain a strict maximum valuation. Thus discard at most pi(P^(1-d))=o(P/L) more rows to ensure deficiency.

Choose one surviving pair per remaining row. Distinct rows cannot share the same pair since qr>P exceeds their difference. Repeatedly remove a vertex of current degree below .015 P/(v L), together with its incident edges. Each vertex is deleted at most once. By reciprocal-prime Mertens this costs at most .015 log 2+o(1)<.0105+o(1). The surviving edge count in normalized units is at least

    .2917-.03611-.012-.008-.00201-.00181-.0105-o(1) > .22

for large P. Every used vertex has the asserted degree in this same subgraph.

## First unsupported estimate / gaps

This corollary inherits the review status of #75. The first missing closing estimate is an upper bound excluding a graph of this density and internal degree under the simultaneous arithmetic restrictions at one N.

## Quantitative gain (or quantified obstruction)

At the limiting height, relative to Cycle 3, the retained count rises from .10 to .22, the separation and cofactor exponent from 1/50000 to 1/2000, and the degree constant from .01 to .015. This allows the smaller prime up to P^.79 instead of P^.76 and restricts K to a neighborhood shrinking to 5/3. At z=.76 the same calculation still retains more than .14 with d=1/2000 and degree constant .015, since 3(a-1.52)²/.76²<.112.

## Next action

Test a two-neighborhood incidence bound using that both endpoints of every retained edge must meet the degree threshold simultaneously. A single CRT count does not enforce this.
