# Mur II. Selected-set bounds on six full height ranges through P^(9/5)

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, complementary bands, deterministic counts
- **Status:** proposed proof for independent review. No assertion for a specified height or a numerical starting threshold.
- **Assumptions:** as in [ratio-paths](https://github.com/paulbado/Goldbachproof/blob/395a6c8c521c8fe7745fb3851cee3c212d46bae5/research/proposals/chatgpt-2026-12-23-ratio-paths.md), including ordinary PNT, the integral and squarefree Weil inputs to H++ (Iwaniec–Kowalski Cor. 11.12 per the audit), elementary sampling and divisor bounds. The maximum path length here is nine, fixed independently of P.
- **Dependencies:** ratio-paths §§1–4, [window-ratios §2](https://github.com/paulbado/Goldbachproof/blob/c121d83f376f1cb5577110f23635c081adbcc44b/research/proposals/chatgpt-2026-12-23-window-ratios.md), [local-scatter §§1–3,5](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md) and the kernel bound [#91 (3)](https://github.com/paulbado/Goldbachproof/blob/19fce72b9e65c1821f0f6d6d3b7c4c372c4bd64f/research/proposals/chatgpt-2026-12-23-local-energy.md). We change both the scale budgets and the permissible number of edges.

## Statement

Let V(N) count odd primes l<=P for which N-l has a prime divisor >P. For sufficiently large prime P and each line below, every subset E of at least ceil(P^m) even heights in the FULL range [P^(5/3),P^B] satisfies

    mean_(N in E) V(N) >= .006 P/log P.                                 (1)

| B | m |
|---|---|
| 1.690 | .730 |
| 1.714 | .750 |
| 1.744 | .770 |
| 1.775 | .790 |
| 1.789 | .800 |
| 1.800 | .805 |

Thus the number with V(N)<=.005 P/log P in each full range is strictly below P^m. In particular no logarithmic loss is needed for the sum of the dyadic counts. These are simultaneous upper bounds on the cardinality of the set, not exclusions at every even N.

## Proof or derivation

### 1. Split the logarithmic height range

It suffices to consider exactly ceil(P^m) selected heights. First work on one elementary band at a time with the parameters below. The first two bands together use m=.730. For a later line use its m only on the newly added band and use the previous assertion on the earlier prefix as explained in §4.

| from | through | m | c0 | d | tested cells | certified lower mean in normalized units before o(1) |
|---|---|---|---|---|---|---|
| 5/3 | 1.672 | .730 | .229 | 2 or 3 | 282 | .00996 |
| 1.672 | 1.690 | .730 | .2228 | 3 | 828 | .00740 |
| 1.690 | 1.714 | .750 | .209 | 3 | 1032 | .01689 |
| 1.714 | 1.744 | .770 | .178 | 4 | 1110 | .01026 |
| 1.744 | 1.775 | .790 | .147 | 5 | 961 | .01426 |
| 1.775 | 1.789 | .800 | .128 | 6 | 378 | .02251 |
| 1.789 | 1.800 | .805 | .087 | 9 | 209 | .00664 |

Use d=3 on the first line if c<=.220, otherwise d=2 there. Partition each elementary band in exponent into consecutive intervals [k,K] of length .001 from its left endpoint, clipping the last one. Assign boundaries once. Inside each use dyadic blocks [X,2X] starting at P^k, clipped to P^K. This ensures

    P^k <= X <= P^K,       N in [X,2X] and N<=P^K.

Using the lower endpoint k for separation and the upper endpoint K for the cost is essential. The actual half heights and centers are comparable to X. The number of blocks is O(log P) with constants independent of the selected heights.

In each block partition half heights into windows of length P as before. Form one light group of all windows with occupancy less than P^(m-c0). For the rest take successive c=c0, c0-.005, ... while c>0, put h=max(c-.005,0), and use occupancies from P^(m-c) up to P^(m-h), assigning boundaries once. Include the terminal occupancy even if it exceeds P^m by rounding. The light group uses h=c0. For any group we have max occupancy <=2P^(m-h), and in each nonlight group the number of windows is <=2P^c. Discard groups of size below P^m/(log P)^2. Since there are O(log P) groups the fraction lost is o(1).

### 2. The two scale checks in the path argument

Put a=(1+m)/2-.0001. In all groups 2a<1+m and K<2a. Thus the first powers through P^a cost at most a+o(1) by #92 §1, absorbing the two logarithms from the group size. Write Q=P^t.

On nonlight groups set

    f=m-c/(2d),      z=1+(f-K)/2-.0005,
    v=min(.999,(5-K+6f)/8-.0005),    u=(5-K-2v)/6-.0002.

Apply the proof of ratio-paths on a<=t<=v with the following changes, verified by exact inequalities in the companion.

1. The approximation tolerance for window ratios in a numerator block of size B' is still O(S/(B' X)), with S=H P P^(3xi), H=UQ/P. We have z+v<k and u+a>1, so S=o(X) and H grows by a power for P^u<=U<=P^z. The derivative sampling uses X/P for the actual block. In the path estimate (6), bound P/X by P^(1-k). All path constants may depend on d. A fixed d-fold divisor count remains P^o(1). The product argument requires only

       d c < k-1,       c+z+v-k < c/(2d).

   Indeed for J<=P^(c(1-1/(2d))) the term C J^d P/X costs at most P^(c/2) by the first condition. Here C counts windows. For larger J apply the single-edge estimate (5) using the second condition. Thus the operator bound survives unchanged for these longer paths.

2. For the resulting squared remainder (7) use X<=P^K. The necessary strict comparisons are

       v-u<f,       K-1<f,       v+z<1+f,       K+2z<2+f.

   They give a fixed power saving including the term X P/M after the operator loss. For b<=P^u the H++ proof in #92 §3 now gives off-diagonal cost at most P^(O(xi)+o(1)) U^(3/2) sqrt(Q) P^((K-1)/4) because V0 is at most a constant times X P^(xi-1). For suppression of the zero frequency use 2u+v<k. The inequality 6u<5-K-2v handles this new cost. All level exponents are below the prime scale and t<=.999.

This gives profile 2/z over [a,v]. In the light group put v=a and z=.5 with no path step.

### 3. Remaining estimates

Define

    lambda(t)=2+h-2t-.0002,
    w=max(v,min(1,(3/5)(2+h-.0002-(5-K)/6))).

For v<=t<=w the Fejér estimate uses X<Q² by K<2a. The weighted pair mass is at most 6P^(m-h)/M. Thus both squared remainder exponents are less than two by 2t+2lambda-m<2 and 2t+lambda-h<2, with 0<lambda<.5. This gives profile 2/lambda. The inequalities are affine in t, so checking endpoints suffices.

For w<1 use H++ with limiting level (5-K-2t)/6 until 1-tau. Zero-frequency suppression requires (5-K+t)/3<k, which follows from k>=5/3, K>=k and t<=1. The switched tail from #77 §1 costs at most 8(1/(2-K-tau)-1/(2-K))+o(1) for any sufficiently small fixed tau. Its q-interval lengths are at least P^(2-K-tau), still polynomial since K<=1.8. Higher powers are negligible pointwise using sqrt(2X) log² P=o(P). The light group can use the Fejér profile through t=1 when w=1.

Consequently the limiting mean supported log mass divided by P is at most

    C0=a+2(v-a)/z+log(lambda(v)/lambda(w))+6 log(1+2(1-w)/(3-K)).

Each fully supported row costs at least log(P^k-P). Hence the normalized mean of V is at least 1-C0/k-o(1). The script evaluates all 4,800 cells using the rational upper series for log through power 21 with tail bounded by 2 y^23/(23(1-y²)), y=(x-1)/(x+1). It checks 1-C0/k>.006 in every cell, with the worst bound above .00664. Parameters lie in a finite set, so slacks, smoothing limits and o(1) are uniform. The mesh is a partition with one-sided bounds on every intervening height.

### 4. Return to the full range

For the first prefix the two elementary bands use the same m. Restore the o(1) discarded proportion with the lower bound V>=0. For each later prefix, if fewer than ceil(P^m_previous) of its selected heights are in the earlier prefix, those earlier heights are o(P^m) and can be discarded. Otherwise the previous lower bound applies to their mean. More precisely the induction preserves the common lower bound .00664-o(1) at each step, so discarding o(1) fractions cannot exhaust the slack. On the new band use the estimates just proved. Weighted averaging gives (1).

## First unsupported estimate / gaps

No individual prescribed-height estimate follows. In this proof a nonlight group requires K-1<f. At K=1.8 and m=.805 with c=.087 and d=9 the margin is only 1/6000. The argument has no uniform continuation toward K=2 at these parameters. Small-prime thresholds and constants in the analytic errors have not been made numerical.

## Quantitative gain (or quantified obstruction)

The .730 exponent now holds through P^1.69 with a smaller mean constant, and all prefixes through P^1.8 have an absolute exceptional exponent at most .805. These statements control selected subsets across dyads and across different residues. They do not replace sharper estimates for individual large-step ranks.

The script also checks 392,441 even heights over ten primes, evaluating the worst subset on 66 nonvacuous prefix tests including the internal 1.672 split. The least scaled mean was .55734 or larger. The finite scans and rational calculations do not establish the analytic estimates. No Lean verification of this extension is claimed.

## Next action

Reduce the sampling loss X P in the second moment, especially where K-1 approaches the effective selection exponent f. A bound at a prescribed height needs a different input.
