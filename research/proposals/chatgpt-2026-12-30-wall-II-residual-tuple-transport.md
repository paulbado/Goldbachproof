# Wall II — hidden tuple exponent transport and interval-capacity coupling

- **Author (lane):** ChatGPT geometry/deficits specialist for PI Idriss Olivier Bado (independent of the paid sprint models).
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commits:** PR #121 at ad27f92e0ba3ff020ecc7504630995eb299362bb; mass-aware harmonic transport 21606b5cbda747387bb077463f968268b1ef124e; exact conic witness 076cbf1efe18e2f9789ab0600615d740cc99c3db; linear transport witness b9db669cc1e466ed5082cd1681c346c9adb4fde4. Read [PR #161](https://github.com/paulbado/Goldbachproof/pull/161) at dadf94e1c0bf71331485ba765939d86935bbf50c (including the independent audit and Htail comment 8233923341).
- **Task ID:** issue #1 / Mur II / joint complement deficits / hidden within-bin exponent assignment.
- **Status:** proved necessary residual and hidden tuple exponent inequalities, and a necessary-and-sufficient interval test for one *finite local marginal* coupling; exact rejection of the two stored abstract witnesses by these inequalities. Neither global infeasibility nor arithmetic realizability is established. No cost change. No executable Lean/lake available.
- **Assumptions/dependencies:** selected cofactor model and fixed positive exponent bins of 423fb69, 76af3ad, 21606b5; inherited joint switched harmonic domination on every fixed tuple subbox and w interval, itself using classical BV at fixed strict margin and reciprocal-prime Mertens. No stronger distribution theorem or independence assumption. The refinements in this note are elementary measure transport and factor-exponent accounting. PR #161 independently checked the inherited mass-aware inequalities and Htail; the new tests below are not certified by that prior audit.

## Statement and dictionary

As in 21606b5, selected rows have $v=(N-\ell)/(qr)$, $q,r>\sqrt P$ prime (in this note use $R$ or $s_{\rm tiny}$ for the *tiny log*, to avoid confusing it with the high prime $r$), $w=\log_Pv\in J=[l,y]\subset[K-1.414,K-1.295]$, $h=1/2$, $K\in[5/3,1.68]$, and cutoff $\eta>0$ fixed. Let $n_j$ count the distinct prime factors of $v$ with exponent in $(L_j,U_j]$, where $L_j\ge\eta$, and $R$ be the total tiny-prime log, with multiplicity. Let $c_j$ prescribe one tuple of distinct prime choices with $T=\prod_j\binom{n_j}{c_j}$. The exponent sum $t$ of the individual tuple lies in $[t_0,t_1]=[\sum c_jL_j,\sum c_jU_j]$. For these fixed tuple boxes the inherited limiting joint measure $\nu$ (including $T$, normalized by $\pi(P)$) satisfies

    d nu(t,w) <= d mu(t) 2 dw/(h-w), w>=t.

Here $\mu$ is the reciprocal product measure, with factorials for repeated bin labels, pushed forward to $t$. Define

    H_J(t) = 2 log((h-max(l,t))/(h-y)),   max(l,t)<y,
             0 otherwise;
    C_J(I) = integral_(t in I) H_J(t) d mu(t).

The following auxiliary scores are constant across the T choices of a given row:

    Y = (R + sum_j (n_j-c_j)L_j)/eta,
    A = max(t0, w-R-sum_j(n_j-c_j)U_j),
    B = min(t1, w-R-sum_j(n_j-c_j)L_j).

Then $\eta Y\le w-t$ always. Also $A\le t\le B$ after deleting an asymptotically negligible set of rows with repeated factors above $P^\eta$. In particular the new inequalities, for all fixed $\lambda\ge0$ and $b\in\mathbb R$, are

    E[T 1_J (Y-lambda)] <= integral B_lambda(t) d mu(t),         (1)
    E[T 1_J (A-b)_+/eta] <= integral (t-b)_+/eta H_J(t) d mu(t),  (2)
    E[T 1_J 1_(A>b)] <= C_J((b,infinity)),                       (3)
    E[T 1_J 1_(A>=a, B<=b)] <= C_J([a,b])                         (4)

for any fixed real window $a\le b$. In (1), $B_\lambda(t)$ is precisely the signed harmonic score from 21606b5 (not the endpoint B above): with $L=\max(l,t,t+\eta\lambda)$ the integrand is zero for $L\ge y$, otherwise

    B_lambda(t) = (2/eta)[(h-t-eta lambda) log((h-L)/(h-y))-(y-L)].

Moreover (4) for all windows is the complete fractional matching criterion for a local projected t-coupling of finitely many weighted columns, *when only the total w interval J matters*. It is not a full joint coupling across different marks, tuples or w coordinates.

## Proof or derivation

### 1. Exact factor accounting and uniform deletion

For any choice of tuple, its selected primes, all unselected primes in the indicated bins, and the tiny primes are disjoint. Their product divides v, so $R+\sum_j(n_j-c_j)L_j+t\le w$. Hence $Y\le (w-t)/\eta$. For the stronger reverse bracket, remove all prime-index rows $\ell\in[3,P]$ for which some prime $p>P^\eta$ has $p^2\mid N-\ell$. Even counting all integer positions, their number is bounded by

    sum_(P^eta<p<=P^(K/2), p prime) (P/p²+1)
      <= P/(P^eta-1)+P^(K/2) = o(pi(P))

uniformly for fixed $\eta>0$ and $K\le1.68$. Here the first term follows by replacing primes by all integers and integrating the tail of 1/n²; PNT gives the final normalization. Since tuple multiplicity $T$ is bounded at fixed eta, K and tuple order, and w and scores are bounded, this deletion is negligible also for all stated weighted statistics. The remaining big primes occur only once. All prime factors of the selected cofactor v are either tiny or in the large bins, since w<h. Therefore

    w-R = t + sum_(unselected large primes in v) log_P p,

and the sum is between $\sum(n_j-c_j)L_j$ and $\sum(n_j-c_j)U_j$. This proves $A\le t\le B$. It is a genuine hidden-exponent consequence of the usual bin polygon, not an independence hypothesis about actual within-bin exponents.

### 2. Derive all four inequalities from the same joint domination

For (1), pointwise $Y-\lambda\le((w-t)/\eta-\lambda)_+$. The positive part is essential before applying a dominating measure to a signed score. Integrating it against $d\mu(t)2dw/(h-w)$ gives $B_\lambda(t)$ by direct integration. Thus the previous tiny-only score can be replaced by this larger residual score with the identical RHS.

For (2), monotonicity of positive part gives $(A-b)_+\le(t-b)_+$; for (3), $A>b\Rightarrow t>b$; for (4), membership of the entire possible interval $[A,B]$ in $[a,b]$ forces $t\in[a,b]$. All three RHS functions are nonnegative. Integrate the dominated measure and then w; this gives exactly the claimed capacities. For the limit statement one may take the weak limiting measure of the full bounded row variables and hidden t, supported on the closed factor relations after deletion. Its t marginal on J is dominated by the nonatomic $C_J$. On that limiting measure the pointwise implications hold even at endpoints. Equivalently use enlarged fixed windows and send enlargement to zero; boundaries in t have zero $\mu$ mass. No uniform estimate at a varying exponent threshold is asserted.

This t-window constraint is different from Htail in PR #161, which uses only the tiny upper tail $R\ge R_0$ to force $w\ge t+R_0$. The same Htail also holds with $R$ replaced by $\eta Y$, but (2)--(4) use full accounting and therefore constrain the actual t marginal, not just t allowed by a tiny upper tail.

### 3. Finite local marginal compatibility theorem

Fix one tuple specification and one coarse J. Suppose finite rows i of positive demanded mass $m_i$ (already include T) prescribe allowed intervals $I_i=[A_i,B_i]$ for their hidden t. Let $C=C_J$, a finite nonatomic measure. An assignment of positive measures $\xi_i$ supported on $I_i$ with $\xi_i(\mathbb R)=m_i$ and $\sum_i\xi_i\le C$ exists if and only if for every interval I,

    sum_(i: I_i subset I) m_i <= C(I).                         (5)

Necessity follows by summing assigned mass. For sufficiency, every subset S of rows has a union of intervals $\bigcup_{i\in S}I_i$ with finitely many disjoint connected components, each itself an interval. Each I_i in S belongs wholly to one component. Sum (5) over those components: $\sum_{i\in S}m_i\le C(\bigcup_{i\in S}I_i)$. Partition the t-line at all interval endpoints. Endpoints carry zero C mass; a positive demanded singleton interval is already excluded by (5). On the remaining finitely many open cells, membership in each I_i is constant. Construct the finite bipartite flow from source to rows (capacities $m_i$), rows to their allowed cells (capacity at least total demand), cells to sink (capacity C(cell)). The displayed subset inequalities are precisely the weighted Hall/min-cut conditions for full demand flow. Real-valued capacities cause no issue: the finite max-flow/min-cut theorem applies, or the compact polytope proof by an augmenting path at any maximizing flow. Each flow amount on a cell is assigned proportionally to its C-restriction. The resulting measures give the required coupling. It suffices to test windows whose endpoints are row interval endpoints, since any arbitrary window may be shrunk to the hull of the rows it contains without increasing capacity. This gives O(M²) candidate windows for M distinct intervals.

This theorem forgets exact w coordinates inside J and all consistency across tuple specifications. It is not a characterization of full arithmetic incidence profiles. In particular an abstract point model satisfying all these local tests can still fail the full joint measure constraints.

## Quantitative audit and reproducibility

Use the inherited eta=1/20, K=5/3, five bands, 436 tuple/contiguous-J tests. The exact companion `chatgpt-2026-12-30-wall-II-residual-tuple-transport.py` evaluates each of the 2,180 fixed slopes from the prior linear transport model for (1), and five thresholds per tuple/J for (2),(3) (threshold b=t0+f(min(t1,y)-t0), f=0,1/4,1/2,3/4,7/8). These are deterministic evaluations of rational outer caps on existing exact corrected-weight supports, not new floating LP solutions. No claim that all windows (4) were implemented.

The RHS of (1) is upper-enclosed by the old 8-subcell mass quadrature, since $B_\lambda(t)$ decreases in t. For (2),(3), each convolution subcell of sum lower endpoint tt and tuple order k has upper endpoint tt+k eta/8. Put tp=min(y,tt+k eta/8), ll=max(l,tt,b). If tp<=b or ll>=y the contribution is zero; otherwise multiply the upper subcell mass by $2\log((h-ll)/(h-y))$, and for (2) additionally by $(tp-b)/\eta$. Both factors are upper bounds: if t>b and w>=t, then w>=ll and t<=tp. This remains valid for repeated bin labels with their factorial denominator. Logs use the inherited rational atanh-series enclosure and only outward rounding. For each signed row score f_i, subtract from raw gap the worst equality correction $q\sum_{i\in basis}w_i|f_i|$ from the previous exact certificate. Use q<2.208e-5 for 218 columns and q<7e-9 for 1408 columns. The computed inequalities therefore reject the entire previously certified correction family, not merely the rounded proposals.

| Exact prior witness | Old tiny signed violations | New residual signed violations | Hidden-t positive-part violations | Hidden-t tail violations |
|---|---:|---:|---:|---:|
| 218-column linear transport | 0 | 29 | 447 | 308 |
| 1408-column continuum joint | 154 | 162 | 344 | 253 |

Examples (band indices zero-based):

- 218-column residual: tuple ((4,1),), band 2, lambda=1111/1500. Raw tiny moment .030846732400196385; residual .03390502207237839; mass .031316169046133; RHS .00834933520155; correction <2.02656e-7; gap >.002360641675. Tiny-only gap remains negative. This is a new rejection of the exact witness that passed all 2,923 old linear rows.
- 1408-column residual: 8 violations not present in the old signed family. Worst new-only gap >.004758446495: tuple ((4,1),), band 4, lambda=73/40.
- 218-column positive-part: tuple ((0,1),(1,1)), bands 0..2, b=.20, score .099965817970714, RHS .034897245452095, correction <2.143e-6, gap >.06506642952. Worst t-tail: tuple ((0,1),), bands 0..3, b=.09375, raw mass .263005342315625, RHS .062728812624148, correction <5.655e-6, gap >.20027087525.
- 1408-column positive-part (same tuple/bands/b): worst gap >.07484529743. Worst t-tail (same tuple/bands/b as 218 example): gap >.19104219242.

**Strictly additional rejection even after the entire local Htail family, on the same interval.** For the 1408-column witness choose tuple ((0,2),(1,1)), selected band 4 and lambda=103/40. The new residual signed cap fails by >.00246140080. In that *same tuple/w interval* the entire old tiny $R$ Htail family holds for every permitted equality correction, with certified slack >.00082657276 at all 4 atom jumps (including R=0). To prove the latter against the actual analytic RHS, use a **lower** subcell enclosure: convolve lower reciprocal masses, take upper exponent sum tt, integrate starting at max(l,tt+R), and use the lower log enclosure. Compare the maximum possible corrected tail mass with this lower RHS. The RHS is continuous and nonincreasing in R; between adjacent jumps the tail mass is constant until the next jump, hence checking the right jump suffices. Above the last jump the tail mass is zero. This proves strict local strengthening, not only failure of another inequality on a witness already rejected by Htail elsewhere. The 218-column witness similarly has lambda=721/240 in that tuple/band, residual gap >.00017481633 and all local old Htail jumps passing with slack >.00146024418.

Reproduce from research/proposals:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-residual-tuple-transport.py chatgpt-2026-12-30-wall-II-harmonic-transport-witness.json chatgpt-2026-12-30-wall-II-continuum-joint-witness.json

Decimals above are conservative summaries of exact Fraction comparisons. The exact basis-correction bounds are inherited from the corresponding prior verifiers (and their source commits), not independently rederived by this new companion.

## First unsupported estimate / next action

The hidden-exponent coupling cuts and residual marked transport ought to be combined with the continuum split/projected PSD families, all local tiny Htail jumps and weighted prefix Gram stop-loss in the next LP/conic search. A single model must enforce them simultaneously; different feasible witnesses cannot be patched independently. Full actual w density and joint tuple consistency are still absent. The proposed interval criterion is complete only for a finite local marginal coupling, and failure of these two stored coarse models is not exclusion of all genuine profiles. The first global unsupported arithmetic bound remains $V_{(16,rest)}^+\le .296$. MV+H++ costs 3.244 (3.121 conditional), F=3.008, threshold 7/6 remain unchanged. Neither Lemma Omega nor Wall II nor Goldbach is closed. No paid API call, workflow rerun or modification of main.
