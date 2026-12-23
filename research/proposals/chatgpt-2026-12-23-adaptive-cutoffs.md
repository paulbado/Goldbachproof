# Mur II. A single exceptional set for a continuum of cutoffs and adaptive ranks

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [a338e36](https://github.com/paulbado/Goldbachproof/tree/a338e3681585afdc7735fea6fcde4ddd74804ea1)
- **Task ID:** issue #1, joint rank restrictions and quantifiers in Mur II
- **Status:** proposal for review, conditional on the correctness of the preceding analytic proposal. No exclusion at one prescribed height.
- **Assumptions:** ordinary prime number theorem and the hypotheses of the [exact product estimate](chatgpt-2026-12-23-exact-products.md).
- **Dependencies:** the band argument of that estimate, particularly §§1,4,6. This corollary uses no stochastic assumption on the choice of a rank or cutoff.

## Statement

For even N and real p define W(N,p) to count odd primes l<=.999 p for which N-l has a prime divisor q>1.001 p. Let E_B(X) be the set of even N<=X, N>=4, for which **there exists** a real cutoff

    N^(1/B) <= p <= N^(3/5),     W(N,p) < .001 p/log p.

For each of the following three choices the proposed bounds are

| B | upper bound for cardinality |
|---|---|
| 1.668 | O(X^(39/100)) |
| 2 | O(X^(28/65)) |
| 2.17 | O(X^(196/425)) |

In particular the last exponent is less than .462. Cutoffs may differ at every height and may be chosen after inspecting the prime labels. All ratios are stated in terms of the height bound X, unlike the preceding bounds in terms of a label cutoff.

Outside this same exceptional set, at a fixed sufficiently large N one can take any finite list of admissible cutoffs with successive ratios at least two. At each p one can simultaneously assign floor(.0004 p/log p) distinct witnessing rows, with no label or chosen prime divisor repeated anywhere in the list.

## Proof or derivation

### 1. Transfer with room on both sides

For a line (B_j,m_j) of the preceding table the same absolute bound for fewer than R^m_j heights with V_R(N)<=.004 R/log R holds on

    [.99 R^(5/3), R^B_j],

for any large real R, where V_R uses labels <=R and a prime divisor >R. To justify the small endpoint enlargement, extend the first exponent cell on the left by this constant factor, using at most one extra clipped block there. Its comparabilities X_block >> R^(5/3) and log(N-R) >= (5/3) log R + O(1) are unchanged. Every comparison in §§1–5 of the preceding proof is unaffected. Window lengths can be rounded up. No step uses primality of the cutoff. Alternatively take the next prime and absorb an o(1) relative change in the endpoint constant.

Take the geometric sequence R=(1.0005)^j, j positive integers. Given p, take the first R>=1.001 p. Then R<=1.0015005 p. Since

    W(N,p) >= V_R(N) - (pi(R)-pi(.999 p)),

the PNT shows that a failing p forces V_R(N)<=.004 R/log R for large p. In fact the subtracted quantity is at most (.0025005+o(1)) p/log p. This needs PNT on fixed relative scales only. Also N>=p^(5/3)>=.99 R^(5/3).

Assign a failing pair (N,p) to the first band [b_j,B_j] containing log N/log p, where b_1=5/3 and subsequent b_j are the previous B. Thus N<=R^B_j and R<=1.0015005 X^(1/b_j). Sum O(R^m_j) over these geometric anchors. The result is O(X^(m_j/b_j)) without a logarithm. Taking the maximum of those ratios through each prefix gives respectively 39/100, 28/65, and 196/425, the last attained by .980/2.125. The bounded range of small p contributes only finitely many heights.

For the simultaneous lists, work in increasing order. All smaller cutoffs together sum to at most the current p and the ratio of largest to smallest logarithm is at most .6 times 2.17. The current quota plus all previous ones therefore uses at most .0004 (1+.6 times 2.17) p/log p < .001 p/log p. Choose unused labels greedily. Any new chosen divisor exceeds the current p and cannot divide the difference of two distinct labels already used or currently being assigned. The divisors are thus distinct even if a smaller divisor also divides a later row.

### 2. Worst residues chosen separately for each prime

Let Y tend to infinity and fix C>1. Let E consist of all even N<=C Y^(5/3) failing the cutoffs in the first line, understood as membership in E_1.668(C Y^(5/3)). In particular this set covers failures for critical cutoffs comparable to Y with p^(5/3)<=N<=2 p^(5/3) in the stated height range. Then |E| <<_C Y^.650. For every prime s in [Y,2Y] let A_s be the maximum occupancy of E in **any** residue modulo s. One has

    sum_s A_s(A_s-1) <= |E|(|E|-1) <<_C Y^1.30.

Each ordered pair of distinct heights contributes at most once since its difference has magnitude less than Y² for large Y. This permits independent adverse choices of residue and of a smaller subset for every s. For fixed epsilon>0 at most O_C(Y^(1-2 epsilon)) such primes have A_s > Y^(.15+epsilon). In particular for almost every prime in this dyad **every** rank class has at most Y^(.15+epsilon) exceptional heights. The all-ranks upper bound remains O_C(Y^.650), not the almost-everywhere exponent.

## First unsupported estimate / gaps

One bad height may occur in the maximizing residue for every rank. The ordered-pair argument is blind to that case. The analytic proof in the parent note needs independent review. No Lean claim for this corollary.

## Quantitative gain (or quantified obstruction)

One exceptional set controls the continuum of thresholds at once. The [checker](chatgpt-2026-12-23-adaptive-cutoffs.py) verifies the exponents and margins as rationals, 363829 finite transfer inequalities and 500 worst-residue tests. It uses integer-rounded anchors only to check the set inclusion, not to estimate the PNT error.

## Next action

Determine whether the arithmetic rule selecting a bad rank forbids repeating the same isolated height across many cutoffs. The simultaneous estimate alone permits this concentration.
