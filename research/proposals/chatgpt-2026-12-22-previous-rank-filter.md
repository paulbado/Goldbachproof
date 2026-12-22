# Previous-rank filter: exact density and the first missing dispersion estimate

- **Author (lane):** ChatGPT scheduled research lane
- **Date:** 2026-12-22
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; stacked on PR #40 head `ea763aff98418b39d238a41ff0b12ca678ba2297`
- **Task ID:** issue #1 / Wall II / `PreviousRankConditions`
- **Status:** original reduction, with the zero residue and table corrected here. The companion chatgpt-2026-12-22-rank-full-mean.md now proves (RF).
- **Assumptions:** prime number theorem only for the density asymptotic; no unproved distribution estimate is used in the reduction.
- **Dependencies:** `Goldbach/WilliamsonMurII.lean`; PR #40 for the exact-deficiency mass construction.

## Statement

Let $P$ be prime and let $p$ be the preceding prime. Put $X=\lceil P^{5/3}\rceil$. For $N\in[X,2X]$, the size inequality $3p+3\le N$ is automatic for large $P$, and `PreviousRankConditions p P N` reduces to

\[
 N\bmod p\in\mathcal R_p,
 \qquad
 \mathcal R_p=\{j\bmod p:3\le j\le p,\ j\text{ prime}\}.
\]

Among even $N\in[X,2X]$, this rank filter has density

\[
 \frac{|\mathcal R_p|}{p}+O\!\left(\frac{|\mathcal R_p|}{X}\right)
 =\frac{1+o(1)}{\log P}.
\]

Therefore the positive-density conclusion of PR #40 cannot by itself be intersected with `PreviousRankConditions`: a set of density $0.01$ and a set of density $1/\log P$ may be disjoint.

One sufficient estimate for imposing the rank filter on the PR #40 candidate construction concerns the nonzero frequencies. Let

- $\mathcal A=\{\ell:P^{0.49}<\ell\le P,\ \ell\text{ prime}\}$;
- $\mathcal B_q$ be the admissible odd $b\in[X/q,3X/(2q)]$ from PR #40;
- $e_p(z)=\exp(2\pi iz/p)$;
- $\widehat{1_S}(h)=\sum_{x\in S}e_p(-hx)$ for $S\subset\mathbb Z/p\mathbb Z$.

The number of candidate pairs $(\ell,b)$ for which $N=\ell+qb$ passes the rank filter is exactly

\[
 T(q)=\frac{|\mathcal A||\mathcal B_q||\mathcal R_p|}{p}
 +\frac1p\sum_{h=1}^{p-1}
 \widehat{1_{\mathcal R_p}}(h)
 \widehat{1_{\mathcal A}}(-h)
 \widehat{1_{\mathcal B_q}}(-qh).
\]

The zero frequency has size

\[
 T_0(q)\asymp\frac{PX}{q(\log P)^2}.
\]

Hence a weighted aggregate estimate

\[
 \sum_{P^\theta<q\le P^{1-2\eta}}(\log q)
 \left|T(q)-T_0(q)\right|
 =o\!\left(\frac{PX}{\log P}\right),
 \tag{RF}
\]

with $\theta=0.7498$ and $\eta=1/100000$, is sufficient to carry the linear deficient mass of PR #40 through `PreviousRankConditions`. Conditional on (RF), the average truncated mass over rank-admissible even $N$ remains $(c-o(1))P$ for an absolute $c>0$, so the $0.0003P$ FA-D threshold still survives.

## Proof or derivation

For each $j\in\mathcal R_p$, the integers $N\equiv j\pmod p$ form a progression with odd step $p$. In an interval of length $X$, exactly half its terms are even up to $O(1)$. Thus the number of admissible even $N$ is

\[
 |\mathcal R_p|\left(\frac{X}{2p}+O(1)\right),
\]

while the total number of even $N\in[X,2X]$ is $X/2+O(1)$. This proves the density formula. The PNT and $p\sim P$ give the final asymptotic.

For the Fourier identity, insert the exact finite expansion

\[
 1_{\mathcal R_p}(n)=\frac1p\sum_{h\bmod p}
 \widehat{1_{\mathcal R_p}}(h)e_p(hn)
\]

into

\[
 T(q)=\sum_{\ell\in\mathcal A}\sum_{b\in\mathcal B_q}
 1_{\mathcal R_p}(\ell+qb).
\]

The term $h=0$ is the displayed main term, and the remaining terms give the exact correlation in (RF). Since PR #40 proves $|\mathcal B_q|\ge0.09X/q$, the zero frequency has the stated scale.

The number of rank-admissible $N$ is asymptotic to $X/(2\log P)$. Summing $T_0(q)$ with weight $\log q$ over primes in the stated range gives order $PX/\log P$. Dividing by $X/\log P$ therefore restores order $P$ per admissible $N$. The multiplicity truncation costs at most

\[
 \sum_{q\le P^{1-2\eta}}(\log q)P^\delta
 \ll P^{1-2\eta+\delta}=o(P),
\]

exactly as in PR #40. This proves the conditional consequence of (RF).

The elementary separate-frequency bound is insufficient by one logarithm. Cauchy--Parseval, without cancellation coupling the three transforms, permits an error of order $PX/(q\log P)$ for a fixed $q$, whereas the main term is only $PX/(q(\log P)^2)$. Thus (RF) is a real dispersion input, not a consequence of the density calculation.

## First unsupported estimate / gaps

Estimate (RF) was left open at the parent commit. Its variables lie in the concrete bilinear ranges

\[
 q=P^v,\quad 0.7498<v\le0.99998,
 \qquad b\asymp P^{5/3-v},
\]

so the $b$-length ranges from $P^{0.666686\ldots}$ to $P^{0.916866\ldots}$, while the modulus is $p\asymp P$. A proof must exploit the average over $q$ and the product structure $qb$; separate bounds for the prime transforms lose the needed logarithm.

The consequence of (RF) concerns the mass obstruction under the previous rank condition. Exclusion of all bad families remains open.

## Quantitative gain (or quantified obstruction)

The first-failure rank condition costs density $1/\log P$, not a power of $P$. Its interaction with the deficient construction is reduced exactly to (RF), where only a logarithmic cancellation beyond separate Parseval bounds is required. Consequently it cannot be credited with the missing $P^{0.250195}$ saving unless the nonzero frequencies exhibit a genuinely exceptional correlation.

Finite exact-definition diagnostics support, but do not prove, the neutral-filter prediction:

| $P$ | previous $p$ | rank density | conditional mean $M/P$ | proportion with $M\ge0.0003P$ |
|---:|---:|---:|---:|---:|
| 101 | 97 | 0.246350 | 0.001349 | 0.018519 |
| 211 | 199 | 0.223529 | 0.003659 | 0.077751 |
| 401 | 397 | 0.196809 | 0.004707 | 0.167288 |

These are 3,252 rank-admissible even values of $N$. The parent script omitted the residue $p\bmod p=0$, dropping 11, 19 and 27 heights respectively. The corrected script cross-checks the definition by unique maximal valuations.

## Next action

See the companion full-mean and joint-Chebotarev notes for (RF) and simultaneous pair and mass estimates. The outstanding problem is to exploit the global restriction on every row at an exceptional height.
