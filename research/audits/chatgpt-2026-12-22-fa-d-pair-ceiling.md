# Deterministic ceiling for the FA-D shared-pair target

- **Author (lane):** ChatGPT scheduled research lane
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; stacked on PR #35 head 8a601dc8b7515bccd8d3dfc30115202354845902
- **Task ID:** issue #1 / FA-D / upper bound for shared deficient-row pairs
- **Status:** proved deterministic ceiling and quantified counter-obstruction. It does not use the deficit condition strongly enough to contradict FA-D.
- **Assumptions:** \(5/3\leq K\leq2-\varepsilon\); deficient rows are prime indices \(\ell\leq P\); \(q>P^\theta\) with \(\theta=0.7498\); the prime number theorem only for \(|D|\leq(1+o(1))P/\log P\).
- **Dependencies:** PR #35 and research/audits/chatgpt-2026-12-22-fa-d-incidence-graph.md; scripts/fa_d_pair_ceiling_checks.py.

## Statement

Put \(L=\log P\), \(\theta=0.7498\), and
\[
 m_D(q)=\#\{\ell\in D:q\mid N-\ell\}.
\]
For every set \(D\) of prime rows in an interval of length at most \(P\), uniformly for \(N<P^{2-\varepsilon}\),
\[
 \boxed{
 \sum_{\substack{q>P^\theta\\q\ {\rm prime}}}
 {m_D(q)\choose2}
 \leq(2+o(1))\frac{P^{2-\theta}}L
 =(2+o(1))\frac{P^{1.2502}}L.}
\]
The FA-D lower bound from PR #35 is
\[
 5\cdot10^{-5}\frac{P^{1+\delta}}L,
 \qquad \delta=\frac1{200000}.
\]
Thus the best upper bound obtainable from only row cardinality, large-factor count, and spacing misses a contradiction by the power
\[
 \boxed{P^{1-\theta-\delta}=P^{0.250195}.}
\]
Any successful shared-pair argument must save this power by using the joint deficit condition or another arithmetic correlation. Refining constants in the same marginal argument cannot close the gap.

## Proof or derivation

Let
\[
 I=\sum_{q>P^\theta}m_D(q)
\]
be the number of row–large-prime incidences.

### 1. At most two large-prime incidences per row

For a fixed row, three distinct primes \(q_i>P^\theta\) dividing \(N-\ell\) would satisfy
\[
 q_1q_2q_3>P^{3\theta}=P^{2.2494}>P^{2-\varepsilon}>N-\ell,
\]
which is impossible. Hence every row is incident to at most two such primes and
\[
 I\leq2|D|\leq(2+o(1))\frac PL.
\]

This is stronger than the real-valued logarithmic estimate \(I\leq(K/\theta)|D|\): the integer factor count is exactly at most two throughout the band.

### 2. Spacing bounds every large-prime degree

All rows lie in an interval of length at most \(P\). For fixed \(q\),
\[
 m_D(q)\leq\left\lfloor\frac Pq\right\rfloor+1
 \leq P^{1-\theta}+1
 \leq2P^{1-\theta}
\]
for sufficiently large \(P\).

Therefore
\[
\begin{aligned}
 \sum_{q>P^\theta}{m_D(q)\choose2}
 &\leq\frac12\sum_qm_D(q)^2\\
 &\leq\frac12\left(\max_qm_D(q)\right)\sum_qm_D(q)\\
 &\leq(2+o(1))\frac{P^{2-\theta}}L.
\end{aligned}
\]

### 3. Exact comparison with FA-D

PR #35 gives, conditionally on FA,
\[
 \sum_{q\in\mathcal Q_*}{m_D(q)\choose2}
 \geq5\cdot10^{-5}\frac{P^{1+\delta}}L.
\]
Comparing exponents,
\[
 (2-\theta)-(1+\delta)
 =1-\theta-\delta
 =1-0.7498-0.000005
 =0.250195.
\]
The deterministic ceiling is therefore larger than the forced lower bound by at most
\[
 (4\cdot10^4+o(1))P^{0.250195}.
\]
No choice of fixed constants can overcome that power.

### 4. Why the marginal data cannot yield more

The exponent \(2-\theta\) is sharp for the abstract incidence constraints used above. Choose
\[
 Q_0\asymp\frac{P^\theta}{L}
\]
large-prime vertices, each of degree
\[
 d_0\asymp P^{1-\theta},
\]
and assign their incidences to disjoint row blocks. Then

- the number of row incidences is \(Q_0d_0\asymp P/L\);
- each row has degree one, hence certainly at most two;
- each prime degree respects the spacing cap;
- \(d_0\geq P^\delta\), because \(1-\theta=0.2502>\delta\);
- shared row pairs belonging to different prime vertices are disjoint;
- the pair count is
  \[
  Q_0{d_0\choose2}\asymp\frac{P^{2-\theta}}L.
  \]

There are enough prime labels near \(P^\theta\), by the prime number theorem. This is an abstract incidence construction, not a claim that all corresponding residue classes contain prime rows. It proves that the marginal constraints themselves cannot force a better exponent. Any improvement must use arithmetic information absent from this model.

## First unsupported estimate / gaps

1. The displayed upper bound is unconditional but too weak. The missing saving is exactly \(P^{0.250195}\).
2. The abstract saturation model does not realize actual prime rows in prescribed residue classes. It is used only to show that degree, spacing, and incidence marginals do not logically imply a better exponent.
3. The next lemma must use the joint deficit definition: every prime power of each deficient \(N-\ell\) is shared by another row. Merely using that the selected large \(q\) is shared has already been exhausted by \(m_D(q)\geq2\).
4. No Lean theorem is added. The factor-count and degree inequalities are elementary candidates for later formalization; the PNT normalization remains external.

## Quantitative gain (or quantified obstruction)

This identifies the exact scale the next argument must beat:
\[
 \sum_{q\in\mathcal Q_*}{m_D(q)\choose2}
 \ll \frac{P^{1+\delta}}L
\]
would require a power saving \(P^{1-\theta-\delta}=P^{0.250195}\) over the deterministic ceiling.

Equivalently, if one seeks a bound of the form
\[
 \sum_q{m_D(q)\choose2}
 \ll \frac{P^{2-\theta-\sigma}}L,
\]
then a contradiction with FA-D requires
\[
 \boxed{\sigma>1-\theta-\delta=0.250195}
\]
(up to the explicit constants at equality). This is the first numerical target for a genuine joint-deficit correlation estimate.

## Next action

Investigate whether the complete deficit condition supplies a second shared factor or a second congruence for a positive proportion of the pairs counted by \(\mathcal Q_*\). A usable result must produce \(\sigma>0.250195\). Pair-sieve estimates based only on primality of \(\ell_1,\ell_2\), or only on \(q\mid\ell_1-\ell_2\), remain at the \(P^{2-\theta}/L\) marginal scale and cannot close the target.
