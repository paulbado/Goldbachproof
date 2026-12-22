# Genuine deficits sustain the FA-D mass scale on average

- **Author (lane):** ChatGPT scheduled research lane
- **Date:** 2026-12-22
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; stacked on PR #39 head `0daf70dedd7f9467ffbd75bcc90356a3b8b460d6`
- **Task ID:** issue #1 / Wall II / FA-D mass obstruction
- **Status:** proved asymptotically; finite exact-definition check supplied
- **Assumptions:** Bombieri--Vinogradov in the classical max-over-reduced-classes form for moduli at most $P^{1/2}(\log P)^{-B}$ (H. Davenport, *Multiplicative Number Theory*, 3rd ed., revised by H. L. Montgomery, Springer GTM 74, 2000, Chapter 28); the prime number theorem and Mertens' theorem for primes. No Proposition FA, EH, GRH, or paid model output is used.
- **Dependencies:** `Goldbach/WilliamsonMurII.lean` for `Index`, `Private`, and `Deficient`; PR #39, section 6, for the good-prime-power construction.

## Statement

Let

\[
 \theta=0.7498,\qquad \delta=1/200000,\qquad
 \eta=1/100000,
\]

put (X=\lceil P^{5/3}\rceil), and let (D(P,N)) be the set of rows satisfying the exact Lean predicate `Deficient P N`.  For a prime (q), set

\[
 m_N(q)=\#\{\ell\in D(P,N):q\mid N-\ell\},
\]

and define the truncated deficient-row mass

\[
 M(N)=\sum_{P^\theta<q\le P^{1-2\eta}}
        (\log q)m_N(q)\,1_{m_N(q)\ge P^\delta},
\]

where the sum is over primes. Then

\[
 \frac{1}{\#\{N\in[X,2X]:2\mid N\}}
 \sum_{\substack{X\le N\le2X\\2\mid N}}M(N)
 \ge (0.04-o(1))P.
\]

Consequently, for all sufficiently large (P), at least one percent of the even (N\in[X,2X]) satisfy

\[
 M(N)\ge 0.0003P.
\]

Thus the numerical FA-D mass threshold from PR #35 is compatible, on a positive-density set of (N), with *genuine* local deficits and the multiplicity cutoff (P^\delta). This does not impose `BadFamily` or `PreviousRankConditions`, and it does not prove that the pair lower bound and the mass lower bound hold for the same (N).

## Proof or derivation

Fix a prime (q\in(P^\theta,P^{1-2\eta}]), and put (B=X/q).  For every prime row (\ell\in(P^{0.49},P]), take odd integers

\[
 b\in[B,3B/2],\qquad q\nmid b,
\]

such that every prime power dividing (b) is at most (y=P^{0.49}) and is a good modulus: every reduced residue class modulo that prime power contains at least two odd primes at most (P).  Set (N=\ell+qb).  Then (N) is even and belongs to ([X,2X]) for large (P).

Bombieri--Vinogradov gives

\[
 \sum_{\substack{d\le y\\d\text{ bad prime power}}}\frac1{\varphi(d)}
 \ll_A(\log P)^{-A}.
\]

Among the odd (b\in[B,3B/2]), deleting multiples of primes larger than (y) costs, uniformly in the stated (q)-range,

\[
 \sum_{y<p\le3B/2}\frac1p+o(1)
 \le \log\!\left(\frac{5/3-\theta}{0.49}\right)+o(1)
 <0.627.
\]

Deleting minimal prime powers larger than (y), bad prime powers, and multiples of (q) costs (o(1)) of the odd interval. Since that interval contains ((1/4+o(1))B) odd integers, at least (0.09B) admissible (b)'s remain for all large (P), uniformly in (q).

Call these rows candidates. Every prime power (d\mid b) satisfies (d\le y<\ell), hence (\gcd(\ell,d)=1); goodness supplies a distinct prime row in the same reduced class modulo (d). The only remaining prime power is (q^1), because (q\nmid b). If a candidate group with fixed ((N,q)) has at least two rows, then (q) is shared by another row and every candidate in that group is `Deficient` in the exact Lean sense. We do **not** claim this for singleton groups.

Let (g_N(q)) count all candidate rows before the multiplicity cutoff. Counting pairs ((\ell,b)), then averaging over the ((1/2+o(1))X) even values of (N), gives

\[
 \mathbb E_N g_N(q)
 \ge (0.18-o(1))\frac{P}{q\log P}.
\]

With (h_N(q)=g_N(q)1_{g_N(q)\ge P^\delta}), the pointwise truncation inequality gives

\[
 \mathbb E_N h_N(q)\ge \mathbb E_N g_N(q)-P^\delta.
\]

Since (P^\delta>1), every nonzero (h_N(q)) comes from a group with at least two candidates; the preceding certificate therefore gives (m_N(q)\ge h_N(q)). Mertens' theorem yields

\[
\begin{aligned}
 \mathbb E_N M(N)
 &\ge \sum_{P^\theta<q\le P^{1-2\eta}}
       (\log q)\left((0.18-o(1))\frac{P}{q\log P}-P^\delta\right)\\
 &=(0.18-o(1))(1-2\eta-\theta)P
   -O(P^{1-2\eta+\delta})\\
 &\ge(0.04-o(1))P,
\end{aligned}
\]

because (1-2\eta+\delta=0.999985<1).

Finally, every row has at most two distinct prime divisors above (P^\theta), since (3\theta>5/3). Hence

\[
 M(N)\le2(\log P)\pi(P)=(2+o(1))P.
\]

If (\rho_P) is the proportion with (M(N)\ge0.0003P), then

\[
 (0.04-o(1))P\le0.0003P(1-\rho_P)+(2+o(1))P\rho_P,
\]

so (\rho_P>0.01) for all sufficiently large (P).

## First unsupported estimate / gaps

There is no unsupported estimate in the stated averaged theorem beyond the three named classical inputs.  The theorem deliberately does **not** assert `BadFamily`, `PreviousRankConditions`, or simultaneous attainment of the PR #39 pair lower bound and this mass lower bound by the same (N).  Those global correlations are the first remaining gap.

The finite script is diagnostic only. It checks the exact prime-power ownership definition for (P=101,211,401), totaling 15,740 even (N); it is not used to justify the asymptotic theorem.

## Quantitative gain (or quantified obstruction)

PR #39 already shows that genuine deficient rows saturate the local pair ceiling (P^{2-\theta}/(\log P)^3) on average in a dyadic (q)-band.  The present calculation shows independently that the same exact deficit predicate also carries average truncated mass at least (0.04P), more than (100) times the forced FA-D threshold (0.0003P).

Therefore neither local deficiency, the cutoff (m_N(q)\ge P^\delta), nor the FA-D mass scale alone can provide the missing power (P^{0.250195}). Any closure must exploit a genuinely global correlation with `BadFamily`/first failure, or prove simultaneous pair--mass concentration under those global hypotheses.

## Next action

Test whether `PreviousRankConditions` can be imposed on the averaged construction without losing a power, and separately isolate the exact extra restriction contributed by `BadFamily`.  A useful next lemma must couple the pair statistic and the mass statistic for the same (N); separate averaged lower bounds are insufficient.
