# FA-D audit and collective incidence-graph strengthening

- **Author (lane):** ChatGPT scheduled research lane
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; stacked on Proposition FA head 6f6e63acdb169a19fd263f33ec91a1b8676f62bc
- **Task ID:** issue #1 / FA-D / joint deficits
- **Status:** audited reduction with a new deterministic strengthening. The switched polylogarithmic tail and the incidence deductions are proved below. The first remaining analytic input is the log-uniform fixed-level H++ estimate in Section 2.
- **Assumptions:** Proposition FA as cross-audited in PRs #31 and #33; the rank-chain private-certificate injection already used in the FA proposal; the dimension-two Selberg upper-bound sieve in Gyujin Oh, *Applications of the Selberg sieve*, Theorem 1.1, https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf.
- **Dependencies:** research/proposals/chatgpt-2026-12-22-modulus-adapted-factorable-dispersion.md; research/audits/chatgpt-2026-12-22-fa-verification.md; scripts/fa_d_incidence_checks.py.

## Statement

Let \(L=\log P\), \(\theta=0.7498\), \(\eta=10^{-5}\), and \(\delta=1/200000\). Assume the FA mass bound and the top-tail estimate stated in the proposal. For every bad family with
\[
  5/3\leq K=\frac{\log N}{\log P}\leq2-\varepsilon
\]
and all sufficiently large \(P\), let
\[
 \mathcal Q_*=\{q:P^\theta<q\leq P^{1-\eta},\ q\ {\rm prime},\
 m_D(q)\geq P^\delta\}.
\]
Then the proposal's row conclusion can be strengthened simultaneously to
\[
\begin{aligned}
 \#\{\ell\in D:\exists q\in\mathcal Q_*,\ q\mid N-\ell\}
   &\geq 10^{-4}\frac P L,\\
 |\mathcal Q_*|&\geq10^{-4}\frac{P^\theta}{L},\\
 \#\bigl\{\{\ell_1,\ell_2\}\subset D:
   \exists q\in\mathcal Q_*,\ q\mid\ell_1-\ell_2\bigr\}
   &\geq5\cdot10^{-5}\frac{P^{1+\delta}}L.
\end{aligned}
\]
The row pairs in the last line are distinct: a difference of absolute value \(<P\) cannot be divisible by two primes exceeding \(P^\theta\), since \(2\theta>1\).

This is a structural consequence, not a contradiction. Its lower pair count is still far below the available \(O(P^2/L^2)\) pairs of prime rows.

## Proof or derivation

### 1. Mass available after the top tail

Proposition FA at \(\theta=0.7498\) gives
\[
 \sum_{q>P^\theta}\log q\,n_N(q)\geq0.0005P.
\]
If
\[
 \sum_{P^{1-\eta}<q\leq P}\log q\,n_N(q)
   \leq(0.0002+o(1))P,
\]
then, after deleting nondeficient rows by the private-certificate injection exactly as in the proposal,
\[
 M_*:=\sum_{q\in\mathcal Q}\log q\,m_D(q)
   \geq(0.0003-o(1))P,
 \qquad
 \mathcal Q=(P^\theta,P^{1-\eta}].
\]
The primes with \(m_D(q)<P^\delta\) contribute at most
\[
 P^\delta\sum_{q\leq P^{1-\eta}}\log q
 \ll P^{1-\eta+\delta}=P^{1-1/200000}=o(P).
\]
Hence the same lower bound holds on \(\mathcal Q_*\).

### 2. The intermediate tail and its exact uniformity obligation

Use H++ with the fixed level \(\lambda=0.1\). The claimed off-diagonal exponent at \(K=2,t=1\) is
\[
 \frac12+\frac{3}{20}+\frac14=0.90.
\]
The diagonal is asserted in the FA proposal in the log-uniform form
\[
  O\bigl((PQ)^{1/2}L^C\bigr)
\]
for some fixed \(C\), after keeping the bounded sieve coefficients, the \(O(RH\log R)\) diagonal count, and the rapidly decreasing dyadic \(h\)-weights separate.

On
\[
 P^{1-\eta}<Q\leq P/L^B
\]
the largest diagonal is \(O(P L^{C-B/2})\). After \(O(L)\) dyadic blocks it is \(o(P)\) whenever
\[
 B>2C+4.
\]
The off-diagonal remains \(P^{0.90+o(1)}\). The main-term density is \(2/\lambda=20\), so integration over a \(t\)-interval of width at most \(\eta\) gives
\[
  (20\eta+o(1))P=(0.0002+o(1))P.
\]
Thus the claimed coefficient is correct **provided the displayed logarithmic diagonal is written with one fixed \(C\), uniformly up to \(Q=P/L^B\)**. A fixed-\(t\) \(P^{o(1)}\) statement alone is insufficient.

### 3. The polylogarithmic tail by switching

Consider \(q>P/L^B\) and write
\[
 N-\ell=bq.
\]
Away from the two truncation zones, a nonempty \(q\)-interval for fixed \(b\) has length
\[
 X_b\asymp P/b\geq P^\varepsilon/L^B,
\]
and
\[
 \frac{N-P}{P}<b<\frac{NL^B}{P}.
\]
The upper truncation involves \(O(1)\) values of \(b\). At the lower truncation \(q=P/L^B\), the endpoint moves by \(\asymp P^2/(NL^{2B})\) per unit change in \(b\), whereas a full interval has length \(\asymp P^2/(NL^B)\); hence only \(O(L^B)\) values occur. Their total \(q\)-length is \(O(P^\varepsilon)\), so their weighted contribution is \(O(P^\varepsilon L)=o(P/L)\).

If \((b,N)>1\), primality of \(N-bq\) forces it to be a prime divisor of \((b,N)\). The total of these exceptional pairs is \(P^{1-\varepsilon+o(1)}\), hence negligible after the \(\log q\) weight. We may therefore suppose \((b,N)=1\).

For fixed \(b\), sieve simultaneously the two linear forms
\[
 q,\qquad N-bq.
\]
For \(p\nmid2bN\) there are two excluded residue classes modulo \(p\); primes dividing \(2bN\) contribute the usual local factor. Theorem 1.1 of the cited Selberg-sieve notes, with a fixed level \(z=P^{c\varepsilon}\), gives
\[
 \#\{q\in J_b:q,\ N-bq\ {\rm prime}\}
 \ll_{\varepsilon}
 \frac{X_b}{L^2}\,\mathfrak S(b,N)
 +P^{O(c\varepsilon)+o(1)}.
\]
Here one may take
\[
 \mathfrak S(b,N)\ll
 \prod_{\substack{p\mid bN\\p>2}}\left(1+\frac{2}{p}\right).
\]
The fixed \(N\)-part is \(O((\log L)^2)\), while the \(b\)-part has bounded mean because its prime increments have convergent mean series \(\sum_p O(p^{-2})\). Since the \(b\)-range has multiplicative width \(O(L^B)\),
\[
 \sum_b\frac{\mathfrak S(b,N)}b
 \ll_{\varepsilon,B}(\log L)^3.
\]
Multiplying by \(\log q\ll L\) yields
\[
 \ll_{\varepsilon,B}P\frac{(\log L)^3}{L}=o(P).
\]

There are \(O(P^{1-\varepsilon}L^B)\) values of \(b\). Choosing \(c>0\) sufficiently small makes the total weighted Selberg remainder
\[
 P^{1-\varepsilon+O(c\varepsilon)+o(1)}=o(P/L).
\]
Consequently
\[
 \sum_{P/L^B<q\leq P}\log q\,n_N(q)
 \ll_{\varepsilon,B}P\frac{(\log L)^3}{L}=o(P).
\]
This proves the switched part without any fixed-\(t\) limiting argument.

### 4. Rows, distinct primes, and shared pairs

On \(\mathcal Q_*\),
\[
 M_*=(0.0003-o(1))P.
\]

**Rows.** A row contributes at most
\[
 \sum_{q\mid N-\ell}\log q\leq\log(N-\ell)\leq2L.
\]
Therefore at least \((0.00015-o(1))P/L\) distinct deficient rows occur; \(10^{-4}P/L\) is safe.

**Distinct large primes.** Spacing in an interval of length \(P\) gives
\[
 m_D(q)\leq P/q+1\leq2P^{1-\theta}=2P^{0.2502}.
\]
Thus one prime contributes at most \(2P^{0.2502}L\) to \(M_*\), and
\[
 |\mathcal Q_*|\geq(0.00015-o(1))\frac{P^\theta}{L}.
\]
Again \(10^{-4}P^\theta/L\) is safe.

**Distinct shared row pairs.** Since \(m_D(q)\geq P^\delta\), for large \(P\)
\[
 {m_D(q)\choose2}\geq\frac14P^\delta m_D(q).
\]
Also
\[
 \sum_{q\in\mathcal Q_*}m_D(q)\geq M_*/L.
\]
Hence
\[
 \sum_{q\in\mathcal Q_*}{m_D(q)\choose2}
 \geq(0.000075-o(1))\frac{P^{1+\delta}}L.
\]
If two different primes in \(\mathcal Q_*\) divided the same nonzero row difference, their product would exceed \(P^{2\theta}>P\), impossible because the difference is \(<P\). The pairs counted above are therefore distinct, and the conservative constant \(5\cdot10^{-5}\) follows.

## First unsupported estimate / gaps

1. The fixed-level H++ diagonal must be written with an explicit fixed logarithmic exponent \(C\), uniform for \(Q\leq P/L^B\). Once supplied, choosing \(B>2C+4\) closes the intermediate tail.
2. The private-certificate injection is imported from the rank-chain work. The exact definition must be quoted when FA-D is integrated: the argument needs at most one nondeficient row per prime base, not merely per prime power.
3. The Selberg-sieve citation is expository. A publication version should replace it with a precise book theorem, but the local densities and summed remainder are explicit above.
4. No Lean claim is made. The pair-uniqueness lemma is elementary enough to formalize later; the sieve and FA inputs remain external analysis.

## Quantitative gain (or quantified obstruction)

FA-D can be strengthened from one row lower bound to a three-part incidence graph:

- at least \(10^{-4}P/L\) deficient row vertices;
- at least \(10^{-4}P^{0.7498}/L\) large-prime vertices;
- at least \(5\cdot10^{-5}P^{1+1/200000}/L\) distinct row pairs sharing one of those primes.

This does not contradict the available \(O(P^2/L^2)\) pair space. It identifies the next target: prove that deficient rows cannot support that many large-prime-divisible differences, or obtain an upper bound saving \(P^\delta\) over the trivial pair count.

## Next action

Independently audit the fixed-\(\lambda\) H++ diagonal with all logarithmic losses exposed. If it passes, audit the private-certificate injection in its exact quantified form. Only then should FA-D be promoted from a conditional reduction. The new incidence graph suggests the focused next lemma
\[
 \sum_{q>P^{0.7498}}{m_D(q)\choose2}
\]
with an upper bound using the defining joint deficits rather than spacing alone.
