# FA-D audit and collective incidence-graph strengthening

- **Author (lane):** ChatGPT scheduled research lane
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; stacked on Proposition FA head 6f6e63acdb169a19fd263f33ec91a1b8676f62bc
- **Task ID:** issue #1 / FA-D / joint deficits
- **Status:** cross-audited reduction with a new deterministic strengthening. The H++ fixed-log diagonal is now supplied by PR #37, the switched tail is corrected below, and the incidence deductions are audited. This remains conditional on Proposition FA and is not Lemma Omega or Wall II.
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

### 2. The intermediate tail: the fixed-log input is now discharged

Use H++ with fixed level \(\lambda=0.1\). PR #37 supplies the logarithmic diagonal rather than hiding it in \(P^{o(1)}\). If \(a_d\) are the squarefree sieve coefficients on \(d\asymp E\), then
\[
\begin{aligned}
 G_E
 &=\sum_{d_1,d_2\asymp E}|a_{d_1}a_{d_2}|(d_1,d_2)\\
 &=\sum_g\varphi(g)
   \left(\sum_{\substack{d\asymp E\\g\mid d}}|a_d|\right)^2
 \ll E^2L^{13}.
\end{aligned}
\]
The equality uses \((x,y)=\sum_{g\mid x,\ g\mid y}\varphi(g)\). The bound follows from
\[
 \sum_{b\leq x}\tau_3(b)\ll x(1+\log x)^2,
 \qquad
 \prod_{p\leq y}\left(1+\frac9p\right)\ll(\log y)^9.
\]

The inner diagonal is therefore
\[
 Q\left(\frac{P}{EQ}\right)^2\frac QP\,G_E\ll PL^{13}.
\]
Outer Cauchy gives \((\sum|\beta_q|^2)^{1/2}\ll(QL^2)^{1/2}\), with the \(\log q\) weight already contained in \(\beta_q\). After the internal \(O(L)\) divisor blocks,
\[
 \mathcal R_Q^{\rm diag}
 \ll(PQ)^{1/2}L^{17/2}
 \leq(PQ)^{1/2}L^9.
\]
Thus \(C=8.5\) is available and \(C=9\) is conservative.

Take \(B=24\). For \(Q\leq P/L^{24}\), one dyadic \(Q\)-block costs at most \(PL^{-3}\); summing the \(O(L)\) external \(Q\)-blocks gives \(PL^{-2}=o(P)\). No unspecified logarithmic exponent remains.

The off-diagonal reconstructed in PR #37 is
\[
 E^{3/2}Q^{1/2}P^{(K-1)/4+5\xi/4}.
\]
At \(E=P^{0.1}\), \(Q=P\), \(K=2\), and \(\xi=10^{-3}\), its exponent is \(0.90125<0.92\). The \(J<1\) Fourier branch is real but harmless: no nonzero frequency is retained, and integration by parts gives a negligible \(Q(m/Q)^A\).

The main-term density is \(2/\lambda=20\). Integrating over
\[
 P^{1-\eta}<Q\leq P/L^{24},
 \qquad \eta=10^{-5},
\]
therefore gives
\[
 (20\eta+o(1))P=(0.0002+o(1))P.
\]
This closes the former fixed-\(C\) gap.

### 3. The polylogarithmic tail by switching — corrected

Consider \(q>P/L^{24}\) and write \(N-\ell=bq\). The earlier version tried to show that the truncated endpoint intervals have total length \(O(P^\varepsilon)\). That assertion is withdrawn: it is not uniform when \(K<2-\varepsilon\).

No endpoint estimate is needed. For every \(b\), majorize the truncated \(q\)-interval by the full interval
\[
 J_b=\left[\frac{N-P}{b},\frac{N-3}{b}\right],
 \qquad |J_b|\ll\frac Pb.
\]
For every relevant \(b\leq NL^{24}/P\),
\[
 \frac Pb\geq\frac{P^2}{NL^{24}}
 \geq\frac{P^\varepsilon}{L^{24}}.
\]
Thus the same fixed-level two-form Selberg sieve applies uniformly to the majorant; enlarging the interval can only increase the upper bound.

If \((b,N)>1\), primality of \(\ell=N-bq\) forces \(\ell\) to be a prime divisor of \(N\). For each such \(\ell\), the integer \(N-\ell\) has only \(O_\varepsilon(1)\) prime divisors \(q>P/L^{24}\). Hence this exceptional contribution is \(O(\omega(N)L)=O(L^2)\).

For \((b,N)=1\), sieve simultaneously
\[
 q,\qquad N-bq.
\]
For \(p\nmid2bN\) there are two excluded classes modulo \(p\). The dimension-two Selberg upper bound at \(z=P^{c\varepsilon}\) gives
\[
 \#\{q\in J_b:q,\ N-bq\ {\rm prime}\}
 \ll_\varepsilon
 \frac{P}{bL^2}\,\mathfrak S(b,N)
 +P^{O(c\varepsilon)+o(1)},
\]
where
\[
 \mathfrak S(b,N)\ll
 \prod_{\substack{p\mid bN\\p>2}}\left(1+\frac2p\right).
\]
The fixed \(N\)-part is \(O((\log L)^2)\). The \(b\)-part has bounded mean because its prime increments have mean series \(\sum_pO(p^{-2})\). Over the multiplicative \(b\)-range of width \(L^{24}\),
\[
 \sum_b\frac{\mathfrak S(b,N)}b\ll_{\varepsilon}(\log L)^3.
\]
After the \(\log q\ll L\) weight, the main term is
\[
 \ll_\varepsilon P\frac{(\log L)^3}{L}=o(P).
\]

There are \(O(P^{1-\varepsilon}L^{24})\) relevant \(b\). Choosing \(c>0\) sufficiently small makes the total weighted Selberg remainder
\[
 P^{1-\varepsilon+O(c\varepsilon)+o(1)}=o(P/L).
\]
Consequently
\[
 \sum_{P/L^{24}<q\leq P}\log q\,n_N(q)
 \ll_\varepsilon P\frac{(\log L)^3}{L}=o(P).
\]
This corrected proof uses no estimate for truncated boundary lengths.

### 4. Rows, distinct primes, and shared pairs

On \(\mathcal Q_*\),
\[
 M_*\geq(0.0003-o(1))P.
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

1. FA-D now has no extra fixed-\(C\) hypothesis: PR #37 supplies \(C=8.5\), and the conservative choice \(C=9,B=24\) is sufficient.
2. The private-certificate injection is valid for the actual divisibility definition: \(p^a\) is private when no other row is divisible by \(p^a\). Under the different exact-valuation reading it would be false; \(N=32\), \(\ell=7\) (\(25=5^2\)) and \(\ell=17\) (\(15=3\cdot5\)) are a counterexample. The divisibility definition must therefore be printed adjacent to the injection.
3. The pair lower bound becomes nonvacuous only when \(P^\delta\geq2\), i.e.
\[
 \log P\geq\frac{\log2}{\delta}=200000\log2\approx138629.44.
\]
This height threshold must accompany the statement.
4. The remaining mathematical dependency is Proposition FA itself, plus standard Selberg and Weil–Estermann inputs. The exact book numbering for the latter still needs a publication reference check.
5. No Lean theorem is added. The repository's WilliamsonMurII definition uses the required divisibility notion; the analytic estimates remain external.

## Quantitative gain (or quantified obstruction)

FA-D can be strengthened from one row lower bound to a three-part incidence graph:

- at least \(10^{-4}P/L\) deficient row vertices;
- at least \(10^{-4}P^{0.7498}/L\) large-prime vertices;
- at least \(5\cdot10^{-5}P^{1+1/200000}/L\) distinct row pairs sharing one of those primes.

This does not contradict the available \(O(P^2/L^2)\) pair space. It identifies the next target: prove that deficient rows cannot support that many large-prime-divisible differences, or obtain an upper bound saving \(P^\delta\) over the trivial pair count.

## Next action

The H++ diagonal and the private-certificate injection have now been independently audited. The next genuine target is an upper bound for
\[
 \sum_{q\in\mathcal Q_*}{m_D(q)\choose2}
\]
using the defining joint deficits rather than spacing alone. To contradict FA-D it would have to be \(o(P^{1+\delta}/L)\), or at least beat the explicit lower constant on the same range. Merely applying spacing reproduces the already-known upper capacity and cannot close the argument.
