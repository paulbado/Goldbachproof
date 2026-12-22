# Proposition FA: factorable dispersion with modulus-adapted differencing

- **Author (lane):** ChatGPT API research; independent audit by ChatGPT scheduled lane
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Mur II / modulus-adapted factorable dispersion
- **Status:** proposal; algebra and finite-field consistency checks passed; independent Claude/human referee review required before integration
- **Assumptions:** Iwaniec factorable upper-bound linear sieve (Acta Arith. 37 (1980), Theorem 1), Poisson summation, van der Corput differencing, Weil bounds for rational additive sums, standard smooth-transform estimates
- **Dependencies:** research/proposals/claude-2026-12-16-factorable-dispersion.md; docs/hooley-large-residue.md; research/audits/chatgpt-2026-12-22-fa-verification.md
**Base commit:** `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`  
**Proposed result:** Proposition FA — factorable dispersion with modulus-adapted differencing.

## Statement

I obtain a candidate improvement to the pointwise distribution profile by combining the factorization in Proposition F with a different van der Corput shift. The essential step is to **choose the shift after expanding the dispersion square, and make it a multiple of the least common multiple of the two inner sieve variables**.

This removes that entire modulus from the modular part of the differenced phase. The remaining completion is modulo the *other* sieve factor.

The resulting candidate level is

\[
\boxed{\lambda_{\mathrm{FA}}(K,t)
       =\frac{14-K-10t}{14}.}
\]

It improves Proposition F on

\[
\frac12<t<\frac{4K}{9}.
\]

For \(t\ge K/3\), F is on its first branch; below \(K/3\), FA also beats F's second branch. It improves the H‴ profile on a substantial part of the same interval.

At \(K=5/3\), the proposed numerical consequences are:

| Quantity | Previous supplied results | Proposed |
|---|---:|---:|
| Level at \(t=0.65\) | \(0.39722\) (F) | **\(0.41667\)** |
| Level at \(t=2/3\) | \(0.38889\) (F) | **\(0.40476\)** |
| Level at \(t=0.70\) | \(0.37222\) (F) | **\(0.38095\)** |
| Smooth-support exclusion exponent | \(0.7407\) (MV + F + H′) | **\(0.74989\)** (FA alone) |
| Integrated cost | \(3.0050\) (MV + F + H′) | **approximately \(2.9523\)** (FA + F) |
| Cost required for Ω | \(1.16667\) | \(1.16667\) |

The improvement is quantitative, but **does not prove Lemma Ω or Wall II**.

There is also a collective-deficit consequence: subject to the analytic argument below, a bad family in the entire proposed band must contain a positive proportion of deficient rows carrying a prime larger than \(P^{0.7498}\), shared with polynomially many other deficient rows. This is stronger than merely requiring two deficient rows or a positive proportion of deficient rows.

---

## Assumptions

Write

\[
I=\{\ell\text{ prime}:3\leq\ell\leq P\},\qquad
M_\ell=N-\ell,
\]

\[
n_N(d)=\#\{\ell\in I:d\mid M_\ell\},
\qquad L=\log P,\quad K=\frac{\log N}{L}.
\]

Throughout,

\[
P^{5/3}\leq N\leq P^{2-\epsilon},
\qquad N\text{ even},
\]

with \(0<\epsilon<1/3\) fixed.

A bad family has every prime factor of every \(M_\ell\) strictly below \(P\).

A row is deficient when none of its prime powers is private: for every prime power dividing that row, another row is divisible by the same prime power.

The quantity in Lemma Ω is

\[
\Sigma_{\mathrm{large}}(N)
 =\sum_{\sqrt P<q\leq P\atop q\ {\rm prime}}
       \log q\, n_N(q).
\]

The required pointwise bound is

\[
\Sigma_{\mathrm{large}}(N)
 \leq (K-\tfrac12-\eta)P.
\]

**No bad-family assumption is used in the proposed dispersion estimate.** In particular, the distribution estimate is not obtained by assuming a structural consequence equivalent to Ω.

### Proposed intermediate lemma FA

Let \(J\Subset(1/2,1)\), let \(5/3\leq K_0<2\), and fix a sufficiently small \(\delta>0\). Put

\[
\lambda(t)=\frac{14-K_0-10t}{14}-\delta.
\]

For \(Q=P^t\), \(t\in J\), and every even \(N\) with

\[
P^{5/3}\leq N\leq P^{K_0},
\]

the proposed estimate is

\[
\boxed{
\sum_{Q<q\leq 2Q\atop q\ {\rm prime}}
       \log q\,n_N(q)
\leq
\left(\frac{2}{\lambda(t)}+o(1)\right)
\frac{P\log 2}{L}.}
\tag{FA}
\]

The \(o(1)\) is uniform in \(N\) and \(t\), for fixed \(K_0,J,\delta\).

---

## Dependencies

The derivation uses the following external analytic tools:

1. Iwaniec's factorable form of the upper-bound linear sieve, as specified in assumption A1 of the supplied Proposition F.
2. Poisson summation and smooth separation of variables.
3. Van der Corput's differencing inequality.
4. The finite-field Weil bound for rational additive character sums, followed by CRT for squarefree moduli.
5. The second-derivative estimate and nonstationary integration by parts for smooth integrals.
6. Bombieri–Vinogradov and Mertens' estimates for the mass consequence, not for the dispersion argument itself.

The new derivation does **not** use Elliott–Halberstam, a conjectural spectral estimate, or square-root cancellation over a family of Kloosterman sums.

The exact factorable sieve theorem is an external dependency that I have not independently checked against its original publication in this cycle. The argument is conditional on the stated form being available, not on EH.

---

## Derivation

### 1. Factorable dispersion before completion

Take

\[
D=P^\lambda,\qquad R=P^\rho,\qquad S=P^\sigma,
\qquad \rho+\sigma=\lambda.
\]

Use the upper-bound linear sieve at level \(D\), with sifting limit \(z=\sqrt D\).

For an odd prime \(q\sim Q\), the starting sequence consists of odd integers \(\ell\equiv N\bmod q\), with a smooth nonnegative majorant \(W(\ell/P)\).

The density at every odd sieving prime is \(1/p\). Consequently the linear-sieve main term is

\[
\frac{P\widehat W(0)}{2q}
\frac{4}{\log D}(1+o(1)).
\]

Summing with weight \(\log q\) and subsequently taking \(\widehat W(0)\to1\) gives the claimed constant \(2/\lambda\).

The small sieved-out prime rows cost at most

\[
\sum_{\ell\leq z}\log(N-\ell)
\ll z\log N=o(P/L).
\]

As in Proposition F, the remainder is reduced to finitely many sums with bounded coefficients supported on

\[
r\leq R,\qquad s\leq S,\qquad rs\text{ odd squarefree}.
\]

Work on a dyadic box \(r\asymp R_0,\ s\asymp S_0\), where

\[
R_0\leq R,\qquad S_0\leq S,\qquad E=R_0S_0.
\]

Put \(n=N/2\). Poisson summation in \(\ell\) gives the nonzero-frequency phase

\[
e\left(\frac{hn\overline{rs}}q\right)
\]

and the smooth weight

\[
\frac{P}{2qrs}\widehat W\left(\frac{hP}{2qrs}\right).
\]

After smooth separation, it suffices to bound

\[
T=\sum_{q,s}\beta_q\delta_s
\sum_{\substack{r\asymp R_0\\(r,qs)=1}}\gamma_r
\sum_{0<|h|\leq H}\nu_h
e\left(\frac{hn\overline{rs}}q\right),
\]

where, allowing a small truncation loss \(P^\xi\),

\[
H\asymp \frac{R_0S_0Q}{P}P^\xi.
\]

A block of the sieve remainder is bounded by

\[
P^{o(1)+O(\xi)}\frac{P}{EQ}|T|.
\]

Boxes with \(EQ\ll P^{1-\xi}\) are negligible by rapid decay.

### 2. Dispersion square

Apply Cauchy–Schwarz in \((q,s)\), extending the \(q\)-sum to all positive integers with a smooth majorant.

For the two copies of \(r\), write

\[
r_1=gu,\qquad r_2=gv,\qquad (u,v)=1,
\]

and define

\[
m=[r_1,r_2]=guv,\qquad
k=h_1v-h_2u.
\]

The relevant bounds are

\[
m\ll R_0^2,\qquad |k|\ll HR_0.
\]

Because the sieve support is squarefree,

\[
(s,m)=1.
\]

The phase after expansion is exactly

\[
e\left(\frac{nk\overline{ms}}q\right).
\]

Thus

\[
|T|^2\ll P^{o(1)}QS_0
   \sum_s\sum_{r_1,r_2,h_1,h_2}
   |C(m,k,s)|,
\]

where

\[
C(m,k,s)=
\sum_{(q,ms)=1}
w(q/Q)e\left(\frac{nk\overline{ms}}q\right).
\]

The diagonal \(k=0\) has

\[
\ll R_0H\log(2R_0)
\]

tuples. Its contribution to the original remainder is

\[
\boxed{\mathcal R_{\mathrm{diag}}
 \ll P^{o(1)+O(\xi)}(PQS_0)^{1/2}.}
\tag{1}
\]

This is the same diagonal constraint as in F.

### 3. New step: difference by the dispersion modulus

For \(k\ne0\), reciprocity gives

\[
C(m,k,s)=
\sum_{(q,ms)=1}
w(q/Q)
e\left(
-\frac{nk\bar q}{ms}
+\frac{nk}{msq}
\right).
\]

Instead of completing this expression directly, choose

\[
A=P^\alpha,\qquad mA\ll Q,
\]

and difference using the shifts

\[
\boxed{q\longmapsto q+ma,\qquad 1\leq a\leq A.}
\]

Van der Corput gives

\[
|C|^2\ll
\frac{Q^2}{A}
+\frac QA\sum_{a\leq A}|C_a|.
\tag{2}
\]

The modular phase in the correlation is

\[
-\frac{nk}{ms}
\big(\bar q-\overline{q+ma}\big).
\]

Since

\[
\bar q-\overline{q+ma}
\equiv ma\,\overline{q(q+ma)}
\pmod{ms},
\]

this becomes

\[
\boxed{
-\frac{nka\,\overline{q(q+ma)}}s.
}
\tag{3}
\]

The archimedean phase becomes

\[
\boxed{
\frac{nka}{s q(q+ma)}.
}
\tag{4}
\]

These identities are exact.

**The entire modulus \(m\) has disappeared from the denominator of the modular phase.** The correlation now requires completion modulo \(s\), rather than \(ms\).

This is the proposed distinction from both preceding approaches:

- F completes before differencing.
- H′ and H‴ difference without exploiting a separately retained sieve factor.

The price is the restriction \(mA\ll Q\), which must be checked after optimization.

### 4. Completion of the differenced correlation

Here is the first new technical lemma.

#### Lemma FA.1 — sheared completion

Suppose \(m,s\) are squarefree and coprime, \(k\ne0\), and \(ma\ll Q\). Define

\[
V_a=\frac{n|k|a}{sQ^2}.
\]

Then the proposed correlation estimate is

\[
\boxed{
|C_a|\ll P^{o(1)+O(\xi)}
\left[
\sqrt{sV_a}
+\frac{Q}{1+V_a}
\right].}
\tag{5}
\]

Equivalently,

\[
|C_a|\ll P^{o(1)+O(\xi)}
\left[
\frac{\sqrt{n|k|a}}{Q}
+\frac{Q}{1+n|k|a/(sQ^2)}
\right].
\]

**Derivation.** The original coprimality conditions become

\[
(q,m)=1,\qquad (q(q+ma),s)=1.
\]

Remove \((q,m)=1\) by Möbius inversion:

\[
1_{(q,m)=1}=\sum_{b\mid(q,m)}\mu(b).
\]

For each \(b\mid m\), write \(q=bx\). Because \((b,s)=1\), completion takes place modulo \(s\).

The complete sums are of the form

\[
\mathcal K_b(j)=
\sum_{\substack{x\bmod s\\(bx(bx+ma),s)=1}}
e\left(
\frac{-nka\,\overline{bx(bx+ma)}+jx}{s}
\right).
\]

For each prime \(p\mid s\):

- If \(p\nmid nka\), the rational function has two distinct simple poles, since \(p\nmid ma\). The Weil bound gives \(O(\sqrt p)\).
- If \(p\mid nka\), the nonlinear part vanishes. For \(p\nmid j\), the remaining linear sum over the allowed classes is \(O(1)\); for \(p\mid j\), the trivial estimate is \(p\).

Consequently CRT gives

\[
|\mathcal K_b(j)|
\ll C^{\omega(s)}\sqrt{s}\,(j,s)^{1/2}.
\tag{6}
\]

The scaled smooth integral has length \(Q/b\) and phase height \(V_a\). Its first derivative at frequency zero is nonvanishing, and its second derivative is comparable to \(V_a\), uniformly for \(ma\ll Q\).

For \(V_a\geq1\), the nonzero frequencies satisfy

\[
|j|\ll P^\xi \frac{sbV_a}{Q}
\]

up to negligible tails, and their transforms are bounded by

\[
\ll \frac Qb V_a^{-1/2}.
\]

Using

\[
\sum_{1\leq j\leq J}(j,s)^{1/2}
\leq J\tau(s),
\]

the nonzero-frequency contribution is

\[
\begin{aligned}
&\ll P^{o(1)+O(\xi)}
\frac1s\sqrt{s}
\frac QbV_a^{-1/2}
\frac{sbV_a}{Q}\\
&\ll P^{o(1)+O(\xi)}\sqrt{sV_a}.
\end{aligned}
\]

At zero frequency, integration by parts and the trivial complete-sum bound give

\[
\ll \frac{Q/b}{1+V_a}.
\]

When \(V_a<1\), the second term of (5) already permits the trivial bound \(O(Q)\).

Summing over \(b\mid m\) costs only \(P^{o(1)}\).

This establishes the proposed estimate (5) from standard completion estimates, subject to independent verification of the rational-sum and smooth-transform details.

### 5. Control of small determinants

A potential error would be to replace \(|k|\) everywhere by its typical size \(HR_0\). That would incorrectly discard the small determinants.

Instead, the following elementary bound suffices:

\[
\boxed{
\sum_{\substack{r_1,r_2\asymp R_0\\
0<|h_i|\leq H\\k\ne0}}
\frac1{|k|}
\ll P^{o(1)}HR_0.}
\tag{7}
\]

To see this, fix \(g\) and \(k\ne0\), and put

\[
x=h_1v,\qquad y=h_2u=x-k.
\]

For each \(x\), there are at most

\[
\tau(|x|)\tau(|x-k|)=P^{o(1)}
\]

possible factorizations. Both \(x\) and \(y\) are nonzero, and

\[
|x|,|y|\ll HR_0/g.
\]

Therefore the number of tuples for fixed \(g,k\) is

\[
\ll P^{o(1)}HR_0/g.
\]

Sum first over \(k\) with weight \(1/|k|\), then over \(g\).

This is a simpler determinant estimate than the gcd-weighted lemma of H‴. It is sufficient because the nonzero-frequency gcd in (6) has already been averaged over \(j\).

### 6. Summing the correlations

Substitute (5) into (2). For each nonzero determinant,

\[
|C|^2\ll P^{o(1)+O(\xi)}
\left[
\frac{Q^2}{A}
+\sqrt{n|k|A}
+\frac{sQ^4}{n|k|A}
\right].
\tag{8}
\]

Indeed,

\[
\frac QA\sum_{a\leq A}
\frac{\sqrt{n|k|a}}Q
\ll \sqrt{n|k|A},
\]

and

\[
\frac QA\sum_{a\leq A}
\frac Q{1+n|k|a/(sQ^2)}
\ll
\frac{sQ^4\log(2A)}{n|k|A}.
\]

There are at most \(O(R_0^2H^2)\) tuples. By (7) and \(|k|\ll HR_0\),

\[
\begin{aligned}
\sum_{k\ne0}|C|^2
\ll P^{o(1)+O(\xi)}
\bigg[
&\frac{R_0^2H^2Q^2}{A}\\
&+R_0^2H^2\sqrt{NHR_0A}\\
&+\frac{S_0Q^4HR_0}{NA}
\bigg].
\end{aligned}
\tag{9}
\]

Here the sum is over the tuples for a fixed \(s\), not merely over distinct determinant values.

Cauchy–Schwarz over those tuples, followed by the original dispersion inequality, yields the following block estimate.

#### Lemma FA.2 — factorable shifted block bound

For

\[
A R_0^2\ll Q,\qquad E=R_0S_0,
\]

the proposed estimate is

\[
\boxed{
\begin{aligned}
\mathcal R(E,Q)\ll P^{o(1)+O(\xi)}
\bigg[
&(PQS_0)^{1/2}\\
&+EQ A^{-1/4}\\
&+EQ A^{-1/4}
     \left(\frac{PQ}{NR_0^2}\right)^{1/4}\\
&+EQ Q^{-1/4}
   \left(\frac{N R_0^2S_0A}{PQ}\right)^{1/8}
\bigg].
\end{aligned}}
\tag{10}
\]

The four terms respectively represent:

1. The original dispersion diagonal.
2. The van der Corput diagonal.
3. The small-determinant/zero-frequency contribution.
4. The nonzero-frequency Weil contribution.

In particular, the third term is **not omitted**.

### 7. Optimization

Put

\[
h_*=\frac{4t-K_0}{14}.
\]

Since \(t>1/2\) and \(K_0<2\), we have \(h_*>0\).

Choose

\[
\begin{aligned}
\lambda&=1-t+h_*-\delta,\\
\rho&=h_*-\frac{\delta}{2},\\
\sigma&=1-t-\frac{\delta}{2},\\
\alpha&=4h_*-2\delta.
\end{aligned}
\tag{11}
\]

These satisfy

\[
\rho+\sigma=\lambda.
\]

Take

\[
0<\delta<
\min_{t\in J}\{h_*,1-t\}.
\]

Each term of (10) is increasing in both \(R_0\) and \(S_0\), including the third term, which contains \(R_0^{1/2}S_0\) after expansion.

Thus it suffices to check the full box \(R_0=R,\ S_0=S\). No dyadic re-factorization is being assumed.

#### Shift-length condition

We require \(AR^2\ll Q\). Its exponent is

\[
\alpha+2\rho=6h_*-3\delta.
\]

Now

\[
6h_*\leq t
\iff 10t\leq6K_0,
\]

which holds for \(t<1\), \(K_0\geq5/3\).

Hence the modulus-adapted shifts fit inside the original interval.

#### First term

\[
\frac{1+t+\sigma}{2}
=1-\frac{\delta}{4}.
\]

#### Second term

\[
\lambda+t-\frac{\alpha}{4}
=1-\frac{\delta}{2}.
\]

#### Third term

Its exponent is

\[
1-\frac{\delta}{2}
+\frac{1+t-K-2\rho}{4}.
\]

Because this term is worse for **smaller** \(N\), this needs a separate lower-height check.

For the moment take \(K_0=K\). Then

\[
1+t-K-2h_*=\frac{7+3t-6K}{7}\leq0,
\]

using \(K\geq5/3\) and \(t\leq1\). Thus the exponent is at most

\[
1-\frac{\delta}{4}.
\]

For uniformity over \(K\in[5/3,K_0]\), one must not silently replace \(K\) by \(K_0\) in this term. There are two repairs:

- Use sufficiently narrow fixed \(K\)-bands, with width smaller than the power-saving margin.
- Or choose the parameters (11) using the actual \(K\) of each \(N\), which is permitted in a pointwise estimate.

The second is simpler: it proves the stronger actual-\(K\) profile, and the displayed FA statement follows by monotonicity of that profile.

#### Fourth term

With parameters chosen using the actual \(K\), the exponent is

\[
\lambda+\frac{3t}{4}
+\frac{K-1+2\rho+\sigma+\alpha-t}{8}.
\]

Substitution gives

\[
1+\frac{14h_*+K-4t}{8}
-\frac{23\delta}{16}
=
1-\frac{23\delta}{16}.
\]

Thus all four terms have a power saving, before the arbitrarily small truncation losses.

The limiting constraint is

\[
14h_*+K-4t=0.
\]

Since \(\lambda=1-t+h_*-\delta\), this is precisely

\[
\boxed{\lambda<
1-t+\frac{4t-K}{14}
=\frac{14-K-10t}{14}.}
\]

This completes the candidate dispersion derivation.

---

## First unsupported estimate/gaps

### A. What still needs independent verification

I do not regard the calculation as a certified proof. The following are the first places I would ask an independent referee to check.

**1. The exact external factorable-sieve input.**

The argument needs the factorable remainder in a form supporting the common dispersion sum over \(q\), with coefficients independent of the individual residue sequence, or equivalently an application to the aggregate weighted sequence.

Arbitrary per-\(q\) coefficients inside the \(r\)-sum would invalidate the Cauchy–Schwarz extension from prime \(q\) to integer \(q\).

A safe construction to investigate is applying the sieve once to the aggregated multiset of all pairs \((q,\ell)\) with weights \(\log q\,W(\ell/P)\). The required remainder is then automatically aggregated before the factorization is chosen.

**2. Lemma FA.1, especially the uniform treatment of the zero frequency.**

The proposed bound does not require \(V_a\) to be large for all tuples. Small \(V_a\) is retained through the \(Q/(1+V_a)\) term and then summed using (7).

The concrete intermediate estimate to verify independently is

\[
\begin{aligned}
\Bigg|
\sum_{\substack{(q,m)=1\\(q(q+ma),s)=1}}
&w(q/Q)w((q+ma)/Q)\\
&\times e\left(
-\frac{nka\overline{q(q+ma)}}s+
\frac{nka}{sq(q+ma)}
\right)
\Bigg|
\\
&\ll P^{o(1)+O(\xi)}
\left(
\frac{\sqrt{n|k|a}}Q+
\frac{Q}{1+n|k|a/(sQ^2)}
\right).
\end{aligned}
\tag{12}
\]

This is a more localized test than checking a full new Brun–Titchmarsh theorem.

**3. Uniform Fourier separation.**

One should independently verify the interchange between Mellin/Fourier separation and the dispersion square, in particular that the transformed \(r\)-coefficients do not acquire \(q\)-dependence. The smooth weight depends multiplicatively on \(h/(qrs)\), so the intended separation has exactly the required form.

### B. Why this is not a circular argument

The estimate (10) uses no maximality of \(\mathcal M(N)\), no predicted number of large prime divisors, and no restricted-support condition.

All occurrences of \(N\) in the proposed proof are through its size, the Fourier multiplier, or the exact congruence.

### C. Check against the supplied earlier work

| Earlier route | Difference here |
|---|---|
| H⁺⁺ | Completes modulo the full dispersion modulus without differencing. |
| H′ | Uses ordinary shifts rather than shifts adapted to a factor of the completed modulus. |
| H‴ | Improves averaged determinant control, but does not retain the independent sieve factor \(s\). |
| Proposition F | Retains \(s\), but completes modulo \(ms\) before differencing. |
| Elementary collective budgets | Bound possible repetitions without producing a pointwise incidence estimate. |

The supplied materials do not contain the specific combination (3)–(10). The underlying modulus-adapted van der Corput idea is related to the classical \(q\)-analogue of van der Corput differencing; I do not claim that technique itself is new, or that a literature-wide priority check has been completed.

The proposed novelty is its placement inside this factorable dispersion square and the resulting exponent.

---

## Quantitative gain or obstruction

### 1. Improved smooth-support exponent

Write

\[
C_{\mathrm{FA}}(K,t)=\frac{28}{14-K-10t}.
\]

Combining FA with the small-modulus Bombieri–Vinogradov estimate would give

\[
\sum_{\substack{q\leq P^\theta\\q\ {\rm prime}}}
\log q\,n_N(q)
\leq
\left[
\frac12+
\frac{14}{5}
\log\left(\frac{9-K}{14-K-10\theta}\right)
+o(1)
\right]P.
\tag{13}
\]

For any fixed \(\theta<1\), the integration only needs compact subintervals of the FA range. The small interval immediately above \(1/2\) can be handled by Montgomery–Vaughan and then shrunk.

Prime powers omitted from (13) cause no difficulty here. Indeed,

\[
\sum_{\substack{p^a>\sqrt P,\ p^a\leq N\\a\geq2}}
\log p\,n_N(p^a)
\leq
\sum_{\substack{p^a>\sqrt P,\ p^a\leq N\\a\geq2}}
\log p\left(\frac{P}{p^a}+1\right)
=o(P)
\]

uniformly for \(K\leq2-\epsilon\). For example, the square contribution is

\[
O(P^{3/4}+\sqrt N),
\]

up to harmless logarithmic factors; higher powers are smaller.

Solving the equality in the mass threshold gives

\[
\boxed{
\theta_{\mathrm{FA}}(K)=
\frac12+\frac{9-K}{10}
\left[
1-\exp\left(-\frac{5(K-\frac12)}{14}\right)
\right].}
\tag{14}
\]

At \(K=5/3\),

\[
\begin{aligned}
\theta_{\mathrm{FA}}(5/3)
&=\frac12+\frac{11}{15}(1-e^{-5/12})\\
&=0.7498902\ldots.
\end{aligned}
\]

The function is increasing on the relevant \(K\)-interval. In particular, the candidate result excludes \(\theta\)-smooth support for every fixed

\[
\theta<0.7498902\ldots
\]

uniformly throughout the band.

This is not the same as excluding a first bad family: the supplied rank-chain observation already forces a prime very close to \(P\) somewhere. The useful improvement is that (13) requires **positive mass**, not just one such prime.

### 2. A concrete uniform incidence consequence

Take

\[
\theta=0.7498.
\]

At the worst endpoint \(K=5/3\), the margin in (13) is

\[
\begin{aligned}
\Delta
&=\frac76-\frac{14}{5}
\log\left(\frac{11000}{7253}\right)\\
&\approx 0.0005224.
\end{aligned}
\]

Consequently, if FA is verified,

\[
\boxed{
\sum_{q>P^{0.7498}\atop q\ {\rm prime}}
\log q\,n_N(q)
\geq 0.0005P
}
\tag{15}
\]

for all sufficiently large \(P\) and every \(N\) in the band.

This follows from the exact logarithmic factorization of all \(M_\ell\), not from a smooth-number heuristic.

Since each row contributes at most \(\log N\leq2L\), (15) forces at least

\[
0.00025\,\frac{P}{L}
\]

distinct rows with a prime factor exceeding \(P^{0.7498}\).

The two thresholds \(0.7498\) and \(0.0005\) are deliberately below the limiting values.

### 3. Collective-deficit consequence

The preceding incidence estimate can be combined with a relatively inexpensive upper sieve near \(P\).

Here a separate uniformity issue matters: a fixed-\(t\) estimate cannot be applied without justification to \(t\to1\).

One way around it is to use the unshifted H⁺⁺ argument at the deliberately small fixed level \(\lambda=0.1\). Its diagonal bound, retaining logarithmic rather than \(P^{o(1)}\) losses, is

\[
\ll (PQ)^{1/2}L^C,
\]

while its off-diagonal exponent is at most

\[
\frac12+\frac{3}{20}+\frac14=0.90
\]

at the worst endpoint \(t=1,K=2\).

The logarithmic diagonal form follows by keeping the bounded sieve coefficients, the \(O(RH\log R)\) diagonal count and the rapidly decaying dyadic \(h\)-weights separately. It should be included in the independent audit.

Consequently, for a sufficiently large constant \(B\), the interval

\[
P^{1-10^{-5}}<q\leq P/L^B
\]

would cost at most

\[
(20\cdot10^{-5}+o(1))P.
\]

The final polylogarithmic range can instead be bounded by the elementary switched two-dimensional upper sieve: write

\[
N-\ell=bq,\qquad q>P/L^B.
\]

For fixed \(b\), the \(q\)-interval has length at least \(P^\epsilon/L^B\), apart from truncation at the endpoints. An upper sieve on \(q\) and \(N-bq\), excluding the exceptional local primes dividing \(2bN\), gives in total

\[
\sum_{q>P/L^B}^{P}\log q\,n_N(q)
\ll_{\epsilon,B}P\frac{(\log L)^3}{L}
=o(P).
\]

For this last estimate one may use a fixed small sieve level \(P^{c\epsilon}\), with \(c>0\) sufficiently small: the total number of \(b\)'s is \(O(P^{1-\epsilon}L^B)\), and the elementary sieve remainders remain \(o(P/L)\) after summation.

Thus the proposed top-tail bound is

\[
\sum_{P^{1-10^{-5}}<q\leq P}
\log q\,n_N(q)
\leq(0.0002+o(1))P.
\tag{16}
\]

Under badness, there are no prime factors above \(P\). Subtracting (16) from (15) yields at least \(0.0003P-o(P)\) logarithmic mass in

\[
\mathcal Q=
\left(P^{0.7498},P^{1-10^{-5}}\right].
\]

Now let \(D\) denote the deficient rows.

Every nondeficient row has a private prime-power certificate. Two different rows cannot have private certificates with the same prime base: their powers are comparable by divisibility.

Therefore the nondeficient rows with certificates of base below \(P/L^B\) number at most

\[
\pi(P/L^B)=o(P/L).
\]

Those with larger bases are bounded by the top polylogarithmic-range incidence estimate above. Hence

\[
|I\setminus D|=o(P/L).
\]

The rows outside \(D\) contribute \(o(P)\) total logarithmic mass, so

\[
\sum_{q\in\mathcal Q}\log q\,m_D(q)
\geq (0.0003-o(1))P,
\]

where

\[
m_D(q)=\#\{\ell\in D:q\mid N-\ell\}.
\]

Finally, the primes in \(\mathcal Q\) with

\[
m_D(q)<P^{1/200000}
\]

contribute at most

\[
P^{1/200000}
\sum_{q\leq P^{1-10^{-5}}}\log q
\ll P^{1-1/200000}=o(P).
\]

We arrive at the following proposed collective statement.

> **Corollary FA-D — collective high-prime sharing.**  
> Subject to verification of FA and the top-tail uniformity argument, every bad family with \(5/3\leq K\leq2-\epsilon\), for sufficiently large \(P\), contains at least
> \[
> \boxed{10^{-4}\frac P{\log P}}
> \]
> distinct deficient rows \(\ell\), each admitting a prime divisor
> \[
> P^{0.7498}<q\leq P^{0.99999},
> \quad q\mid N-\ell,
> \]
> such that
> \[
> \boxed{m_D(q)\geq P^{1/200000}.}
> \]

The constants are intentionally conservative.

This does not contradict the supplied elementary multiplicity bound. For example, a prime \(q\asymp P^{0.9}\) may divide as many as \(O(P^{0.1})\) rows by spacing alone.

The point is that a successful structural argument would now have to address **a positive density of large, highly repeated prime incidences**, rather than the existence of two individually satisfiable difference certificates.

### 4. Remaining two-dimensional completion barrier

Combining FA and F, their first branches cross when

\[
\frac{14-K-10t}{14}
=
\frac{6-K-3t}{6},
\]

namely

\[
t_c=\frac{4K}{9}.
\]

At \(K=5/3\), this is \(20/27\).

The integrated cost of using FA below the crossing and F above it is

\[
\begin{aligned}
\mathcal C_{\mathrm{FA+F}}
&=\frac{14}{5}\log\left(\frac{198}{133}\right)
+4\log\left(\frac{19}{12}\right)\\
&\approx 2.9523.
\end{aligned}
\]

This remains approximately \(2.53\) times the closing budget.

The reason is explicit in (5). After the adapted shift, the nonzero-frequency cost is

\[
\sqrt{sV_a}
=\frac{\sqrt{n|k|a}}Q.
\]

It is **independent of \(s\)**. The modulus reduction is real, but the remaining archimedean height exactly compensates the \(s\)-dependence in the individual Weil estimate.

Summing that estimate over \(s\) trivially therefore leaves a potentially important source of cancellation unused.

A genuinely joint next estimate would concern

\[
\begin{aligned}
\mathscr C_{m,k,a}
=\sum_{\substack{s\asymp S_0\\(s,m)=1}}
\sum_{\substack{(q,m)=1\\(q(q+ma),s)=1}}
&w(q/Q)w((q+ma)/Q)\\
&\times
e\left(
-\frac{nka\overline{q(q+ma)}}s+
\frac{nka}{sq(q+ma)}
\right).
\end{aligned}
\]

Taking absolute values only **after** the \(s\)-sum, an improvement of the form

\[
\boxed{
|\mathscr C_{m,k,a}|
\ll P^{o(1)}
\left[
S_0^{1-\nu}\frac{\sqrt{n|k|a}}Q
+
\sum_{s\asymp S_0}
\frac{Q}{1+n|k|a/(sQ^2)}
\right]
}
\tag{17}
\]

for some fixed \(\nu>0\), or a corresponding averaged version, would improve the nonzero-frequency constraint to

\[
14h_*<4t-K+2\nu\sigma.
\]

In the regime \(\sigma\approx1-t\), the resulting candidate level becomes

\[
\lambda_{\mathrm{FA},\nu}
=
\frac{14-K-10t+2\nu(1-t)}{14},
\]

subject to the shift and diagonal constraints.

**Equation (17) is unsupported.** It is not used in the proposed FA result.

There is also a precise limitation: even square-root cancellation in \(s\), corresponding formally to \(\nu=1/2\), would improve the level at \(t=2/3\) by only

\[
\frac{1-t}{14}=\frac1{42}.
\]

Moreover, this gain vanishes as \(t\to1\). The original dispersion diagonal still forces

\[
\sigma<1-t.
\]

Thus merely obtaining cancellation in the retained factor is unlikely to close Ω without a further change in the dispersion architecture.

---

## Next action

I recommend the following order of work.

1. **Independently audit Lemma FA.1, equation (12).**  
   In particular, check the coprimality removal, the exceptional primes in the complete rational sums, and the zero-frequency treatment for small \(V_a\).

2. **Reproduce the block exponent calculation in Lemma FA.2.**  
   This is the shortest route to accepting or refuting the proposed new exponent
   \[
   \boxed{\lambda_{\mathrm{FA}}=(14-K-10t)/14.}
   \]

3. **Verify the exact form of the common factorable linear-sieve remainder.**  
   If common coefficients are unavailable, test the aggregate-multiset construction before using any dispersion estimates.

4. **Audit FA-D separately.**  
   Its main additional obligation is the uniform top-tail estimate, not the collective counting argument.

5. **Investigate (17) only after those checks.**  
   The appropriate intermediate target is a signed joint correlation estimate, rather than another elementary deficit budget or an assumed EH-level distribution result.

**Cycle verdict:** There is a concrete, potentially new pointwise exponent and an associated collective-deficit consequence worth independent review. The proposed argument still leaves a substantial quantitative gap to Lemma Ω. Neither Wall II nor Goldbach is established.