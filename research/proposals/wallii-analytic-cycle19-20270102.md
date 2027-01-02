# 2027-01-02 — Mur II / signed Type I: finite mark lemma and pole-subtracted fourth moment

**Status:** standalone asymptotic analytic lemmas (proved below from published estimates); NOT a proof of Type I at level .055, NOT a proof of the 16-group bound or Goldbach. No numerical effective threshold claimed. No Lean certificate. Source: sprint run `53340432659`, analytic/referee artifacts, source commit `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`; analytic §9 (36)–(38), §6.2 (20), referee §1, not the separate HT4 lane. Prior approaches `chatgpt-2026-12-29-wall-II-mellin-poisson-core.md` (continuous subtraction) and `wallii-global-exceptional-conductors-20270101.md` (exceptional conductors): the present increment is an explicit all-small-conductor bound for the new finite divisor mark, not a repetition of a rough-prime or exceptional-set estimate.

## 1. Exact uniform finite mark lemma (fills the stated gap in (37))

Fix constants `0 < a_* <= a <= b0 < 10^-4` (where `a_*` is the smallest scale), `C0>0`. Let P tend to infinity, `Ne <= P^C0` be a positive integer, and `P^a <= J <= P^(2a)`. Let `|lambda_l| <= 1` supported on `l <= P^(a/4)`. Define

\[
\mathcal{J}_\chi(z)=\frac1J\sum_{J<j\le 2J}\frac{\varphi(j)}j 1_{(j,Ne)=1}\Big(\sum_{l\mid j}\lambda_l\Big)\chi(j)j^{-iz}W(j/J).
\]

Here `W=1` on the dyad is allowed, or `W` is fixed bounded-variation weight with supremum and variation bounded independently of P (polylogarithmic bounds also harmless). The same proof covers any subinterval of this dyad. Define

\[
d_0=\xi_0=a_*/40,\quad k_*=\lceil 4/a_*\rceil,\quad
\theta=\frac{a_*}{20k_*^2(k_*-1)},\quad \kappa_0=\theta/4.
\]

Uniformly for all Dirichlet characters modulo `c<=P^d0` (including the principal character), all eligible N,e, all coefficients above and `P^xi0 <= |z| <= P`,

\[
|\mathcal{J}_\chi(z)|\ll P^{-\kappa_0}. \tag{A}
\]

Uniformly for all **nonprincipal** characters in this modulus range and `|z|<=P^xi0`,

\[
|\mathcal{J}_\chi(z)|\ll P^{-a_*/10+o(1)}. \tag{B}
\]

In particular any fixed loss `P^{o(1)}` in normalizing the finite mark can be absorbed, and `P^{d0+xi0}` in the low-frequency conductor/time sum leaves a strict exponent saving. These constants are deliberately conservative. They are not practical numerical exponents.

**Truncation.** Use the exact expansions
\[
\varphi(j)/j=\sum_{v\mid j}\mu(v)/v,\qquad
1_{(j,Ne)=1}=\sum_{h\mid(j,Ne)}\mu(h).
\]
Truncate both `v,h <= P^(a/10)`. The first tail, before expanding the coprimality indicator, is bounded pointwise by `P^(-a/10) tau(j)^2`. For the second tail after the first truncation, the unrestricted product of the other two divisor sums is bounded by `tau(j)^2=P^{o(1)}` uniformly; for each divisor `h|Ne` with `h<=2J`, the number of multiples in the dyad is at most `J/h+1<=3J/h`, whereas larger h have none. As `tau(Ne)=P^{o(1)}`, the second normalized tail is `P^(-a/10+o(1))`. Both arguments allow a moving target and arbitrary complex lambda_l. They do not use prime exponential sums or equidistribution.

Set `D=lcm(l,v,h)`. Then `D <= P^(.45a)` and the remaining inner sums are over `j=Dm`, `J/D < m <= 2J/D`. The factor `chi(D)D^(-iz)` has magnitude at most 1. Write `X=J/D`, then `X>=P^(.55a)`. Split `m` into classes modulo c. In each class, summing over the integer parameter n with `m=cn+r` has interval scale `H=X/c >= P^(.525 a_*) >= P^(a_*/2)`. We allow partial end intervals by proving estimates for every subinterval and using partial summation. Throughout the interval `cn+r` is comparable to X.

**Derivative bound; primary source directly inspected.** D. R. Heath-Brown, *A New k-th Derivative Estimate for Exponential Sums via Vinogradov's Mean Value Theorem*, Theorem 1, manuscript p. 3, [arXiv:1601.04493](https://arxiv.org/abs/1601.04493), [Oxford author PDF](https://ora.ox.ac.uk/objects/uuid%3A18acb1dd-6b8b-43a7-8205-2b97a6da55fb/files/md99f066b322997f619c4e9e272ebd878). For integer k>=3 and a real C^k phase with `lambda <= f^(k) <= A lambda` on the summation interval, the estimate is
\[
\sum e(f(n))\ll_{A,k,\epsilon}H^{1+\epsilon}
\left(\lambda^{1/[k(k-1)]}+H^{-1/[k(k-1)]}+H^{-2/[k(k-1)]}\lambda^{-2/[k^2(k-1)]}\right).
\]
For negative kth derivative, replace f by -f. A subinterval of length h<=H can use the same lambda and replace h by H on the RHS, since all resulting powers of h are positive for k>=3. Constant-sized subintervals have the trivial bound. Translation of the summation variable does not change the assumptions. Here `f(n)=-z log(cn+r)/(2 pi)` and `lambda` is comparable (constants depending on k, independent of c,r,X,z) to `|z|H^{-k}`; fixed derivative sign is immediate. Thus the three normalized factors are bounded, up to fixed constants, by
\[
(|z|H^{-k})^{1/[k(k-1)]},\quad H^{-1/[k(k-1)]},\quad |z|^{-2/[k^2(k-1)]}.
\]
With `k=k_*`, `|z|<=P`, `H>=P^(a_*/2)` the first saves at least `1/[k(k-1)]` since `k a_*/2 >=2`; the second saves `a_*/[2 k(k-1)]`; the third saves `2 xi0/[k^2(k-1)] = theta`. Each saving is at least theta. Because `H<=P` choose epsilon=theta/4, absorbing fixed dyadic constants to get a bound `O(H P^(-theta/2))` for each class, including partial summation with W. Summing c classes and dividing by J gives `O(P^(-theta/2)/D)`. Summing over the retained tuples costs only
\[
\sum_{l,v,h\mid Ne\ (h\text{ only})}\frac1{vD}
\le \tau(Ne)\sum_{v\le P^{a/10}}\frac1v\sum_{l\le P^{a/4}}\frac1l=P^{o(1)},
\]
where the shorthand means l,v run over their full allowed ranges and only h is a divisor of Ne. This works because D>=l. Counting tuples instead would destroy the gain. With both truncation errors, this proves (A).

**Low frequency.** A nonprincipal character has complete period sum zero, so every interval sum in m is bounded by `2c`. Abel summation including the smooth/bounded-variation weight gives `O(c(1+|z|))` for the unnormalized inner sum, since the phase has variation bounded by `|z| log 2`. Divide by J and obtain `(1/D) O(c(1+|z|)/X)`. Since `X>=P^(.55a)` and `d0+xi0=a_*/20`, the normalized inner saving is at least `.50 a_*`, more than the truncation loss. Sum the tuple weights as above, giving (B). Primitive status is not needed for (A) or (B).

**Conductor/frequency budget.** For all `c<=P^d0`, summing the characters with weight `1/c` costs at most `P^d0`, since there are at most `phi(c)<=c` characters. The low-frequency interval contributes at most `2P^xi0`. The remaining bounded polynomial factors and reciprocal divisibility loss in (17), *if their stated normalization and weights have been justified*, give aggregate nonprincipal low-frequency saving at least `a_*/20-o(1)`. For high frequencies (A) is a uniform pointwise multiplier for the absolute integral; it can be inserted after dyadic decomposition. The upper limit `P^(K-1+xi)` fits `P` whenever `xi<=.32`. The mark's finite scale count, fixed roughness parameter, and harmonic normalization do not change this exponent.

## 2. Corrected fourth moment and exact pole cancellation

For smooth W compactly supported in a fixed subinterval of `(0,infinity)`, let
\[
Y_\chi(z)=Y^{-1}\sum_{n\ge1}W(n/Y)\chi(n)n^{-iz},\quad
M_Y(z)=Y^{-iz}\int_0^\infty W(t)t^{-iz}\,dt,
\quad Y_\chi^\circ=Y_\chi-1_{c=1}M_Y.
\]
Here c=1 refers to the primitive principal character, after all imprimitive restrictions have been expanded. The factor `Y^(-iz)` is required (omitted in (38) except for its caveat). For positive Y and all real z, Mellin inversion and contour shift give
\[
Y_\chi^\circ(z)=\frac{Y^{-1/2}}{2\pi}\int_{\mathbb R}\widehat W(1/2+iv)Y^{iv} L(1/2+i(z+v),\chi)\,dv.
\]
Indeed start at Re(s)>1 in the Mellin integral with `Y^(s-1)L(s+iz,chi)`, and shift to 1/2, crossing the pole `s=1-iz` only when c=1. Its residue equals M_Y. The contour shift is justified by rapid Mellin decay and polynomial vertical growth; uniform cutoff families require uniform seminorm control. Hölder against `|hat W|` and Fubini give
\[
\sum_{c\le C}\sum_\chi^*\int_{-T}^T |Y_\chi^\circ(z)|^4dz
\ll_{W,\epsilon} Y^{-2} C^2 T(CT)^\epsilon,\qquad C,T\ge2. \tag{C}
\]
For detail: the shifted critical-line integral of `|L|^4` is contained in `[-T-|v|,T+|v|]`; use the fixed-modulus fourth moment below, sum c<=C, and integrate the rapid-decay Mellin weight. The c=1 term uses the classical zeta fourth-moment bound `O(T log^4(2T))` (Ingham, 1926). For c>=2, the primary source is H. M. Bui and D. R. Heath-Brown, *A note on the fourth moment of Dirichlet L-functions*, [arXiv:0903.4008, Theorem 1, p.2 of PDF](https://arxiv.org/pdf/0903.4008), inspected. It gives, for q,T>=2, a main term of order at most `qT (qT)^epsilon` and error `O(qT(log qT)^(7/2))`; the exact displayed main term is `phi*(q) T /(2 pi^2) prod_{p|q} (1-1/p)^3/(1+1/p) (log qT)^4` times `1+O(omega(q)/log q * sqrt(q/phi(q)))`. Summing over primitive characters and over q supplies `C^2 T (CT)^epsilon`, negative t by conjugation. This proves (C), with the standard zeta moment as separate classical input. In the notation of (20), `C=P^d`, `T=P^tau`, `Y=P^(w-b-F)`, this is the requested exponent **only for the pole-subtracted polynomial**. If T extends to P^(tau+xi), the exponent incurs that additional loss; choice of xi must be made relative to all fixed margins. No smoothing-family dependence is hidden in (C).

**Exact reference subtraction at each modulus.** Let D0 be a Type I modulus, `g=(D0,N)`, `m=D0/g`; q,r>D0 are prime, and `(j,N)=1`. Then `D0 | N-qrjy` is possible only when `(j,D0)=1`: if p divides j,D0 then p divides N, contradicting the coprimality condition. Likewise the reference congruences `D0|n, j|N-n` are empty there. On the allowed j, force `g|y`, put `y=gy'`, and use the reduced residue `N/g * (qrj)^(-1) mod m`. The primitive-principal contribution after character expansion and Möbius inversion of `(y',m)=1` has continuous density in y equal to
\[
\frac1{g\varphi(m)}\sum_{f\mid m}\frac{\mu(f)}f=\frac1{gm}=\frac1{D0}.
\]
This identity includes m=1. With a smooth compactly supported endpoint weight `psi(n/P)` in `(0,1)`, the unrestricted integral in y is `P/(qrj) integral psi`, by affine substitution `n=N-qrjy`; N>P ensures y>0 for the support. The reference progression has modulus D0*j by CRT and is `P/(D0*j) integral psi + O_psi(1)` by elementary sum-integral comparison. Multiplication by the reciprocal weights `1/(qr)` and linear summation match the continuous terms exactly, *provided all dyadic/cofactor partitions are matched in that reference or summed back to unity*. This identity must be used before any absolute values. It does not authorize subtracting a different cutoff's continuous term. For an individual smooth dyad with an auxiliary cutoff, use explicitly its restricted integral, not automatically the full one.

**Low-frequency principal.** For Y>0, Euler summation gives `|Y_1(z)-M_Y(z)| <<_W (1+|z|)/Y`. Also `|Y_1^circ(z)|<<_W 1` uniformly in Y because a nonempty dyadic sum forces Y bounded below and the integral is uniformly bounded. In the geometry `w>=delta`, `b<=b0<=delta/10`, if `F<=delta/4`, then `Y>=P^(.65 delta)` and integrating `|z|<=P^xi0` costs at most `P^(2xi0-.65delta+o(1))`. If `F>delta/4`, use the uniform constant bound and reciprocal factor `P^-F`, costing at most `P^(xi0-delta/4+o(1))`. Thus the principal low-frequency issue can be removed at the level of (17) with these assumptions and the exact reference matching. In the high-frequency range, M_Y has arbitrary power decay in z for fixed W, independently of Y in modulus; track it separately if applying the original product-polynomial large sieve. The same decay observation is not automatic for varying cutoffs with large seminorms.

## 3. What remains; coverage matrix

| Component | Result of this audit | Dependency / unresolved issue |
|---|---|---|
| Finite mark (36)–(37) | Proved A,B, explicit exponents; fixed BV test weights | HB 2016 Thm 1; elementary divisor bound |
| Cofactor fourth moment (20) | False uncorrected; proved C for fixed smooth weights | Bui–HB 2009 Thm 1 + classical zeta fourth moment |
| Principal reference (18) | Exact CRT and density cancellation at matched complete cutoff | Check actual partitions and endpoint error |
| Sparse set (21), reduction (17) | Not independently re-proved here | Uniform Gram bounds, conductor weights, varying cutoff losses |
| Signed Type II, group transfer | Untouched | First substantive analytic closure still missing |

Even the supplied balanced exponent `max(-sigma-d-F,-.0114-F)` and long-prime exponent (35) do not independently certify the Type I reduction. In particular smoothing/short and empty cofactor cells, the dyadic cancellation and imprimitive weights in (17), and the costs of extending the integration limit and all variation losses must be checked simultaneously with the tiny saving kappa0. The correct next test is to insert A–C into a fully specified smoothing and conductor decomposition, with fixed admissible xi below the smallest margin, then check the exact signed Type II bilinear forms. Do not promote `P^.055` or the threshold `.28` into the proved ledger without that work. All statements here are for fixed positive a_* and sufficiently large P, not a finite numerical verification or uniformity as a_* tends to zero. No new paid calls, workflow reruns, or changes to main.
