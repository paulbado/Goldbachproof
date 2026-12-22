# Effective large-height reduction to K < 47 using small-modulus reciprocal phases

- **Author (lane):** ChatGPT (PI Idriss Olivier Bado)
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / complementary high-height bands and effectivity
- **Status:** proposal with written derivation and exact arithmetic checks; analytic dependencies still require independent review
- **Assumptions:** Lemma S and the proof framework of Proposition 16.3χ in docs/hypothesis-T.md §§2–8 (MRSTT arXiv:2106.03335 Lemma 4.1; Graham–Kolesnik Th. 2.8; Vaaler 1985; Halberstam–Richert Th. 3.2). Effective PNT and Mertens estimates as in that document and docs/theorem-W-dependencies.md; Montgomery–Vaughan Brun–Titchmarsh; Akbary–Hambrook, *A variant of the Bombieri–Vinogradov theorem with explicit constants and applications*, arXiv:1309.2730v2, Cor. 1.4 (1.3), [primary PDF](https://www.cs.uleth.ca/~akbary/EBVT-Final.pdf). The fixed-ceiling formulation uses K≤959 from the reconstructed Theorem W; §7 removes that dependency, using only the initial effective height estimate [CC] Th. 15.1 (reconstructed in the source, independent audit pending).
- **Dependencies:** docs/hypothesis-T.md, docs/theorem-W-dependencies.md, issue #1 comments of 2026-12-22 12:28 and 12:31 UTC (LCM collapse and previous cutoff 49). Companion exact Python checker and Lean rational checks. No result from PR #57's exceptional pairs is assumed.

## Statement

Write $P$ for an odd prime, $N$ for an even integer and $L=\log P$,
$K=\log N/L$. Assume $4\le K\le959$ and BadFamily: for every odd
prime $3\le\ell\le P$, every prime factor of $N-\ell$ is
strictly smaller than $P$. Put $M_\ell=N-\ell$,
$B=\prod_\ell M_\ell/\mathop{\rm lcm}_\ell M_\ell$ and
$n_N(d)=\#\{\ell:d\mid M_\ell\}$.

Define
$$c'=2^{-19}(499/1000)^3,\qquad c=(99/100)c',
\qquad \gamma_K=c/K^2.$$
Uniformly in this range of K, the stated inputs imply
$$\frac{\log\mathop{\rm lcm}_\ell M_\ell}{P}
=O_{959}(\log L/L),\qquad
\frac{\log B}{P}=K+O_{959}(\log L/L),$$
and
$$\frac{\log B}{P}\le
U(K)+o_{959}(1),\qquad
U(K)=\frac12+2\log\frac{K^2}{4c}+3\log3.$$
All error functions can be chosen effective under the listed inputs.
Since $U(47)<46.96$ and $K-U(K)$ increases for $K\ge47$,
there is an effective (not computed) threshold beyond which BadFamily
cannot occur for $47\le K\le959$. Combined with W, the new
large-height cutoff is $N<P^{47}$ for sufficiently large P.
This is a complement-band reduction, not a proof of the remaining Wall II.

## Proof or derivation

### 1. Improve the reciprocal phase constant at small moduli

Restrict Proposition 16.3χ to $d\le X^{1/100}$, with the same
$I\subseteq(X/2,X]$, $|Y|\ge X^2/64$ and
$\Omega=\log(2|Y|)$. The Type I inner progression length in §4
now satisfies $Z=X/(2ad)\ge X^{2/3-1/100}/2$, since $a\le X^{1/3}$.
The Type II longer dyadic side in §5 still satisfies
$M\ge\sqrt{X/8}$. Both logarithms are at least
$(499/1000)\log X$ for effectively large X. In each use of
Lemma S, the phase parameter still satisfies the original lower bound
$|A|\ge Z^{3/2}$ or $|a'|\ge M^{3/2}$ and its doubled logarithm
is at most Ω. These checks use the unchanged inequalities in §§4–5;
restriction of d does not weaken them. The power saving is still
$X^{-1/155}$ before Cauchy–Schwarz since
$499/(1000\cdot62)>1/155$. The progression endpoint cost is
$O(X^{1/3+1/100}L_X^2)$, absorbed by $XL_X^5 X^{-1/310}$.
Type II is unchanged except for this larger logarithmic lower bound;
taking the square root halves the exponential constant. Thus the
same proof gives
$$\left|\sum_{n\in I}\Lambda(n)\chi(n)e(Y/n)\right|
\ll X\log^5(2X)\left(X^{-1/310}
+\exp[-c'(\log X)^3/\Omega^2]\right).\tag{1}$$
The original c_* in §6 was $2^{-18}(2/5)^3/2$;
here the small character moduli permit replacing 2/5 by 499/1000.
No new unproved prime-distribution input is introduced by this change.

### 2. Uniform high dyadic blocks, retaining the sieve denominator

For $P^{999/1000}/2\le Q\le P/2$, put $X=2Q$,
$u=\log(P/Q)/L$ and
$$E=X^{-1/310}+\exp\left(-\frac{c'(\log X)^3}{(K+1/100)^2 L^2}\right),
\quad D^3=\frac{P}{Q} E^{-1}L^{-10},\quad H=\lceil D^2 L^4\rceil.$$
Then $D^3\le2P^{1/1000+1/310}$, so for sufficiently large P,
$D^2<P^{3/1000}$, $H<P^{4/1000}$, $2H\le P^{1/100}$,
$D^2<X^{1/100}$ and $D^2<Q$.
For $t=\log X/L\ge999/1000$,
$$t^3(K/(K+1/100))^2\ge (999/1000)^3(400/401)^2>99/100.$$
The power term has exponent $t/310>\gamma_K$. Consequently
$\log E^{-1}\ge\gamma_KL-\log2$ uniformly, with
$\gamma_K\ge c/959^2>0$. In particular D tends to infinity
uniformly. For the two reciprocal endpoints of §7,
$Y=\pm h(N-3)/(2d)$ or $\pm h(N-P)/(2d)$, $1\le|h|\le H$,
$d<D^2$. Then $|Y|\ge P^4/(4D^2)>X^2/64$ and
$\Omega\le\log(2HN)\le(K+1/100)L$, so (1) applies.

In §7's nonnegative multiset, use the odd b condition and sieve the
odd prime divisors below D. For squarefree odd $d<D^2$, $d<Q$
guarantees the inverse of q modulo d and one parity-compatible
class modulo 2d, including when $d\mid N$. Thus local density
is 1/d. The exact floor-count formula, Vaaler truncation, endpoint
integer correction and character Fourier expansion from §§7.1–7.5
give
$$|r_d|\ll Q/H+\sqrt d(2+\log H)(QL^5E+\sqrt Q L)+KL.$$
The Fourier L1 bound is at most $\sqrt d$. Integer endpoints
mean $q\mid N-3$ or $q\mid N-P$, so their full log weight
is at most $2KL$. The prime-power replacement of Λ costs
$O(\sqrt Q L)$. All these estimates apply even to $Q=P/2$:
the upper endpoint is P, and the only constraints are those just
checked (no requirement $P/Q\ge4$ was used).

Let $S_Q=\sum_{Q<q\le2Q}\log q\,n_N(q)$ over primes q.
Selberg's dimension-one majorant from §8 gives
$G(D)\ge(\log D-1)/2$ and main numerator
$\mathcal X=(P-3)\sum_{Q<q\le2Q}\log q/(2q)
\le P(\log2+O(1/L))/2$.
For $\sum_{d<D^2}\tau_3(d)|r_d|$, the respective terms are
$$O(Q/L^2),\quad O(QL^8ED^3)=O(P/L^2),\quad
O(\sqrt Q L^4 D^3)=o(P/L^2),\quad O(KL^3 D^2)=o(P/L^2).$$
Rows $\ell<D$ cost at most DKL, also $o(P/L^2)$.
Using $\log D\ge (u+\gamma_K)L/3-(10\log L+\log2)/3$
and expanding the reciprocal uniformly since $\gamma_K\ge c/959^2$,
we obtain
$$\boxed{\frac{S_Q}{P}\le \frac{3\log2}{L(u+\gamma_K)}
+O_{959}(\log L/L^2).}\tag{2}$$
The error constant is large but effective conditional on the sieve
and phase inputs. This uses the main-term coefficient before the
factor-two slack in (8.1) of the source.

### 3. Global support and LCM collapse with rate

Use full dyads $Q_j=P/2^j$, $j=1,\ldots,
\lceil\log_2 L\rceil$. They cover $P/L<q\le P$ and all
satisfy §2 for large P. By (2) their total weighted incidences
are $O_{959}(P\log L/L)$. Each present q in that range
contributes at least $\log(P/L)$, so there are
$O_{959}(P\log L/L^2)$ such q.
Below $P/L$ the effective PNT bounds the total number of primes
by $O(P/L^2)$. In a BadFamily *all* prime factors belong to
these two ranges. Every prime power occurring in the LCM has
logarithm at most $\log N=KL$, hence its log is
$O_{959}(P\log L/L)$. This is an explicit support-rate
version of the issue's LCM-collapse argument.
Also uniformly
$$\sum_{\ell}\log(N-\ell)
=(\pi(P)-1)KL+O(P^2/N)=KP+O_{959}(P/L).$$
Subtracting the LCM log proves the first assertions.

### 4. Effective lower-prime repetition mass

The elementary valuation identity is
$$\log B=\sum_{q\ {
m prime}}\sum_{b\ge1}
\log q\,(n_N(q^b)-1)_+.$$
Any nonzero summand satisfies $q^b\le(P-3)/2$, because
two odd primes in the same residue differ by a nonzero
multiple of $2q^b$. q=2 contributes zero by parity, and
$q\mid N$ contributes zero because only the row $\ell=q$
can be divisible by q.

For $b\ge2$, BT gives $n_N(q^b)\le
2P/[\varphi(q^b)\log(P/q^b)]$ in nonzero terms.
For $q^b\le\sqrt P$, divide by P and bound by
$(4/L)\sum_{q\ge3,b\ge2}\log q/\varphi(q^b)=O(1/L)$,
since summing powers gives $1/(q-1)^2$.
For $\sqrt P<q^b\le P/2$, replace the logarithmic denominator
by log 2. The tail tends effectively to zero: split at
$q>P^{1/8}$ and use the convergent integer tail
$\sum_{m>P^{1/8}}\log m/(m-1)^2$; for $q\le P^{1/8}$
the geometric power tail is $\ll P^{-1/2}$ per q before
log q weighting. This proves total higher-power mass $o(P)$.

For $b=1$, set $Q_1=L^{10}$, $D_0=\sqrt P/L^{10}$.
For sufficiently large P, $1\le Q_1\le D_0\le\sqrt P$.
For $q\le Q_1$ use BT and Mertens, giving mass
$O(P\log L/L)$.
For $Q_1<q\le D_0$ prime, $q\nmid N$, use **effective**
Akbary–Hambrook Corollary 1.4 (1.3) at x=P, Q=D_0.
Since the least prime factor of q is q, its hypothesis is satisfied.
The sum of absolute maximal reduced-residue counting errors is at most
$$ C\big(4P/Q_1+4\sqrt P D_0+18P^{2/3}D_0^{1/2}
+5P^{5/6}\log(eD_0/Q_1)\big)L^{9/2}=o(P/L).$$
Multiplication by log q≤L leaves o(P). The main term is bounded
above by
$\pi(P)\sum_{q\le D_0}\log q/(q-1)=(1/2+o(1))P$.
Thus all first-power mass up to D_0 is at most
$(1/2+o(1))P$. This use of growing least-prime-factor
cutoff avoids the ineffective Siegel–Walfisz constants of ordinary BV.

### 5. Optimize the middle/top partition

Put $\Delta=\log2/L$, $J=\lceil2\gamma_K/\Delta\rceil$,
$Q_*=P/2^J$. For sufficiently large P the entire blocks
$Q_j=P/2^j$, $1\le j\le J$, qualify for (2):
$2\gamma_K\le 2c/16<1/1000$,
$J\Delta\le2\gamma_K+\Delta$, and $Q_*\ge P^{999/1000}/2$.
Also $D_0<Q_*$. Apply BT and effective Mertens partial
summation to $D_0<q\le Q_*$. In units of P the upper bound is
$$2\int_{\log D_0/L}^{1-J\Delta}\frac{dt}{1-t}+o_{959}(1)
\le 2\log\frac{1/2}{2\gamma_K}+o_{959}(1).$$
For example, the measure with cumulative
$\sum_{q\le e^{tL}}\log q/(q-1)=tL+O(1)$ has an
effective bounded error; integration by parts against
$2/[L(1-t)]$ costs $O(1/(\gamma_K L))$.
The lower endpoint tending to 1/2, and the positive uniform
lower bound for gamma, justify the uniform errors.

For the top range $Q_*<q\le P$, sum (2) and use the
decreasing integrand:
$$\frac{1}{P}\sum_{j=1}^JS_{Q_j}
\le 3\sum_{j=1}^J\frac{\Delta}{\gamma_K+j\Delta}
+O_{959}(\log L/L)
\le3\log(1+J\Delta/\gamma_K)+o_{959}(1)
=3\log3+o_{959}(1).$$
We overcount the top range (repetition is already zero above P/2),
which is permissible and avoids any endpoint loss. Combining
the three parts and the higher powers yields U(K).

### 6. Strict numerical margin (exact certificate)

$c=12300898401/52428800000000000$.
Let $R=27(47^2/(4c))^2$ and
$A=\sum_{j=0}^{10}3^j/j!$,
$T=\sum_{j=0}^{10}(73/50)^j/j!$. Direct rational evaluation
gives $A^{15}T>R$. As $e^3>A$, $e^{73/50}>T$,
we have $e^{46.46}>R$, hence $U(47)<46.96$.
For $K\ge47$,
$U(K)-U(47)=4\log(K/47)\le4(K/47-1)$,
so $K-U(K)>0.04$ uniformly there. With the effective
uniform error functions, choose P large enough that their sum
is below 0.04. This contradicts the two bounds on log B.

### 7. Growing-height uniformity: bypass the intermediate Theorem W

The compact ceiling 959 is actually unnecessary. Let $A=A(L)\ge4$,
and suppose $A^3\log L/L\to0$ effectively. For all $4\le K\le A$,
the derivation above is uniform with the following tracked errors.
In particular take $A=32000(1+\log L)$ from Part A of
docs/theorem-W-dependencies.md (reconstructed Th. 15.1).
No use of its Part B or Theorem W's absent-prime lower bound
(17.47) is needed for this strengthening.

Indeed $\gamma_K=c/K^2\ge c/A^2$ and
$\gamma_K L/\log L\to\infty$ uniformly. The upper level
bounds of §2 are independent of K. The lower level bound still
holds since $\gamma_K L-10\log L\to\infty$.
In the last two sieve errors replace K by A, which
grows at most like $L^{1/3}$ eventually. They are still
$O(P/L^2)$ with absolute implied constants.
Let $v=u+\gamma_K$. Retain the actual denominator:
$$\frac{S_Q}{P}\le
\frac{3\log2}{Lv}+O\left(\frac{\log L}{L^2v^2}
+\frac{1}{L^2v}+\frac{1}{L^2}\right).\tag{3}$$
This follows by the reciprocal identity
$(Lv-b)^{-1}-(Lv)^{-1}=b/[Lv(Lv-b)]$ with
$b=10\log L+\log2+3\le Lv/2$ uniformly; the Mertens numerator
error is $O(L^{-1})$. All implied constants in (3) are independent
of the moving K. In particular $S_Q/P\ll 1/(L\gamma_K)$.

For the support argument use the same $\lceil\log_2 L\rceil$
full dyads, so the total log incidence of $q>P/L$ is
$O(P\log L/(L\gamma_K))$. Thus their support count is
$O(P\log L/(L^2\gamma_K))$. The LCM log of the entire BadFamily
is consequently $O(KP\log L/(L\gamma_K))$.
The row-product log is $KP+O(KP/L)$ as before. Therefore
$$\frac{\log B}{P}=K+O\!\left(\frac{A^3\log L}{L}\right).\tag{4}$$

The small-moduli part and the higher-power tail in §4 do not
depend on K (after omitting $q\mid N$, whose repetition is zero).
In fact their upper bounds are $(1/2+O(\log L/L))P$ and
$O(P/L)$ respectively, by the effective estimates there.
For the middle integral the Mertens error is
$O(1/(L\gamma_K))$ and the lower-limit adjustment is
$O(\log L/L)$.

For the top partition sum the error in (3) *without* replacing
all denominators by their minimum. With $\Delta=\log2/L$,
$J=\lceil2\gamma_K/\Delta\rceil$, the decreasing-integrand
comparison gives
$$\sum_{j=1}^J\frac{\Delta}{(\gamma_K+j\Delta)^2}
\le\int_0^\infty\frac{dt}{(\gamma_K+t)^2}
=\frac1{\gamma_K},\qquad
\sum_{j=1}^J\frac{\Delta}{\gamma_K+j\Delta}
\le\log(1+J\Delta/\gamma_K)=O(1).$$
The three error sums are
$O(\log L/(L\gamma_K))$, $O(1/L)$ and $O(J/L^2)$.
The rounding of J costs $O(1/(L\gamma_K))$. Consequently
$$\frac{\log B}{P}\le U(K)+O\left(\frac{A^2\log L}{L}\right).\tag{5}$$
The two errors (4)–(5) vanish effectively under the growth condition,
so the exact margin of §6 excludes all $47\le K\le A(L)$
for sufficiently large P. In particular with the reconstructed
Th. 15.1 as the only preliminary height input this proves the same
cutoff without invoking W or its Part B. Even the broader conditional
range $47\le K\le(\log P)^{1/3-\eta}$ for fixed $0<\eta<1/3$
is handled. The analytic dependencies of the reciprocal phase
and the initial height estimate remain to be independently audited.

## First unsupported estimate / gaps

- The proof of Lemma S/Prop.16.3χ and the initial height estimate
  Th. 15.1 in the base repository are written and self-audited, not
  independently verified. The growing-height derivation inherits
  these dependencies but no longer needs the absent-prime bound or
  Theorem W. The compact-ceiling version can also use W.
  The displayed analytic thresholds and implied constants are not
  evaluated to a usable numerical P_0. Akbary–Hambrook removes
  the particular ineffective small-moduli BV input; it does not
  formalize the source's remaining analytic dependencies.
- The proof only excludes K≥47. At K=46 the certificate
  U(46)≈46.8684 exceeds K, so this particular majorant cannot
  deliver the next integer cutoff. It does not address the
  genuine Mur II band $5/3\le K<2$ or Lemma Ω, joint deficits,
  or deterministic exceptional-height exclusion in those bands.
- The Lean companion checks rational inequalities only. It does
  not encode the analytic estimates, the exponential-series
  comparison, or certify Goldbach. Local Lean was not installed
  in the execution environment; use the ordinary Lean CI.

## Quantitative gain (or quantified obstruction)

Previous issue #1 bound 49 now reduced to 47, due to small-modulus
strengthening c' and retained sieve denominator; additionally
the top-support and LCM error rates are explicit asymptotic orders,
and a published effective BV variant handles first-power mass.
Section 7 also makes the reduction independent of the intermediate
Theorem W (and hence of its reconstructed geometric absent-prime estimate).
This is a partial reduction conditional on the source proof audit.
No numerical prime search is interpreted as an analytic proof.

## Next action

Independently audit Lemma S and §§4–8 (especially the exact
majorant and constants), then seek a Type II estimate surpassing
the balanced-side 1/2 logarithmic length or a different
repetition accounting in order to improve the cutoff or
attack the actual Mur II range. Extract a quantitative threshold
only after all inputs have been audited. No paid API invocation.
