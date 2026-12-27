# Wall II / local exceptional shifts with a restricted prime summand

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, working from PR #138 head fe114862fbc3d8183916f997e852a2b7761a4f87.
- **Task ID:** issue #1 / Case I / neighbouring heights 3p+j.
- **Status:** proposed conditional proof, pending independent review. No priority claim, no Lean verification, no pointwise Goldbach or Lemma Ω conclusion.
- **Assumptions:** Dirichlet GRH including RH. Use [Pintz and Althöfer, arXiv:2610.15559v1](https://arxiv.org/pdf/2610.15559), Lemma 4 at theta=1/2 and elementary (4.15), (4.17), and [E. S. Lee, arXiv:2301.13457v2](https://arxiv.org/pdf/2301.13457), Corollary 1.1 for progression counts. We state the hypotheses explicitly regardless of the status of recent GRH announcements.
- **Dependencies:** the Case I envelope and scope correction in #138, and the neighbouring-heights observation for j=3,5,7. No input from the signed incidence estimates or the claimed solutions of Erdős #689.

## Statement

Fix 0 < delta < 1/2 and epsilon > 0. For every sufficiently large real X and every

    X^(1/2+delta) <= H <= X/4,

all but O_{delta,epsilon}(X^epsilon (H^(1/2) + X/H)) even n in [X,X+H] have at least c H/log² X representations

    n = i + r,    i,r odd primes,    b H < i <= H,
    b = log(4/3)/log(16) > 1/10,

where c > 0 is absolute. The exceptional set is common to every admissible rank P in [n/4,n/2], since i <= H <= n/4 and r >= 3n/4. This only uses multiplier one.

Set X=3p and H=floor(p^(2/3)). For **each** large odd prime p, at most O_epsilon(p^(1/3+epsilon)) odd j in [1,H] fail the representation bound for 3p+j. This includes prime j as a subfamily. For the next prime P after p we have P<=3p/2 eventually by the ordinary prime number theorem (also immediate from the assumed progression estimates), hence these are Case I witnesses. For any fixed 0<eta<1/3 almost all primes j <= p^(1/3+eta) work for every such p, with i still allowed up to H. Take epsilon < eta and use the prime number theorem. A fixed j such as 3 may remain exceptional.

At H=X/4 the dyadic exceptional count is O_epsilon(X^(1/2+epsilon)) by a bounded covering (e.g. four intervals of length X/4 starting at X+kX/4). In particular the same count holds for failures at 3p+3 as p varies over a dyadic block, by injectivity. The local assertion with H around X^(2/3) needs a different argument from applying this dyadic estimate.

## Proof or derivation

### 1. A minorant and a short second sum

Write e(t)=exp(2 pi i t), L=log X. For t>=0 put

    u=16^(-t),    w(t)=u(u-1/16)(3/4-u)=-u³+(13/16)u²-(3/64)u.

Then w(t)<=1_{b<t<=1}, and direct integration gives

    integral_0^infinity w(t) dt = (-1/3+13/32-3/64)/log 16 = 5/(192 log 16) = c0 > 0.

Define

    F(alpha)=sum_{i>=1} Lambda(i) w(i/H) e(i alpha),
    J=(X-2H,X+H],   G(alpha)=sum_{r in J} Lambda(r) e(r alpha).

F is a fixed combination of three exponential sums of Lemma 4 at Y=H/(k log 16), k=1,2,3. The interval J contains every needed large summand. Parseval gives ||G||_2² << H L² even with the trivial coefficient bound. This localization of G is essential for an exception count on a length-H interval.

Let rho=min(delta,epsilon,1/8)/16, sigma=rho/10, and

    T=floor(X^(-rho) min(H^(1/4), H/sqrt X)).

T grows by a fixed positive power of X, in particular T >> X^(4rho). Use disjoint arcs |beta| <= T/(qH) around reduced a/q modulo one for q<=T (since 2T²<H). Put

    W(beta)=integral_0^infinity w(t/H)e(beta t) dt,
    V(a/q+beta)=mu(q) W(beta)/phi(q) on the arcs, V=0 elsewhere.

We have |W(beta)| << H/(1+H|beta|) by the three elementary Laplace integrals. We claim

    ||F-V||_infty <<_sigma X^sigma (H^(3/4)+H/T).                (1)

On an arc apply Lemma 4 to each Y, using q<=T and |beta|<=T/(qH). Off the arcs take Dirichlet approximation separately for each Y with denominator cap floor(sqrt Y). Then q<=sqrt Y, |beta|<=2/(q sqrt Y) and q(1+Y|beta|) >> T since either q>T or qH|beta|>T. The rational main term is O_sigma(X^sigma H/T) by q/phi(q)<<_sigma X^sigma. This proves (1) with no estimate for a sharp short prime sum on minor arcs.

### 2. Sum the reduced numerators before estimating the long-variable error

For even n in [X,X+H], the nth coefficient of VG is

    sum_{q<=T} mu(q)/phi(q) integral_{|beta|<=T/(qH)}
        W(beta) e(-n beta) sum_{r in J} Lambda(r)c_q(r-n)e(r beta) d beta,

where c_q is the Ramanujan sum. Uniformly on subintervals K of J,

    sum_{r in K} Lambda(r)c_q(r-n)
      = |K| mu(q)c_q(n)/phi(q) + O_sigma(X^(1/2+sigma) q).       (2)

Indeed expand c_q(r-n)=sum_{d|q, d|r-n} d mu(q/d). For (n,d)=1, Lee's Corollary 1.1 gives |K|/phi(d)+O(sqrt X L²) for the progression sum, using endpoints comparable with X and d<=T. For d=1,2 use the reduced classes modulo 3 and remove powers of 2 or 3 as needed. For (n,d)>1 only powers of primes dividing d can contribute, giving O(L²). The total cost is O(sqrt X L² sum_{d|q}d). The main density equals the mean of c_q(a-n) over reduced residues a mod q, since the projection of these residues to units mod d is uniform. Orthogonality evaluates this mean as mu(q)c_q(n)/phi(q).

Partial summation in (2) costs a factor O(1+H|beta|) in the error and replaces |K| in its main term by U(beta)=integral_J e(t beta) dt. The factor cancels the decay denominator of W. Thus the total coefficient error is

    << X^(1/2+sigma) sum_{q<=T} q/phi(q) H T/(qH)
    <<_sigma X^(1/2+2sigma) T = o(H).                            (3)

Here we used sum_{q<=T}1/phi(q) <<_sigma X^sigma. In particular, estimating the numerators as unrelated errors would lose the saving needed near H=X^(2/3).

### 3. Main term, prime powers and Bessel

The resulting main expression is

    sum_{q<=T} mu(q)^2 c_q(n)/phi(q)^2
        integral_{|beta|<=T/(qH)} W(beta) U(beta) e(-n beta) d beta.

Since |U(beta)| << min(H,1/|beta|), extending each integral to the line costs O(qH/T). The elementary bounds in (4.15) of Pintz–Althöfer hold with cutoff T:

    sum_{q<=T} q |c_q(n)|/phi(q)^2 <<_sigma X^sigma,
    sum_{q>T} |c_q(n)|/phi(q)^2 <<_sigma X^sigma/T.

Indeed use |c_q(n)| <= (q,n)=sum_{d|q,d|n} phi(d), q/phi(q)<<_v q^v and split d at T in the second sum, taking v sufficiently small and using the divisor bound. This works for n<=2X. The full integral is O(H) and, by Fourier inversion, is exactly

    integral_0^(n-X+2H) w(t/H) dt >= c0 H.

This uses n<=X+H and n-X+2H>=2H, so the omitted tail is nonpositive. Both extensions cost O_sigma(H X^sigma/T)=o(H) in total. The series is the binary singular series, >=2C_2>0 for even n by (4.17), C_2 the twin-prime constant. Thus the coefficient of VG is at least C_2 c0 H eventually. It is real by symmetry of the model.

The coefficient of FG is at most the count in the statement times log²(2X), plus O(sqrt X L³) from proper prime powers in either coordinate, by the pointwise minorant. Here sqrt X L³=o(H). Choosing c sufficiently small, a failing even n must have |coefficient_n((F-V)G)| >> H. If E is the number of failures then Bessel and (1) yield

    E H² << ||F-V||_infty² ||G||_2²
         <<_sigma X^(2sigma) (H^(3/2)+H²/T²) H L².
    E <<_sigma X^(2sigma+2rho) L² (H^(1/2)+X/H).

The choices of rho and sigma absorb the logarithms into X^epsilon. This proves the stated conditional estimate.

## First unsupported estimate / gaps

The pointwise estimate for the coefficient of (F-V)G at n=3p+3 is missing. Bessel allows individual failures, even if the total number is small. Neither the singular series nor the estimate for neighbouring j forces the coefficient at j=3 to be small. The proof assumes Dirichlet GRH throughout the analytic estimates. The 7/12 unrestricted exceptional-set theorem alone does not supply the interval restriction on i.

## Quantitative gain (or quantified obstruction)

The elementary balance H^(1/2)=X/H occurs at H=X^(2/3). Compared with the logarithmic exceptional-set estimate in the Case I note of #138, this gives a conditional power bound in every such local interval while restricting the smaller prime to that scale. There is no unconditional upgrade claimed here.

The forum lead is [Althöfer's report](https://www.erdosproblems.com/forum/thread/AI%20Contributions#post-9363), which led to the smoothed approximation above. [Erdős #689, Tao and Sawhney](https://www.erdosproblems.com/forum/thread/689#post-1563) deals with freely assignable residue classes. In our prime-label sieve the forbidden class i = n mod q is prescribed. We cannot allocate it to dispose of exceptional labels. The proof instead sums these congruence contributions exactly in (2).

## Reproducible finite check

Python 3, no dependencies. The columns are p, H, number of odd shifts, minimum number of representations, number of shifts with zero representations and the count at j=3. This checks a finite sample, not the analytic inequality with unspecified constants.

```python
from math import isqrt
M = 3_200_000
s = bytearray([1]) * (M+1)
s[:2] = bytes(2)
for q in range(2, isqrt(M)+1):
    if s[q]:
        s[q*q::q] = bytes((M-q*q)//q+1)
for p in (1009, 10007, 100003, 1000003):
    assert s[p]
    H = round(p**(2/3))
    while H**3 > p*p:
        H -= 1
    while (H+1)**3 <= p*p:
        H += 1
    assert 3*p+H <= M
    # i > bH iff 16**i * 3**H > 4**H
    labels = [i for i in range(3, H+1, 2) if s[i] and 16**i*3**H > 4**H]
    R = [sum(s[3*p+j-i] for i in labels) for j in range(1, H+1, 2)]
    print(p, H, len(R), min(R), R.count(0), R[1])
```

    1009     100   50   1  0   8
    10007    464   232  5  0  15
    100003  2154  1077 21  0  57
    1000003 10000 5000 70  0 180

## Next action

Independently audit the minorant, (2) and the local Parseval step. A pointwise advance would need a mechanism that prevents a large negative Fourier coefficient at the prescribed shift. A further reduction of the exceptional count alone will not do this unless it falls below one.
