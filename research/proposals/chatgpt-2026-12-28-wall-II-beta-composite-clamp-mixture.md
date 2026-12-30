# Wall II: the entire beta-kernel composite moment vanishes in the narrow-kernel limit

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; research source 55e501f90b6ff0dbae7168cf23d44e42ee69e56f.
- **Task ID:** issue #1 / Wall II / primo-radius and N=3p+3; attack the actual signed odd-composite moment in the double-flat beta-kernel criterion.
- **Status:** proposed unconditional paper upper bound for the actual absolute composite score, pending independent audit (in particular the inherited first-difference Fourier estimate). No pointwise bound for signed divisor prefixes, no effective starting height, no Lean verification. Goldbach remains open.
- **Assumptions:** classical PNT with de la Vallee Poussin error, classical Mertens sums/products, Plancherel, and Selberg upper-bound sieve with weights and remainder as in [Gyujin Oh, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf), rechecked below at the additional small rough-divisor scales. For the closing implication only: [Sedunova, Theorem 1.1](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3) (classical maximal BV), and the other inputs explicitly stated in BK. No RH, EH, independence of primes or reference asymptotic for composite scores.
- **Dependencies and attribution:** [First difference and first prime](chatgpt-2026-12-27-wall-II-first-difference-and-first-prime.md) (FD), especially its selection and weighted Fourier norm (8) in §2, adapting Wakid's papers as cited there. [Double-flat beta kernels](chatgpt-2026-12-28-wall-II-double-flat-beta-kernels.md) (BK), (1)–(4). [Compact balanced tail](chatgpt-2026-12-28-wall-II-compact-balanced-tail.md) (CT) and [central localization](chatgpt-2026-12-28-wall-II-central-divisor-localization.md) (CL) isolate a finite-degree arithmetic core. The new argument replaces that core by an integrated first-difference norm; it is not a refinement of the previously refuted absolute rough-cell strip majorant at scale M/L. The [certificate](../scripts/chatgpt_beta_clamp.py) checks the identities on exact rational profiles and independent numerical quadrature on integer rows.

## Statement

Retain N even, L=log N, ell=log L, fixed w nonnegative nonzero C^1 supported compactly in (.21,.24), c=integral w, i prime, a_i=w(i/N) log i, n=N-i, M=c N S(N), S the Goldbach singular series in FD/BK. Let b>=2 be an integer, and take the beta kernel of BK with a=1, m=b-1:

    H_b(s)=(1-s^2)^b,    J_b(s)=integral_0^s H_b(t) dt,    f_b(s)=s-J_b(s).

For squarefree n define

    Score_b(n)=(L/2) sum_{d|n} mu(d) f_b(log(n/d^2)/L),
    C_b^abs(N)=sum_{i: n squarefree, omega(n) odd>=3} a_i |Score_b(n)|.

Define alpha=3/2-sqrt(2)>0. Then, with constants independent of the integer b, for all sufficiently large even N,

    C_b^abs(N)/M <<_w (b+1)^(-alpha/2) + L^(-alpha).                (1)

In particular

    lim_{b->infinity} limsup_{N even->infinity} C_b^abs(N)/M=0,      (2)

with certified exponent alpha/2=.0428932188... . This controls ALL actual odd-composite rows, including every balanced and resonant core; no fixed-factor-count truncation or assumed sign is required. It is a bound on the absolute total of the individual full-row scores, not just cancellation between different rows. The constant in (1) is not evaluated numerically; (1) does NOT certify the required budget for the specific prior choice b=768.

Consequently, for every fixed R>=3 and 0<epsilon<1, one may choose a fixed b sufficiently large, depending on w,R,epsilon, so that for all sufficiently large N with first missing prime r<=R, the BK criterion needs only its remaining low-prefix hypothesis:

    D_* <= 8 log 2 (1-epsilon) beta_r M/L^2.                       (3)

Indeed its additional actual signed composite estimate (4) is then automatic. This is a removal of the composite-moment subproblem in BK at bounded r, NOT a new Goldbach theorem: FD already supplies a related bounded-r criterion, and (3) is unproved. BK's transfer is for FIXED b and cannot be fed a b growing with N without new uniform estimates, even though (1) itself is uniform.

## Proof or derivation

### 1. A beta kernel is exactly a mixture of truncated linear scores

For n>1 put

    F_Y(n)=sum_{d|n} mu(d) log^+(Y/d),
    Y_v^-=sqrt(n) exp(-vL/2),  Y_v^+=sqrt(n) exp(vL/2),
    g_b(v)=2b v (1-v^2)^(b-1), 0<=v<=1.

The last is a probability density and E_{g_b} v^2=1/(b+1) by substituting t=v^2. For |s|<=1,

    J_b(s)=integral_0^1 g_b(v) clamp(s,-v,v) dv,

since the derivative of the right side is integral_{|s|}^1 g_b(v)dv=H_b(s), and both vanish at zero. Also clamp(s,-v,v)=(s+v)_+-(s-v)_+-v. As sum_{d|n} mu(d)=0,

    (L/2) sum_{d|n} mu(d) J_b(log(n/d^2)/L)
       = integral_0^1 g_b(v) (F_{Y_v^+}(n)-F_{Y_v^-}(n)) dv.        (4)

All arguments lie in [-1,1] because n<N. For squarefree n the reciprocal identity, using (t)_+=t+(-t)_+, is

    F_Y(n)=Lambda(n)+mu(n) F_{n/Y}(n).                              (5)

On a squarefree odd-composite row Lambda(n)=0 and mu(n)=-1. Thus F_{sqrt(n)}=0, F_{Y_v^+}=-F_{Y_v^-}, and the linear part of the full divisor sum in Score_b is Lambda(n)=0. Equations (4) and (5) give exactly

    Score_b(n)=2 integral_0^1 g_b(v) F_{Y_v^-}(n) dv.               (6)

It is important that v appears inside a full truncated divisor sum; replacing the summands by their absolute values before the first difference loses the gain. The integrand need not be positive for all profiles.

### 2. Two estimates on moving cutoffs

We establish the following estimates, independent of b, for squarefree n on the source rows:

    sum_i a_i |F_{sqrt(n)}(n)-F_{sqrt(n) exp(-h)}(n)|
         <<_w M ((h+1)/L)^alpha,     0<=h<=.001 L,                (7)
    integral_0^1 sum_i a_i |F_{sqrt(n) exp(-vL/2)}(n)| dv
         <<_w M.                                                 (8)

The first is the FD first-difference proof with both endpoints moving together. The second, needed for the beta density's tail, is an extension to the whole cutoff range; it is NOT justified by applying FD (5) outside its stated range. We give the extra estimates explicitly.

Use FD's selection at scales s_j=10^6 2^j, Z=L/s_j, z=exp(Z), y=exp(Z/2), kappa=10^(-4), stopping at the first s_J>=10^8 ell. Discard rows with product of primes <=z_J greater than N^kappa; for these, Rankin with exponent 1/Z_J bounds their number by

    N exp(-kappa s_J) product_{q<=z_J}(1+q^(-1+1/Z_J))
      << N L^(-9999).

Here the product is O(Z_J) by Mertens and partial summation. The weighted cost in (7) or (8) is O_w(N L^(-100)), from |F_Y|<<L tau(n) for these cutoffs and sum_{n<=N} tau(n)^2<<N L^3. On non-discarded squarefree rows FD gives n=a d', a<=N^.000101, all q|a at most z, P^-(d')>y, (a,d')=1; and a>N^kappa if j>0. The prime crossing selecting j>0 must be above z_J and at most y_0, hence lies in one of the intervals (y_j,z_j], and all primes <=y_j are in a. Every i,n is coprime to N since 4<N/i<5.

With

    G_a(x)=sum_{e|a} mu(e)(x-log e)_+,
    x_u=L/2-log u, delta(n)=log(n/N)/2,   |delta(n)|<1,

the sum at cutoff sqrt(n) exp(-h) is sum_{u|d'} mu(u) G_a(x_u+delta(n)-h). For omega(a)>=2 the function is compactly supported on [0,log a] by affine cancellation. Then any nonzero term has u<=sqrt(N) exp(1), as h>=0. For fixed a,u write n=a u m'. Its necessary local conditions on m' are that m' is y-rough and N-au m' is prime. With X=N/(au)>=N^.49 for large N, a one-variable Selberg sieve gives

    #m' << X S(N) b0(a)/Z^2,   b0(a)=product_{q|a,q>2} q/(q-2).   (9)

In fact, at q|N there is one forbidden class, at q|a no class is needed for this upper bound, and elsewhere there are two, since u is y-rough for q<=y. The full density product is O(S(N)b0(a)/Z^2) by Mertens. As in FD, take the sieve to primes <=y with weights supported on divisors <=y^8: the expected log divisor in the unrestricted denominator product is <=2 log y+O(1), so Markov retains a positive fraction below y^8. The usual weights are bounded by 3^omega(d) on the squarefree support, because each nonzero local forbidden density is <=2/q (at 2 it is 1/2); the total rounding error is y^(16+o(1))=N^(.000008+o(1)) or smaller. This is negligible compared with the main scale X/Z^2. The same bound applies with u=1.

The new rough-divisor counting detail is the following: for any log interval of length one containing a y-rough u>1,

    sum_{u y-rough in that interval} 1/u << 1/Z.                   (10)

This holds even for u of size near y, unlike a direct sieve with weights of level y^8. To see it, its lower integer scale is X_0>=y/e since any such u exceeds y. Use only primes <=exp(Z/128) in a one-residue Selberg sieve, with support <=exp(Z/16). The denominator retains a positive fraction of its product by the same Markov bound (now expected log divisor <=Z/128+O(1)); Mertens supplies reciprocal product O(1/Z). The total remainder is exp(Z/8+o(Z))=o(X_0/Z). This proves (10), uniformly over all such intervals. For u=1 it does NOT hold; that term is treated separately.

For a>=2 with omega(a)>=2 put ||g||_* = ||g||_1+||g'||_1. Unit log intervals, (10), and the elementary bound of the supremum on an interval by the integral of |g|+|g'| on a fixed enlargement give uniformly for every real shift t,

    sum_{u>1 y-rough} sup_{|delta|<=1}|g(x_u+t+delta)|/u
             << ||g||_*/Z.                                      (11)

This applies both to g=G_a and to g=Delta_h G_a, where Delta_h g(x)=g(x)-g(x-h). The log intervals have bounded overlap after enlargement. For a compactly supported g the sum is finite; for the actual sieve only u<=sqrt(N) exp(1) need be counted.

For completeness, the precise weighted Fourier input reused from FD is, with d_a=b0(a) a^(10^5/Z)/a and gamma=sqrt(2),

    sum_{a squarefree, omega(a)>=2, a<=N^.000101, P^+(a)<=z}
          d_a ||G_a||_* << sqrt(L) Z^(3/2),
    sum_a d_a ||Delta_h G_a||_*
          << sqrt(L) Z^(3/2) min(1,((h+1)/Z)^alpha), h>=0.        (12)

The same estimates are obtained by FD (8) with the following minor extension for h<1. Both functions have support of total length O(L), so convert L1 norms to L2 with sqrt(L), then decompose in frequency. The multiplier of G_a is -xi^(-2) prod_{q|a}(1-exp(-i xi log q)). For the difference multiply by 1-exp(-i h xi), bounded by min(2,h|xi|). In a dyadic band |xi|~1/T, 1<=T<=Z, use Cauchy–Schwarz with multiplicative weights Y_q=T/log q for log q<=T and 1/sqrt(2) otherwise. The two Euler products in FD's Cauchy estimate are O((Z/T)^gamma): below exp(T) local contributions sum O(1); above it use Mertens and the bounded integral of cos(xi v)/v from T to Z by integration by parts. The reciprocal-prime cosine sum differs from its integral by O(1) using the PNT at bounded frequencies. The perturbation replacing 1/q by d_q has total mass O(1) with the fixed 10^5 constant (partial summation in log q/Z). The band cost before sqrt(L) is O(Z^gamma T^alpha), with an extra 1/T for differentiation. For the difference multiply the band cost by min(2,h/T); taking h+1 covers h<1 as well. In the low band |xi|<=1/Z use Y_q=Z/log q, retaining at least two distinct primes: the first product is O(1) and the product with the squared multipliers is O((|xi|Z)^4). The low-band contribution is O(Z^1.5) before taking the first difference or O(Z^.5) after a derivative. For |xi|>1 use Y_q=1/sqrt(2), and split prime cosine sums at log q=(1+log(2+|xi|))^3; the PNT then gives a bounded remainder on the upper part, with loss only polynomial in log(2+|xi|) from the lower part. This is integrable against the squared xi^(-2) and derivative multipliers. Summing geometric middle bands gives (12), including h>Z via the unrestricted bound. This argument uses no claim of cancellation in the free variable m'.

Now for (7), h<=.001 L. If omega(a)>=2 the u=1 term vanishes, since both x_1+delta and x_1+delta-h exceed log a for large N. Use (9), (11) for the difference and (12). After multiplying by the source log weight L, the normalized cost at scale j>0 is at most

    const L Z^(-3) sqrt(L) Z^(3/2) exp(-10 s_j)
                     * min(1,((h+1)/Z)^alpha).

Here exp(-10s_j) is from a>N^kappa and the Rankin factor a^(10^5/Z) in d_a. At scale zero omit it (s_0 is a fixed constant). Since L/Z=s_j and min(1,((h+1)/Z)^alpha)<=s_j^alpha ((h+1)/L)^alpha, summing the scales proves (7) for omega(a)>=2.

For (8), at u>1 use (9), (11) with g=G_a and (12), uniformly for h=vL/2 with 0<=v<=1; the cost is O(s_j^1.5 exp(-10s_j)) at j>0, with the same convention at scale zero. At u=1 use instead a per-row change of variable, valid despite the moving endpoint:

    integral_0^1 |G_a(L/2+delta(n)-vL/2)| dv
         <= (2/L) ||G_a||_1.

The source weight cancels the 1/L factor, and the number of n with given a is controlled by (9) at u=1. Thus the scale cost is at most const Z^(-2) sqrt(L) Z^(3/2) exp(-10s_j)=const sqrt(s_j) exp(-10s_j), a summable bound. This integral argument is the key additional treatment of the small-cutoff endpoint. Bounding individual u=1 by (10) would be false.

For a=1 or a prime, only j=0 is possible, since z_j<=N^.000001 while at j>0 a>N^.0001. The other part has omega(d')<=2s_0, so the number of divisors u is bounded by a fixed constant. The elementary bound for G_1 on the contributing range is O(L); for G_q it is log q (a clipped line). For differences their bounds are h+1 and min(h+1,log q), respectively; the endpoint shift is common to both terms. Count rows via (9) with u=1. In (8) the resulting sum is bounded by const (L/Z^2)(L+sum_{q<=z} b0(q) log(q)/q)=O(1), since Z=L/s_0. For (7) the corresponding expression has L in the parentheses replaced by h+1, and log q by min(h+1,log q). Mertens bounds that prime sum by O((h+1)(1+log^+(Z/(h+1)))) for h+1>=1. Since 0<alpha<1 and s_0 is fixed, this is O(((h+1)/L)^alpha) after multiplication by L/Z^2. This completes both (7) and (8).

### 3. Integrate the moment without discarding the beta tail

Set v_0=1/500, so h=vL/2<=.001L for v<=v_0. On the odd-composite rows F_{sqrt(n)}=0. Apply (7) in (6) over v<=v_0, and (8) over v>v_0. All sums and integrals of absolute magnitudes are nonnegative, so Fubini is immediate. This gives

    C_b^abs(N)/M
      <<_w integral_0^{v_0} g_b(v)(v+1/L)^alpha dv
             + sup_{v>=v_0} g_b(v)
      <<_w (b+1)^(-alpha/2)+L^(-alpha)+2b(1-v_0^2)^(b-1).          (13)

For the first term use (v+1/L)^alpha<=v^alpha+L^-alpha and Jensen for the concave power alpha/2, so E_g[v^alpha]<=(E_g[v^2])^(alpha/2). The supremum is bounded as shown, by v<=1. The exponential tail is O((b+1)^(-alpha/2)) with an absolute (potentially large) constant, uniformly in all b>=2. This proves (1). Selection, (7), (8) and their constants do not depend on b; no bounds on high derivatives of f_b are needed in this moment estimate.

### 4. Consequence and precise quantifier order

By (1), choose b large but then FIX it so limsup C_b^abs/M < epsilon/(8R). For sufficiently large even N this gives C_b^abs/M < epsilon/(4R). BK (3) requires on a hypothetical empty window with (3) that its signed C_f/M is at least epsilon beta_r-o(beta_r). Since beta_r>=1/r>=1/R, this is incompatible with C_f<=C_b^abs. Choose b also large enough that the BK reference h is small; the direct absolute bound is already smaller than the reference-plus-tolerance target (4). In particular, at r=5 and epsilon=1/2 the actual moment upper target in BK can be established at some sufficiently large fixed degree without knowing its detailed balanced correlations. We do not give a numerical b or N threshold for that statement.

The finite-degree arithmetic tail estimates CT and CL are not invalidated: those address explicit b and numerical budgets. The present result is nonnumerical in its implied constants, but controls the entire composite moment as b increases. It does not improve the previously available FD bounded-r sufficient threshold. It is essential not to confuse the implication with a proof of (3).

## First unsupported estimate / gaps

For bounded r the first remaining arithmetic target on this beta lane is the actual signed low-prefix bound (3) at a prescribed N. The current fixed-cutoff strip lane's unresolved pointwise bias at scale M beta_r for unbounded r is also unaffected: (1) with a growing b would need an independently uniform, effectively quantified version of BK's BV transfer, and L^-alpha by itself is much larger than L^-1. No such improvement or bound on D_* is supplied. The FD analytic norm and BK's prior transfer have not been independently formalized; all conclusions are proposed paper deductions. No effective numerical estimate for C_w in (1) or corresponding b and N_0 is available.

## Quantitative gain (or quantified obstruction)

An earlier obstacle was to control the actual odd-composite beta moment over balanced, resonant and high-factor-count rows. The identity (6) changes that problem into an average of moving cutoff first differences. The additional integrated estimate (8) treats the tail at very small cutoffs, including the formerly missing u=1 case, rather than pretending the FD estimate holds for all h. The result gives a rate O(b^(-.0428932)) (plus L^(-.0857864)), uniform in the degree for the moment, and makes the auxiliary actual-moment inequality automatic for a suitably chosen fixed degree and bounded first missing prime. A crude required-degree expression in terms of an unknown valid constant C_w is b+1>(8 R C_w/epsilon)^(2/alpha); C_w must include the exponential-tail constant. This is not an effective numerical certificate. The first signed-prefix obstruction has not been removed.

The certificate checks 300 exact rational odd-composite log profiles and the clamp/reciprocal identity, including profiles of both score signs. On integer rows at toy prime labels p (N=3p+3), 225 squarefree odd-composite rows were examined, with independent numerical quadrature at the first 120 for b=2,8,32,128,512. Maximum normalized discrepancy 4.43e-15. Pooled unnormalized sample absolute masses were approximately 6695.82, 5899.10, 3459.15, 1797.65, 908.94; these are illustrations, not a proof of monotonicity, rate or an effective threshold. Lean/lake were unavailable locally.

## Next action

Prioritize D_* at a single height, now without simultaneously needing a bounded-r composite correlation bound at some sufficiently large fixed beta degree. For a uniform-in-r result, seek a signed improvement beyond L^-alpha (or a quantitatively different scalar cap) and a uniform transfer for the degree. Do not reuse pointwise positivity of all odd-composite profiles: the exact tests have both signs.

## Cycle audit

Main and PR #3 remain unchanged; issue #1 had 87 comments (latest 2026-12-23). PR #138 source build 52323606336 passed, which does not verify this paper result. The latest accessible bounded API report, run 52242977483, remains failed after its 900-second timeout with zero artifacts. Prior conservative guard estimate USD 2.380952, actual billed use unknown. No evidence of a rejected key, no paid call or rerun, no main modification or merge.
