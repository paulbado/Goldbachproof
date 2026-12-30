# Wall II. Reciprocal cutoffs and a uniform first-prime deficit

- **Author (lane)** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date** 2026-12-28 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Research source 4f7ebcfbd96e838423921d8528307d7194d7f80a. [Finite checks](../scripts/chatgpt_reciprocal_cutoff.py) e39f5dbb132524f33d1bb2764fe5f25fa0528d56.
- **Task ID** issue #1, primo-radius, pointwise signed deficits for 3p+3.
- **Status** Proposed unconditional derivation for review. The pointwise upper bound needed for closure is open. No effective starting height, Lean verification or claim of priority.
- **Assumptions** [A. Sedunova, Theorem 1.1, p. 636](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3), maximal Bombieri–Vinogradov (BV) in its classical ineffective form. Classical prime number theorem with de la Vallée Poussin error for the Möbius summatory function, and classical Mertens estimates (e.g. [Garcia–Lee §1](https://arxiv.org/pdf/2007.10313)). No QRH, EH or scalar correlation assumption.
- **Dependencies** [First difference §§1,3](chatgpt-2026-12-27-wall-II-first-difference-and-first-prime.md) for the dyadic statistic and scalar convolution method. [Local maximal blocks](chatgpt-2026-12-28-wall-II-local-maximal-signed-blocks.md) for comparison with Z. The proof below does not require either local moments or averaging over N. Compare [single height §1](chatgpt-2026-12-28-wall-II-single-height-residue-excess.md) where the large divisor itself bears the Möbius sign.

## Statement

Let N be any sufficiently large even integer, L=log N, ell=log L. Fix nonnegative nonzero C^1 w compactly supported in (0.21,0.24), c=integral w. All i sums use primes with nonzero weight. Set

    a_i = w(i/N) log i,   n=N-i,   G=sum_{n prime} a_i log n,
    S = product_{q|N} q/(q-1) product_{q not dividing N} (1-1/(q-1)^2),
    M = c N S,    r = least prime not dividing N.
    A_d = sum_{d|n} a_i mu(n),    A°_d = A_d - A_1/phi(d),
    x_d = 1_{(d,N)=1} mu(d) A°_d,
    T(K) = sum_{d<=K} x_d log(K/d),     rho = 1 - A_1/(cN).

Here q denotes a prime. In particular x_1=0. For any fixed F>0 there exists a sufficiently large fixed B=B(F) such that uniformly for real sqrt(N) L^B <= K <= N^(3/4),

    G/M = rho - T(K)/M + O_{w,F}(L^(-F)).                                  (1)

Thus the full signed prefix satisfies, with B chosen for the requested saving,

    sup_{sqrt(N) L^B <= v <= N^(2/3)} |sum_{d<=v} x_d| <<_{w,F} N L^(-F).    (2)

The cancellation concerns the sum from 1. No absolute values are placed inside. Neither (1) nor (2) bounds T(K) to the left of this range.

Take B for F=5 in (1), increasing it if necessary. Let K+ be the least power of two >=sqrt(N) L^B and K- the greatest power of two <=sqrt(N) L^(-B). For powers of two b from 1 through K+/2 put

    D_b = max_{b<=u<=2b} sum_{b<d<=u} x_d,     D = max_b D_b,
    D_low = max_{b<K-} D_b,    D_strip = max_{K-<=b<K+} D_b,
    beta_r = 1 - (1-1/r) product_{q not dividing Nr} (1-1/(q(q-1))).

In this note b is the left endpoint, not its logarithm. Uniformly along any sequence of empty windows (G=0),

    D >= (8 log 2 - o(1)) beta_r M/L^2,     beta_r >= 1/r.                   (3)

There is **no growth restriction on r**. The old first-difference bound with the cutoff below the square root required r=o((L/ell)^(3/2-sqrt(2))) for the 1/r conclusion. Here D runs slightly farther. We quantify the additional range. For fixed 0<eta<8 log 2, if G=0 and

    D_low <= (8 log 2 - eta) beta_r M/L^2,

then necessarily

    D_strip >= (eta/(16 B^2) - o(1)) beta_r M/ell^2.                        (4)

A small old-range maximum can therefore be compensated only by much larger signed prefixes in the added band. The log-power width is asymptotic and B is not optimized.

For a separate test put Z=max_{1<=v<=K+} |sum_{d<=v} x_d|. For **any** squarefree d<=L^(1/2) coprime to N, an empty window forces

    (log K+ + 2 phi(d) S) Z/M >= 1 - phi(d)/d - O_w(L^(-5)).               (5)

In particular when S stays bounded, G=0 forces Z >= (2-o(1)) M/L. The second test uses absolute global prefixes. It does not replace beta_r by 1 for the positive dyadic statistic.

## Proof or derivation

### 1. Move only the ordinary divisor cutoff

Let F_y(n)=sum_{m|n,m<=y} mu(m) log(y/m). On squarefree n>1,

    1_{n prime} log n = F_{n/K}(n) - mu(n) F_K(n).

Indeed the sum of mu(m) log(n/(Km)) over all divisors equals Lambda(n). In its part m>n/K write m=n/d and use mu(n/d)=mu(n)mu(d). Equalities at the boundary have zero weight. Consequently for every n>1 the exact identity is

    1_{n prime} log n = mu(n)^2 F_{n/K}(n) - mu(n) F_K(n).                 (6)

Dropping the squarefree factor would fail already for n=9, K=4, with an extra log(9/4). All n here are coprime to N since i is prime and 4<N/i<5. The second term summed against a_i is exactly T(K)+A_1 C_N(K), where

    C_m(y) = sum_{d<=y,(d,m)=1} mu(d) log(y/d)/phi(d).

The ordinary term has its variable endpoint on the BV side. We show that

    sum_i a_i mu(n)^2 F_{n/K}(n) = M + O_{F,w}(N L^(-F)).                  (7)

### 2. Sieve out squares before applying BV

Write mu(n)^2=sum_{h^2|n} mu(h) and truncate at H=L^J with J>2F+24. On the discarded support, n is divisible by some h^2 with h>H. There are O(N/H) such n. The absolute cost is at most

    O_w(L^2 sum_{discarded n} tau(n)^2)
       <<_w N L^(2+15/2) H^(-1/2),

by Cauchy–Schwarz and sum_{n<=N} tau(n)^4 << N L^15. The latter follows by tau^4<=tau_16 on prime powers and summing the 16-fold divisor function. This suffices for (7).

For h<=H with (h,N)=1 and d<=N/K coprime to N we need one reduced class i=N mod m, m=lcm(h^2,d), weighted by

    w(i/N) log^+((N-i)/(Kd)).

On the support its supremum and total variation are O_w(L), uniformly in d,K. For fixed h and squarefree d a given m occurs at most 2^omega(h)<=H times since d outside the primes of h is forced. All moduli are <=H^2 sqrt(N) L^(-B). Thus maximal BV and partial summation allow the replacement of the prime sum by the real integral divided by phi(m), at total error O_{F,w}(N L^(-F)). Explicitly request BV saving F+2J+5 and take B larger than 2J plus its required level loss and larger than 2J+F+8. Replacing von Mangoldt by prime logs before summing costs at most O_w(H (N/K) sqrt(N) L^3), also sufficient. There is no sum over K of the maximal error.

### 3. The square correction has zero main term

For squarefree h coprime to N, separate d=ab with a|h and (b,h)=1. The inner arithmetic sum at y=(N-t)/K, t in the support of w(t/N), is exactly

    sum_{d<=y,(d,N)=1} mu(d) log(y/d)/phi(lcm(h^2,d))
       = (1/phi(h^2)) sum_{a|h} mu(a) C_{Nh}(y/a).                        (8)

Uniformly for even m<=N L^J and N^(1/5)<=u<=N, one has for every fixed P>0

    C_m(u) = S(m) + O_{P,J}(L^(-P)),

where S(m) denotes the same singular series with m replacing N. Here y/a is in this range for large N. To verify uniformity write the coefficient series as H_m(s)/zeta(1+s). Its H factors at q|m are (1-q^(-1-s))^(-1), and elsewhere

    (1-q^(-s)/(q-1))/(1-q^(-1-s)).

For the coefficients h_j of H_m the absolute moment sum |h_j| j^(1/ell) is at most ell^O(1). Away from m the local correction is O(q^(-2+1/ell)). At primes dividing m split at L, using q^(1/ell)<=e below L and O_J(L/ell) primes with q^(-1+1/ell)<=e/L above L. Convolve with mu(k)/k. The tail j>sqrt(u) is negligible even paying O(L^2) for the inner sum. Otherwise use sum_{k<=x} mu(k) log(x/k)/k = 1+O_P((log x)^(-P)) at x=u/j, by partial summation of the classical Möbius PNT and the simple zero of 1/zeta(1+s) at 0. The constant is H_m(0)=S(m).

Hence the main part of (8) vanishes for every h>1 by sum_{a|h} mu(a)=0. For h=1 it is S(N). Taking P>F+2J+5 absorbs the entire finite expansion. Integrating proves (7). The same scalar estimate for C_N(K) in §1 and A_1=O_w(N) now give (1), since S is bounded below by a positive constant.

### 4. Why the global prefix cancels above the root

For h=L^(-F-4) compare (1) at v and v exp(h), using saving 2F+10 there. In unnormalized units the difference of the two T values is O_w,F(N L^(-2F-10)) by (6)–(8). It also equals

    h sum_{d<=v} x_d + O(h sum_{v<d<=v exp(h)} |x_d|).

The last sum inside the O is O_w(N L (h+1/v)) since |A_d|<=O_w(L N/d) and d/phi(d)<<ell in this range. Division by h proves (2). Both arguments lie in the range of (1) for large N. This proof makes no assertion for arbitrary subsets of a dyad.

### 5. The scalar cost and the two ranges

The PNT gives r<=2L eventually, since otherwise the product of the primes <=2L divides N. Also S<<ell by Mertens, bounding the contribution of primes above L as in §3. Let b0 be the power of two just below r. There is no eligible d in (b0,r), so

    D_low >= D_b0 >= A_1/(r-1) - A_r.

The sharp elementary squarefree cap needed here is

    A_r <= (cN/r) product_{q not dividing Nr} (1-1/phi(q^2)) + O_w(N L^(-8)). (9)

Indeed replace mu(n) by mu(n)^2 on r|n. Require r|n but r^2 not dividing n and expand the remaining squarefree indicator with h coprime to Nr. Truncate at L^60 as in §2. For each h the difference of the two progression densities at rh^2 and r^2 h^2 is 1/(r phi(h^2)). All these moduli are polylogarithmic and the errors sum with arbitrary log savings by BV. The density tail costs O(ell/L^60) or smaller by h^2/phi(h^2)<<log log(3h) and summation. This gives (9). Consequently

    rho >= beta_r - (r-1) D_low/(cN) - O_w(L^(-7)).

Partial summation on each dyad, with the nonnegative decreasing weight log(K+/d), gives

    T(K+) <= sum_{b<K+} D_b log(K+/b).

The full coefficient sum over b=1,2,4,...,K+/2 is J0(J0+1) log(2)/2 where J0=log(K+)/log 2. The strip has the same formula with J1=log(K+/K-)/log 2. Thus for some constants depending on B the following lower bound holds:

    G/M >= beta_r - (L^2/(8 log 2) + O_B(L ell)) D_low/M
                  - (2 B^2 ell^2/log 2 + O_B(ell)) D_strip/M - O_w(L^(-5)). (10)

We used the full coefficient sum as an upper bound for the lower range, absorbing (r-1) S=O(L ell). All errors independent of D are o(beta_r) even if r grows as fast as 2L. Using D throughout yields (3). Under the low-range hypothesis in (4), the remaining normalized deficit is at least (eta/(8 log 2)-o(1)) beta_r. Division by the strip coefficient gives exactly (4).

### 6. An absolute-prefix alternative

For squarefree d<=sqrt(L) coprime to N, |A°_d|<=2Z by taking adjacent global prefixes. On d|n, a squarefree n must avoid q^2|n for every q|d. Expanding just those exclusions gives

    A_d <= cN sum_{a|d} mu(a)/phi(ad) + O_w(N L^(-8))
         = cN/d + O_w(N L^(-8)).

Here ad<=L and the local factor is 1/phi(q)-1/phi(q^2)=1/q. Therefore rho >= 1-phi(d)/d-2 phi(d) Z/(cN)-O_w(L^(-7)). The integral of the global prefix against dv/v gives |T(K+)|<=Z log K+, proving (5).

Take d the product of all primes q<=ell/3 not dividing N. It is <=sqrt(L) eventually by the PNT, and

    phi(d)/d <= product_{q<=ell/3} (1-1/q) times N/phi(N) << S/log ell.

The last comparison follows directly from the convergent second product in S. Hence whenever S=o(log ell), including bounded S, the right side of (5) is 1-o(1) and 2 phi(d) S=o(L). This proves the stated Z condition. If N contains every small prime used here, the product is empty and (5) can give no information. Equation (3) still applies.

## Quantitative gain (or quantified obstruction)

For N=3p+3 with p an odd prime all congruence classes of p are covered by (3), including primorially divisible N. If 5 and 7 are both absent from N, beta_5>=1-(4/5)(41/42)=23/105. The forced coefficient of M/L^2 is then at least 184 log(2)/105-o(1), up from 8 log(2)/5-o(1) at the old cutoff. The changed cutoff matters. Equation (4) separates its cost. When (5) has a near-unit right side, the global prefix must reach order M/L somewhere even though (2) suppresses every prefix sufficiently far above the root.

For sufficiently large p a prime pair in this window has i<p and n>2p, hence n exceeds the next prime after p by Bertrand. An empty window alone would not refute the broader representation problem.

## First unsupported estimate / gaps

We do not have a simultaneous upper bound contradicting (3) or (4) for an isolated N. For example one sufficient pair of estimates is the low-range upper bound in (4) together with D_strip <= eta beta_r M/(32 B^2 ell^2). The cancellation in (2) starts too late to supply the latter. BV is used on the ordinary, shorter side of (6) only. Its ineffectivity and the asymptotic constants prevent a numerical starting height.

## Finite checks

Run python3 research/scripts/chatgpt_reciprocal_cutoff.py with SymPy. The script checks (6) at five cutoffs for every n=2,...,10000. It then checks the summed identity, centering, first-prime inequality before applying BV, global-prefix bound and dyadic inequalities on all prime labels 5<=p<=5000 and four additional labels. Toy endpoints use K twice the first power of two strictly above sqrt(N), with cut K/4. Columns after p,N,r,K are G, D_low, D_strip, Z. The weights are 30t^2(1-t)^2 on 0<t=(100i/N-21)/3<1. All 671 labels passed within the stated floating tolerances. Fifteen had empty narrow windows. These diagnostics do not test an asymptotic error constant.

```
identity checks 49995
233 702 5 64 0.0 1.37016 1.16187 7.00335
1049 3150 11 128 419.44605 13.13312 0.0 31.2823
11549 34650 13 512 5284.79469 23.38228 0.0 574.25773
100003 300012 5 2048 24399.83185 175.55821 160.51505 1092.21023
1000003 3000012 5 4096 246614.79608 1200.88047 241.15646 4642.35539
2000003 6000012 5 8192 474392.23049 1338.30197 843.5904 6043.18478
labels, empty 671 15
```

## Next action

Use (6) at K- and K+ to isolate the discrepancy on the narrow reciprocal band, retaining the squarefree exclusions in (8). For the strip it suffices to bound the weighted signed sum of its dyads in (10). Bounding every modulus separately is stronger than required.
