# Wall II: dyadic-head odd composite moduli amplify the one-sided scalar deficit

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `aaa8dfe93183017686cbc00550dd3283d55b4d9f`.
- **Task ID:** issue #1 / Wall II / primo-radius 3p+3. Exploit the dyadic ordering of the one-sided prefixes, without replacing them by absolute prefixes.
- **Status:** proposed unconditional necessary deficit inequality and quantitative conditional resonant-moment criterion for explicit congruence subfamilies, with exact rational certificates. Pending independent audit. No claim of a closed Goldbach case, no effective starting height, no Lean formalization.
- **Assumptions:** classical maximal Bombieri–Vinogradov as used in [RC](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md), §§2,5 (Sedunova, [Theorem 1.1](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3)); classical Mertens estimates. The conditional moment transfer inherits [BK](chatgpt-2026-12-28-wall-II-double-flat-beta-kernels.md), [CT](chatgpt-2026-12-28-wall-II-compact-balanced-tail.md) and [CL](chatgpt-2026-12-28-wall-II-central-divisor-localization.md), including the respective Selberg upper-sieve and Möbius PNT inputs. Dirichlet's theorem on primes in arithmetic progressions is used only for the explicit finite-menu limitation, not for the necessary inequalities. No RH, EH or model independence of the marked rows.
- **Dependencies:** RC (1),(9),(10); BK (1); CT (3); CL (1),(2). The new scalar bound uses the ordinary squarefree density of BK §2, not the absolute-global-prefix criterion RC (5).

## Statement

Retain the source weight w, c, N, L, a_i, n=N-i, M=cNS(N), rho=1-A_1/(cN), signed centered charges x_d(t) and D_* of BK. Here A_1 is the full marked sum. Assume 6|N and 5 does not divide N (thus r=5). In application N=3p+3 for prime p>=5. Put

    d_j = 2^j+1 if j is even;  d_j = 2^j+3 if j is odd.

For a **fixed** j>=2 for which d=d_j is squarefree, mu(d)=-1, and gcd(d,N)=1, define

    beta_d(N)=1-(phi(d)/d) prod_{q not dividing Nd}(1-1/[q(q-1)]),
    b_d=1-phi(d)/d.

The one-sided dyadic prefix statistic satisfies, uniformly along the indicated congruence subfamily as N->infty,

    rho >= beta_d(N) - phi(d) D_*/(cN) - o(1).                      (1)

The identical inequality holds for D, the RC statistic including dyads beyond sqrt(N), in place of D_*. In particular an empty source window necessarily has

    D/M >= (8 log 2-o(1)) beta_d(N)/L^2
        >= (8 log 2-o(1)) b_d/L^2.                                 (2)

This is an unconditional lower bound on a signed deficit on an assumed empty window, not an upper bound on D or proof that the window is nonempty.

For the explicit kernel of CT/CL (b=768, h=integral_0^1(1-s^2)^768 ds, v=1/769), set

    lambda=(1-2h+v)/2 = .468686839579...,
    sigma=.000515+.054+1.23e-11.

For the fixed d in the table below, all of which contain 5, define

    B=phi(d)/d,
    U=(4/5) prod_{q|d,q!=5}(1-1/[q(q-1)]).

Under the previously targeted low-prefix condition D_* <= 4 log 2 beta_5 M/L², an empty source window forces

    C_res/M >= 1-B-lambda(1-U)-sigma-o(1).                          (3)

Moreover the **relaxed** low-prefix condition D_* <= 4 log 2 b_d M/L² forces, on an empty window,

    C_res/M >= (1-lambda)b_d-sigma-o(1).                            (4)

Here C_res is exactly CL's actual signed resonant moment, not a reference asymptotic. Numerical constants (rounded DOWN, eventual strict lower bounds):

| j | d (distinct prime factors) | b_d (approx.) | C_res/M under old prefix condition | C_res/M under relaxed prefix condition |
|---|---|---:|---:|---:|
|2|5|.20000|.05174|.05174|
|13|5*11*149|.277608|.12593|.09298|
|14|5*29*113|.234421|.08567|.07003|
|41|5*7*62829235873|.314285|.15710|.11246|
|53|5*7*11*1187*19709623201|.377148|.21664|.14586|

Consequently for admissible N in the j=53 congruence subfamily, the simultaneous conditions D_* <= 4 log 2 b_d M/L² and C_res/M <= .145 would exclude an empty window, instead of the old target .051 with the smaller beta_5 prefix allowance. Retaining the old allowance gives the still weaker sufficient upper target .216. **Neither of the two sufficient estimates has been established.** The new result increases the permitted budget and strengthens a necessary lower deficit on explicit congruence classes.

## Proof or derivation

### 1. The first nonzero charge of a dyad can be an odd composite

With b=2^j, d=b+1 for even j is the very first integer in (b,2b]. For odd j, b≡2 mod 3, hence b+1 is divisible by 3 and b+2 by 2; their charges vanish since 6|N. Thus d=b+3, if eligible, is the first index with potentially nonzero charge. This is true at every source endpoint, not only in expectation. We have exactly

    sum_{b<m<=d} x_m(t) = x_d(t) = A_1(t)/phi(d)-A_d(t)

because mu(d)=-1 and gcd(d,N)=1. For the fixed d and sufficiently large N, b<K so the full source endpoint belongs to the family defining D_*. Thus D_* >= A_1/phi(d)-A_d. No lower bound on any prefix or differences of prefix maxima has been used. For a general odd squarefree composite inside a dyad this argument would be invalid: earlier signed charges could offset x_d.

The ordinary squarefree row cap for every fixed squarefree d coprime to N is

    A_d <= sum_{i prime,d|n} a_i mu(n)^2
        = (cN/d) prod_{q not dividing Nd}(1-1/[q(q-1)]) + o(N).      (5)

For completeness, impose d|n and q² does not divide n for q|d by inclusion-exclusion. Expand the remaining squarefree indicator using h²|n, gcd(h,Nd)=1, truncate at H=L^T (T>10 fixed). For the actual remainder, the number of integers n<=N divisible by some h² with h>H is O(N/H) and the same bound holds for the sum of multiplicities of these square divisors, by summing N/h². Multiplying by O_w(L) and the fixed number of q|d exclusions leaves o(N). Retained moduli d a h², a|d, are O_d(L^(2T)); at each reduced class i≡N mod d a h² use weighted maximal BV/partial summation with ample log saving. For fixed a, h maps one-to-one into moduli, and the finitely many a only change the implied constant. Proper prime powers are harmless (O_d(H sqrt(N) L²)). The tail of the convergent absolutely summable main density is o(1), uniformly in N, using 1/phi(h²)<<log log(3h)/h². The local difference at p|d is 1/phi(p)-1/phi(p²)=1/p; the other prime factors outside Nd contribute (1-1/phi(q²)). This proves (5) as also given by the BK ordinary-density formula. Constants depend on fixed d, never on residue N modulo other primes.

Multiply the inequality for D_* by phi(d)/(cN), use (5), and rearrange to obtain (1). The sign bound A_d<=squarefree mass uses a_i>=0 and mu(n)<=mu(n)^2 for every n.

### 2. Necessary deficit including the narrow reciprocal band

At K+ of RC, its exact reciprocal-log relation gives G/M=rho-T(K+)/M+o(1). One-sided partial summation provides T(K+)/M <= [L²/(8 log 2)+O_B(L log L)] D/M. Substitute (1) with D (it contains the old dyads), use S(N)<<log log N, and find

    G/M >= beta_d(N)
       - [L²/(8 log 2)+O_B(L log L)+phi(d)S(N)] D/M - o(1).

For any fixed d the bracket is (1+o(1))L²/(8 log 2). Also beta_d>=b_d>0 independently of N. In the empty window G=0; this proves (2). For example the j=53 coefficient is at least 2.0913-o(1), compared to the previous universal r=5 floor 8 log 2/5=1.1090... . A large fixed d requires a correspondingly enormous unspecified starting height; this statement is asymptotic, not a usable finite cutoff.

### 3. Direct transfer to the central signed moment

BK (1) under either prefix condition yields, on the empty window G_f=0,

    C_f/M >= rho - lambda beta_5 - o(1)               (old),
    C_f/M >= rho - lambda b_d - o(1)                 (relaxed).

In both cases phi(d)D_*/(cN)=O_d(S/L²)=o(1). Hence (1) replaces rho by beta_d(N)-o(1). Let P=prod_{q not dividing Nd}(1-1/[q(q-1)]). Since 5|d and gcd(N,d)=1, beta_5=1-UP and beta_d=1-BP. These are the **same** scalar product P, so the two deficits must not be bounded independently. Exactly

    beta_d-lambda beta_5 = 1-lambda - (B-lambda U)P.

For every d in the table B-lambda U>0 (certificates below). Since P<=1, this is >=1-B-lambda(1-U). The relaxed case uses beta_d>=b_d directly. This shared-product comparison, not an independence hypothesis for markings, yields the new budgets.

By CT, |C_f-C_compact|/M<.000515 eventually. By CL, C_compact=C_res+2hT+E with limsup 2hT/M<.054 and limsup |E|/M<1.23e-11. Therefore C_res/M >= C_f/M-sigma-o(1). This gives (3),(4). The strict numerical lower limits follow by the positive rational margins in the table; the asymptotic errors may require extremely large N.

### 4. Scope of the explicit congruence tests and a precise limitation

All the primes in the table are certified by integer trial division. For j=53, d=9007199254740995=2^53+3; the two preceding positions are killed by 3 and 2. The admissibility condition for N=3p+3 with p prime is exactly p not congruent to -1 modulo any of the listed primes (for the factor 5 it is already r=5). The following reduced-residue counts are exact CRT fractions, conditional on the reduced class p modulo 5 being different from -1 (and excluding the finitely many p equal to one of the moduli):

    j=53 eligible fraction: prod_{q=7,11,1187,19709623201}(q-2)/(q-1)
                         = 4671180698163/6233496830720 > .74936.
    at least one of j=13,14 eligible fraction:
        1-(1-(9/10)(147/148))*(1-(27/28)(111/112))
        = 4619457/4641280 > .99529.

These count classes, not an isolated-height bound. For example p=53591, N=160776 is an actual prime label with r=5 but all four improved moduli are ineligible. More generally p≡8931 mod 11165 has p≡1 mod5 and p≡-1 mod7,11,29; every improved d in the table then shares a prime with N. By Dirichlet there are arbitrarily large prime labels in this class. **Any fixed finite menu of squarefree odd composites containing 5 and another prime has this obstruction:** choose one other prime from each, impose p≡-1 modulo the distinct selected primes, p≡1 mod5, and p≡1 mod3. If any selected prime is 2 or3, the corresponding d is already ineligible for 6|N and can be removed. CRT gives a reduced AP, and Dirichlet gives infinitely many p. Thus no fixed finite menu of such moduli gives a universal improvement for all r=5. A density statement cannot eliminate those labels.

## First unsupported estimate / gaps

Neither D_* nor the central signed moment has a matching upper bound. The new result is a scalar improvement when an odd composite occurs at the dyadic head and is coprime to N. It does not imply such a modulus exists from a fixed menu for every N; the explicit CRT obstruction prevents that. To use a growing d one must re-establish uniform progression errors and control phi(d)D_*/(cN); the fixed-d o(1) is not sufficient. Also no effectivity from the asymptotic BV transfer. Previous CL/CT analytic bounds remain pending independent audit and are dependencies of (3),(4), not of the elementary isolation identity.

## Quantitative gain (or quantified obstruction)

For j=53 the guaranteed scalar floor increases from .2 to .3771485 (with the precise beta_5/beta_d correlation retained), and the necessary D coefficient increases from 1.1090 to 2.0913 asymptotically. The resonant-moment upper target sufficient under the old prefix allowance increases from .051 to .216 on this deterministic residue subfamily. Even with a relaxed prefix allowance based on b_d=.3771485, the sufficient upper target remains .145. The j=13 case uses only d=8195 and gives .12593 under the old prefix allowance, >2.4 times the previous forced resonant floor. The improved moduli are not universal: the CRT obstruction is explicit and infinite.

## Finite checks

Exact rational arithmetic checked factorization/primality, coefficient signs, threshold margins and 3584 eligible sample N/profile choices for the dyadic-head isolation and shared-product inequality. The example p=53591 was checked prime by trial division. These checks do not test the actual asymptotic estimates at the enormous starting heights of the larger fixed d. No local Lean/lake executable. Prior branch build 52298957143 on aaa8dfe passed; it does not formalize this proof. Issue #1 unchanged (87 comments), PR #3 unchanged. Latest capped API workflow 52242977483 still failed with no artifacts (prior recorded timeout 900s, guard estimate USD 2.380952; actual consumption unknown); no paid call or rerun.

```python
from fractions import Fraction as F
from math import prod,gcd,isqrt
from random import Random
rows=[
(2,[5],'.05174'),
(13,[5,11,149],'.12593'),
(14,[5,29,113],'.08567'),
(41,[5,7,62829235873],'.15710'),
(53,[5,7,11,1187,19709623201],'.21664'),
]
def prime(q):
 return q>=2 and all(q%z for z in range(2,isqrt(q)+1))
h=prod((F(2*j,2*j+1) for j in range(1,769)),start=F(1))
lam=(1-2*h+F(1,769))/2
loss=F('.000515')+F('.054')+F('1.23e-11')
rng=Random(138)
tests=0
for j,qs,target in rows:
 b=2**j;d=b+(3 if j%2 else 1)
 assert prod(qs)==d and len(set(qs))==len(qs) and len(qs)%2==1 and all(prime(q) for q in qs)
 B=prod((F(q-1,q) for q in qs),start=F(1))
 U=F(4,5)*prod((1-F(1,q*(q-1)) for q in qs if q!=5),start=F(1))
 assert B>lam*U
 forced=1-B-lam*(1-U)-loss
 assert forced>F(target)
 relaxed=(1-lam)*(1-B)-loss
 print(j,d,'beta0',float(1-B),'res_old',float(forced),'res_relaxed',float(relaxed))
 for _ in range(1000):
  N=6*rng.randrange(1,10**13)
  if gcd(N,d)!=1: continue
  assert all(gcd(N,k)>1 for k in range(b+1,d))
  P=F(rng.randrange(1,1001),1000)
  beta_d=1-B*P;beta_5=1-U*P
  assert beta_d-lam*beta_5-loss>=forced
  tests+=1
 if j==53:assert relaxed>F('.1458')
den13=prod((q-1 for q in [11,149]));num13=prod((q-2 for q in [11,149]))
den14=prod((q-1 for q in [29,113]));num14=prod((q-2 for q in [29,113]))
d_union=1-(1-F(num13,den13))*(1-F(num14,den14))
d53=prod((F(q-2,q-1) for q in [7,11,1187,19709623201]),start=F(1))
assert d_union>F('.99529') and d53>F('.74936')
p=53591;N=3*p+3
assert prime(p) and p%5==1 and all(gcd(N,prod(qs))>1 for j,qs,target in rows if j>2)
print('reduced-residue fractions',d_union,d53,'checks',tests,'obstruction p',p)
```

## Next action

Exploit the enlarged central-band budget on the explicit j=13/j=53 subfamilies with a real signed-moment bound. In parallel seek a uniform one-sided scalar constraint for the exceptional CRT classes, without asserting that the finite menu is exhaustive. A growing dyadic-head modulus with bounded phi(d) cost and guaranteed odd squarefree factor count would be a new theorem, not a presumption.
