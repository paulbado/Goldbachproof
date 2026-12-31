# Wall II — polynomially shorter local windows with a majority of good high-group heights

- **PI / lane / date:** Idriss Olivier Bado; ChatGPT analytical specialist, 31 Dec 2026 UTC. Issue #1, Mur II, genuine high groups 10–12. No new pointwise theorem for Omega.
- **Source commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint head 183df80795a2208e382f0e3499c5cf909d9a2650 (compared from c68400b0b8db52f55ee2558b1e9768447768505c). Inherit bdf61a05a9995ce499f994b457f3f9f2099fb109 (actual high-pair geometry), eff994978a74fe216efd2d155e6bf841cb080399 (GM denominator thickening), c68400b0b8db52f55ee2558b1e9768447768505c (row-scale high angular averaging), and the fixed-height sieve cap in [sieve-high-group-small-cofactor](https://github.com/paulbado/Goldbachproof/blob/183df80795a2208e382f0e3499c5cf909d9a2650/research/proposals/sieve-high-group-small-cofactor-20261231.md), notably (D) and its §4 endpoint removal (checker 500bc01b3d66efb0042012e8185d481b0097c3f3).
- **Status:** exact new analytical transfer and rational constants, depending on the preceding fixed-height (D) proof (not independently reconstructed anew in this note). The inequality of the useful middle-strip first moment is directly proved from published Guth–Maynard Cor.1.4. The near-one zero-density quantifier caveat from Claude #169 is explicitly checked in §1. Given (D) and its uniform endpoint bound, this establishes an asymptotic majority result in every eligible interval of polynomially sub-row length; not a deterministic bound at one height, not Wall II or Goldbach.
- **Bibliographic inputs, read this cycle:** Guth–Maynard [arXiv:2405.20552v2](https://arxiv.org/html/2405.20552v2), Cor.1.4 and §13.2, Ann. Math. 203 (2026) 623–675; Montgomery, *Zeros of L-functions*, Invent. Math. 8 (1969), 346–354, Theorem 1 equation (5) in scanned [Russian translation p.133](https://www.mathnet.ru/eng/mat564); classical reciprocal-prime Mertens, VK zero-free region as in GM citing Montgomery *Topics in Multiplicative Number Theory*, Cor.11.4. The exact density exponent/logarithm was checked directly in the Montgomery scan. No moving-shift theorem imported. The analytic lane here neither substitutes a family L-function theorem for zeta nor asserts a new Dirichlet-family density result.

## Claim

Let P prime tend to infinity, L=log P, m=pi(P)-1; eligible N even in [P^(5/3),P^(42/25)], K=log_P N. Set

    s0=597/400, delta=1/3000; u0=9/16;
    H(P,N)={(q,r) prime: q<r, u=log_P q>u0, t=log_P r<=1,
                           s0<u+t<=K-delta}.
    J=(1/m) sum_H #{ell<=P odd prime: qr|(N-ell)}; M=sum_H 1/(qr).
    rho=9991/10000=.9991, tau=39283/50000=.78566, theta=99909/100000=.99909.

Split H into low L0 (t<=tau), middle B (tau<t<=theta), and top U (theta<t<=1), with J_i,M_i defined by restriction.

For every interval I of consecutive integers wholly in the eligible height band of length at least P^rho, put E=I intersect 2Z and denote its average by an overbar. Uniformly in I,

    overline{J_B}=overline{M_B}+o(1).                                  (1)

Uniformly in N, the previously established fixed-height sieve cap (D) and endpoint estimate give

    J_L0+J_U <= .0358889930531...+o(1).                                (2)

Exact rational certificate below. Consequently

    liminf_P inf_I #{N in E: J(P,N)<.149}/|E|
       >= 90553094908894219/180864500108080000 > .5006.                 (3)

This improves the prior interval restriction |I|>=P/(log P)^C for any fixed C, since P^.9991/(P/log^C P)→0. The bound on density is weaker than .5064 from that longer scale. Both scales are asymptotic: with such small margins no useful explicit numerical P0 is claimed. The new feature is **two complementary pointwise edge caps**, not an extrapolation of the high-t averaging theorem below the critical interval size.

## 1. Independent check of the GM zero-density caveat (#169)

GM Cor.1.4 explicitly quantifies over each fixed eps>0, B^(2/15+eps)<=y<=B^.99. It gives exceptional cardinality O_eps(B exp(-(log B)^(1/4))) among the integer starts in [B,2B] and additive short-prime-count error O_eps(y exp(-(log B)^(1/4))). It is a statement about each fixed length y, not an asserted uniform exceptional set over all possible y. Our thickening below respects this distinction.

Bare GM (1.4) with additive o(1) in the exponent would NOT suffice near beta=1. Read §13.2 Eq.(13.3) and its use in (13.4): the required density estimate is stronger there. Here is an explicit justification from the two published inputs. For every fixed nu>0,

    N_zeta(sigma,T) <<_nu T^((30/13+nu)(1-sigma)) (log T)^13,
                          1/2<=sigma<=1, T>=2.                         (4)

On sigma<=.9 use GM (1.4) with additive exponent tolerance nu/10, which is at most nu(1-sigma). On .9<=sigma<=1 use Montgomery Thm 1 (5), with Q=1: N(sigma,T) << T^(2(1-sigma)/sigma)(log T)^13, valid from sigma>=4/5. Here 2/sigma<=20/9<30/13. For sigma<1/2, the same estimate is ample by the usual O(T log T) total zero count. This proves the needed relative exponent tolerance without assuming the stronger uniformity of GM's main Dirichlet-polynomial theorem near 1.

In GM §13.2, for the almost-all corollary use delta_G=B^(-13/15+eps/2), T=delta_G^-1 exp(4(log B)^(1/4))<=B^(13/15-eps/3) eventually. Set nu=eps/4. Then

    (30/13+eps/4)(13/15-eps/3)
        =2-(431/780)eps-eps^2/12 <=2-eps/2.

Hence (4), the VK zero-free gap 1-beta >> (log T)^(-2/3)(log log T)^(-1/3), and the bound for the zero-pair integral in GM (13.4) give

    sup_sigma B^(2sigma+1) N(sigma,T)
       << B^3 (log B)^13 exp(-c_eps (log B)^(1/3)/(log log B)^(1/3)).

This beats B^3 exp(-10(log B)^(1/4)), as needed in GM. Their explicit-formula truncation at T and passage from multiplicative short intervals to additive y have strict power slack eps/2 in the ratio y/(delta_G B); the published corollary, not a new approximation to those steps, is used here. This answers the caveat: the exceptional loss smaller than every inverse-log power is supported; using bare additive T^eps at all sigma would be invalid. This argument pertains only to zeta and does not establish the high-frequency conductor-average estimates of (D).

## 2. Middle-strip transfer: geometric and exponent checks

For clarity rederive the only new restrictions instead of assuming the previous proof extends. Partition I into integer blocks of length Y between ceil(P^rho) and twice that, with X=N_0-ell for a fixed label ell<=P in one block. Thus X>=P^(5/3)-P, X<=P^Kmax+O(P), Y/X=o(1), and n=N-ell has parity ell.

Cover the middle polygon by fixed exponent rectangles of mesh 1/D0=10^-6, first taking P→infinity at fixed mesh and then refining. In all rectangles intersecting the middle, the lower exponents satisfy u>=u0-10^-6,t>=tau-10^-6; upper t<=theta+10^-6. Refine as needed so product ceiling qr<=X/P^(delta/2), which holds because 2/D0<delta/2 and the N endpoint changes by o(1) logarithmically. Set eps=10^-6 in GM. Exact positive margins:

    rho-Kmax+(13/15-eps)(tau-10^-6) = 11043023/3000000000000;
    2(u0-10^-6)-(Kmax-(tau-10^-6)) = 230657/1000000;
    rho-(theta+10^-6) = 9/1000000.

They persist for any finer mesh. The first ensures each short interval at the r scale lies in GM range; the second gives qv uniqueness; the third ensures no loss when sampling exceptional starts.

For each fixed rectangle, divide r range into multiplicative bands (R,(1+eta)R], eta in (0,1/16] fixed. With d=qv, D=X/R, h=YR/X, candidate d range is [D/(1+eta),(1+Y/X)D], an inner range with both endpoints inside the r band obtained by cutting off boundary bands exactly as in eff99497. All candidate d have at most one representation qv from the specified q exponents, since the product of two eligible distinct q exceeds 2D by the second margin. Then x_d=X/d and actual length h_d=Y/d satisfy x_d~R,h_d~h; the first margin implies h>>R^(2/15+eps), and Y/X ensures h<<R^.99 uniformly.

For the upper comparison consider integer starts z in [x_d-eta h,x_d-1], of cardinality >=eta h/2. A fixed interval length y_+=ceil((1+3eta)h) from any of them contains the desired r interval (enlarge slightly for integral endpoints if necessary; this does not change O(eta)). For the lower comparison on the inner range use [x_d+1,x_d+eta h] and length y_-=floor((1-3eta)h), entirely within the desired interval. Both lengths are fixed per band and admissible for GM on [3R/4,3R/2] (round the base to an integer and, if required, use two overlapping dyadic bases). Call a denominator bad only if every candidate starting point is exceptional for its respective fixed length.

The separation x_d-x_(d+1)=X/[d(d+1)]>>R/D controls the multiplicity at each z by O(1+eta hD/R). Counting pairs (bad d,z) yields, before simplifying,

    #bad <<_(eta,eps) (D+R/h) exp(-(log R)^(1/4)).                      (5)

Constants from using a comparable dyadic base are harmless because (log(cR))^(1/4)-(log R)^(1/4)=o(1). This is the precise exceptional-set transfer, not an equidistribution assertion on the sampled x_d.

Each bad d costs O(h) actual primes or lower main term, so bad contribution to the band is O((Y+R) exp(-(log R)^(1/4))). The third exponent margin gives R/Y=o(1). Summing O_eta(L) bands therefore gives o(Y) uniformly. A regular denominator's prime count is (1+O(eta)+o(1))h_d/log R. For the upper and lower d ranges, sum over v of the required parity using

    sum_(A<=v<=B, v=e mod 2) 1/v = (1/2) log(B/A)+O(1/A),

with A>>P^(delta/2) from the product clipping. Sum over q by reciprocal Mertens and over r bands by the Riemann sum of log(1+eta)/log R; errors o(Y) uniform in label ell. Send eta→0 after the P limit. The rectangle count divided by Y/2 tends to its mass integral du dt/(ut), with boundary overcount only O(1/D0) for rectangles touching the polygon edges. Outer/inner squeeze with finer fixed mesh, and K's o(1) movement in a block, yields (1) simultaneously for all ell, then summation over odd prime labels and block decomposition gives the genuine J_B. The exact same argument gives local first moments of the restricted signed/unsigned square remainders on B via eff99497's square identities, but not their pointwise or absolute values.

## 3. Stronger subexponential consequence for the full high strip (without the top cap)

For comparison also retain t> .785 all the way to 1, as in the preceding row-scale theorem, and choose any fixed c in (0,1), Y>=P exp(-c L^(1/4)). As before reduce to blocks of comparable minimum length. The power margins in c68400 and sieve-high-group-small-cofactor §5 survive unchanged. Do not simplify (5) using R/Y<=log^C P. Instead sum the error O((Y+R) exp(-(log R)^(1/4))) over geometric r bands:

    total bad error << Y L exp(-c1 L^(1/4)) + P exp(-L^(1/4)) = o(Y).

Indeed f(R)=R exp(-(log R)^(1/4)) has log derivative with respect to R at least 1/2 for large R, so the geometric sum of f(R) is O_eta(f(P)); the earlier term is uniform since R>=P^(.785-o(1)). Thus the previous .5064067148 lower density of good heights also holds on every interval of size >= P exp(-c L^(1/4)) (same pointwise low cap). This improves the inverse-log scale but is still asymptotically larger than the polynomial scale in (3). This uses the actual GM exceptional rate, not only arbitrary fixed inverse-log savings.

## 4. Fixed-height edge cap and exact geometry

Invoke prior (D) with its explicit cap factor C=20000/1599. For a fixed t strip away from 1, its dyadic covering proof gives limsup J_strip <= C times the geometric reciprocal mass at Kmax (monotone in K). Cover the top strip only up to 1-xi first. The earlier independent two-root endpoint estimate costs O(xi)+o(1) uniformly on t>1-xi; send xi↓0 after P→infty. It is important to do this to prevent an unaccounted terminal atom. Thus (2) follows from actual sieve incidence caps, not from replacing actual J edges by their harmonic reference.

At Kmax=42/25, x=Kmax-delta, a=s0/2, b=x/2, c=s0-u0. Integrate the mass over t. The density per unit t is (1/t) log(U(t)/L(t)), with

    t in [a,b]: U=t,L=s0-t;
    t in [b,c]: U=x-t,L=s0-t;
    t in [c,1]: U=x-t,L=u0.

These follow by intersecting u>u0,u<t,s0<u+t<=Kmax-delta. The first two ratios U/L increase, the third decreases; all >=1. The low edge [a,tau] is in the first piece, top [theta,1] in the third. For smaller K the domains for ALL strips shrink, so upper bounds at Kmax apply uniformly without subtracting masses at mismatching K. The middle upper bound is integrated directly, not estimated by subtracting unrelated maxima.

Using 4000 rational panels per segment intersection, evaluate the log interval by the 8-term expansion 2 sum_(j=0..7) z^(2j+1)/(2j+1), z=(U/L-1)/(U/L+1); remainder at most 2 z^17/(17(1-z²)). Bound log ratio by its endpoint extrema on each panel, and 1/t between 1/right and 1/left. Round each product times panel width outwards to multiples of 10^-15. Exact upper numerators with denominator 10^15:

    low:      2696454809979;
    middle:  56479928204619;
    top:       172870184617.

Consequently pointwise J_edges <= 717331248649/19987500000000 + o(1), and a bad height J>=.149 must have J_B >= 2260806251351/19987500000000-o(1) = .113111006946... . Apply Markov to the nonnegative genuine J_B only, with average (1) bounded by the certified middle reciprocal mass, to obtain (3). The rational fraction in (3) follows without floating rounding. Exact exponent and mass checks in the companion.

## 5. First remaining lock, numerical diagnostics, scope

The needed fixed-height J_B<.113111... cannot follow from (1) alone. A bounded normalized spike at a singleton height still contributes O(P^(-rho)) to these local averages. This does not provide a counterexample among primes; it identifies the failure of this averaging information to imply a universal fixed-height inequality. The next step needs arithmetic anti-concentration of J, or a better pointwise sieve bound for middle bands, not another reduction to unsigned first moments. In particular this does not close Lemma Omega, whose deficits/parameters are distinct.

The exact rational checker (commit 5f91514bea2951006d25df85e9b3ed37e2812a5c) validates margins, positivity, interval log bounds and density constant. A direct finite arithmetic check on 9 intervals at P=1009,3001,10007 (20863 rows; exact counts in companion output) has just one height with J>=.149, at P=1009, N=102410, with J=28/168=1/6. Independent direct factorization (SymPy factorint) of each of the 168 integers N-ell, checking q^16>P^9, (qr)^400>P^597 and (qr)^3000 P<=N^3000 by exact integer arithmetic, confirms all 28 hits. This refutes a claim of the .149 cap at all finite eligible heights without a cutoff, not its asymptotic version. The other windows were entirely below .149. This diagnoses clipping and the split, not a proof of asymptotic majority. No Lean/lake executable found. Published asymptotic estimates plus strict small margins are not a computed effective threshold. No paid API calls or reruns, workflow/budget changes or main edits.
