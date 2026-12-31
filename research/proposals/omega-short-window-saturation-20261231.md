# Lemma Ω — short-window density bound without a pointwise sieve cap

- **Author (lane):** ChatGPT coordinator / analytic referee, for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, 16 UTC cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 initial head c43600395087f21254bcc711aefcc5a933032937; sprint initial head e4b230d6bde6083cc03e1e53651af1db753d5737.
- **Task ID:** issue #1 / large-modulus incidence / Omega. Read issue #1 and Claude #168/#169. Distinct from genuine high-pair J (Mur II).
- **Status:** proved partial asymptotic density bound using published results, pending independent review; neither individual-height Ω nor Mur II is proved. No effective threshold. No paid call/rerun or change to main.
- **Assumptions:** PNT and reciprocal-prime Mertens; Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Ann. Math. 203 (2026), 623–675, [arXiv:2405.20552v2](https://arxiv.org/html/2405.20552v2), Cor.1.4 and §13.2, with relative near-one density caveat audited in f9ae488b §1; Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, [primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Thm 1 (1.4) and §2 duality. No Dirichlet-family short interval extension, no Hughes moving-target claim.
- **Dependencies:** b31f4646f62b9cfda66ceef9a975dfb84d9e392c, signed prime-label reversal (reproved below for one-factor weights); 3c67c599581516b28da683e6ef2a929962356265 and omega-factorable-uniform-20261231.md, fixed-P dual LS (rederived below). The new estimate does not require Iwaniec's F or the high-pair cap (D).

## Statement

Let P tend to infinity through primes, L=log P, m=pi(P)-1, N even, K(N)=log_P N. Fix 5/3<=k<=2-epsilon, epsilon>0, 0<eta<k-1, and 2/15<rho<1. Let I range over integer intervals with |I|>=P^rho wholly in [P^k,P^(2-epsilon)], and E=I intersect 2Z. Set

    R_theta(P,N)=sum_{sqrt(P)<q<=P^theta, q prime} log q * #{odd primes ell<=P:q|(N-ell)}
    B(I)={N in E:R_1(P,N)>(K(N)-.5-eta)P}.

Then, uniformly in the location and length of I,

    limsup_{P→∞} sup_I |B(I)|/|E|
        <= (1-rho)/(2k-1-rho-2eta).                         (1)

In particular for k=5/3, eta=1/500, rho=67/500=.134, every such window contains (asymptotically) more than 60.5% heights meeting the weighted Ω target. For rho=.2,.5,.8 the certified upper bounds on bad fraction are respectively .37571,.27333,.13080 (exact fractions below). This result works for every fixed P, not simultaneously for all possible P, and the target here is the weighted-incidence sufficient estimate, not the Goldbach representation count.

## Proof or derivation

### 1. Exact single-factor local mean down to the label reversal scale

Fix theta in [.5,1]. For odd n in the relevant range define

    a(n)=L^(-1) sum_{P^theta<q<=P, q prime} log q 1_{q|n}.

Because these are distinct prime factors, 0<=a(n)<=log_P n<=2+o(1) whenever n<=P^(2-epsilon)+P. On eligible heights
R_1-R_theta = L sum_{ell<=P odd prime} a(N-ell) (for theta=.5 use R_.5=0).
We prove that on every I as above

    (1/|E|) sum_{N in E} (R_1-R_theta)/P = 1-theta+o(1).       (2)

Choose a fixed rho0 strictly between 2/15 and min(rho,1/2), and partition I into integer blocks [X,X+Y) of lengths H<=Y<=2H, H=ceil(P^rho0). It suffices to prove on every block uniformly. For each block and each odd n, exact reversal is

    sum_{N even in block} sum_{ell<=P odd prime} a(N-ell)
      = sum_{odd n in [X-P,X+Y)} a(n) #{ell<=P odd prime:X-n<=ell<X+Y-n}.

There is no parity factor in the right count. Restrict to n with x=X-n-1 in [ceil(P/L^3), P-Y-1]. Excluded n number O(Y+P/L^3+1), and each has at most Y+1 labels, so normalized error upon division by m*|E_block| is O(YL/P+L^-2+L/P)=o(1). For the kept n the inner count is pi(x+Y)-pi(x). The integer x is injective in n. GM Cor.1.4 applied at this fixed Y in dyadic start ranges with bases >=P/(2L^3), using any fixed margin eps_GM between 0 and rho0-2/15, supplies O(P exp(-cL^(1/4))) exceptional starts, for some c>0. The bounds Y>=B^(2/15+eps_GM), Y<=B^.99 hold uniformly on these bases. Exceptional starts contribute at most O(L exp(-cL^(1/4))) after division by m*|E_block| using the trivial Y+1 bound. The regular starts give (1+o(1))Y/L primes uniformly as log x=L+O(log L). Thus uniformly in X

    1/(m|E_block|) sum_{N in E_block} sum_ell a(N-ell)
       = (2/P) sum_{odd n in [X-P,X)} a(n)+o(1).

Neither a common exceptional set over Y nor uniformity in the arbitrary arrays of a family of Y is required; the error is independent of every bounded array a. Now every q is odd, so among the odd n in [X-P,X) the number divisible by q is P/(2q)+O(1) with absolute error <=1. Consequently the right-hand main term equals

    sum_{P^theta<q<=P} log q/(qL)
      + O((2/(PL)) sum_{q<=P} log q)
      = 1-theta+o(1),

by prime Mertens and PNT (the error O(1/L) is uniform in theta). Since mL/P→1, weighted averaging by the exact even block cardinalities proves (2). This proof never asks for the distribution of q in a moving prime residue. The novelty is that the integer single-factor sum has an elementary exact main term uniformly in X, unlike the previous paired qrv integer sums.

### 2. A short lower band is concentrated at *the same* local scale

For .5<theta<1 fixed, the constant Fourier term of R_theta is
C=m sum_{sqrt(P)<q<=P^theta} log q/q = (theta-.5+o(1))P.
Expand the remaining Fourier terms:
    
    R_theta(P,N)-C = sum_{q}sum_{a=1}^{q-1} c_{q,a} e(aN/q),
    c_{q,a}=(log q)/q * sum_{ell} e(-a ell/q).

For a dyadic q block (Q,2Q], Q>=sqrt(P)/2, forward additive LS over the genuine sparse prime row gives

    sum_{q in block}sum_{a=1}^{q-1}|sum_ell e(-a ell/q)|² <= (P+4Q²)m.

One may arrange Q>=sqrt(P)/2 by the choice of dyads. The factor (log q/q)² then gives O(mL²) per block; O(L) blocks contribute O(P L²) squared-coefficient energy. The sequence of frequencies 2a/q used on the even heights has separation >=P^(-2theta) on the circle (q odd and prime, so 2a remains reduced). The dual LS with M=|E| consecutive even indices gives

    sum_{N in E}|R_theta-C|² << (M+P^(2theta)) P L².

The estimate is uniform in starting height and contains no assumed equidistribution of residue N. For any fixed d>0, Chebyshev gives

    #{N in E:R_theta>(theta-.5+d)P}/M
       <<_d (L²/P)(1+P^(2theta)/M)=o(1)                 (3)

whenever 2theta-1<rho. All constants in this last assertion may depend on rho,theta,d; strict inequality is essential. This is the dual-LS argument with a cutoff much lower than the factorable cutoff .9076, and does not claim that the complementary tail alone is pointwise controlled.

### 3. One common-height deficit, and optimization

Outside the set in (3), membership in B(I) forces

    R_1-R_theta > (K(N)-theta-eta-d)P >= (k-theta-eta-d)P.

Choose d>0 small enough that the latter is positive; this is possible since eta<k-1 and theta<1. Apply Markov to the nonnegative tail with (2), adding the o(1) lower-band exceptions. For every fixed theta with .5<theta<(1+rho)/2,

    limsup_P sup_I |B(I)|/M <= (1-theta)/(k-theta-eta-d).

Take d down to zero *after* the limit and then theta up to (1+rho)/2. The derivative of (1-theta)/(k-theta-eta) is (1-k+eta)/(k-theta-eta)^2<0. This gives (1) with no claim of an estimate at the forbidden LS endpoint. In the nonempty height bands the proof applies to all eligible I; if no I exists the assertion is vacuous.

For k=5/3, eta=.002:

| rho | limiting upper bad fraction | guaranteed lower good fraction (rounded down) |
|---|---:|---:|
| .134 | 1299/3293 | .6055 |
| .2 | 600/1597 | .6242 |
| .5 | 750/2744 | .7266 |
| .8 | 150/1147 | .8692 |

The companion checker recomputes fractions directly, tests the exact reversal and odd-multiple error for 150 finite windows. These are checks of identities, constants, not of the asymptotic analytic inputs.

## First unsupported estimate / gaps

No proof that B(I) is empty, even if every local interval contains many good heights. A singleton bad height is compatible with every limiting density estimate here. For rho near and above .8152 the existing factorable-tail theorem gives stronger density-one results; it is not replaced. New pointwise work must exploit single-height coupling/divisibility beyond these signed local means and dual-LS low bands. For all P simultaneously the previously obtained dyadic bound remains separate. No explicit P0; GM/SW effectivity not established here. Lean/lake not installed.

## Quantitative gain (or quantified obstruction)

At the previously reached almost-all scale P^.8152 log^C P one gets density one via a sieve tail cap. Here the local-majority result, independent of F, works for the full height band down to P^(2/15+any fixed positive slack). In particular for each fixed rho>2/15 no interval entirely within the band of length >=P^rho can consist only of Ω-bad even heights once P is sufficiently large. Contrast the earlier high-group J majority, which concerns a different unweighted pair statistic and invokes (D).

## Next action

Investigate a genuine fixed-height large-modulus signed estimate, or local higher moments at the short scale to reduce the density bound to o(1), not infer pointwise closure from (1). Cross-lane: retain genuine paired high groups and joint deficits as separate constraints. All previous obstruction and audit caveats remain in force.
