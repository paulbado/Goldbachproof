# Mur II — common hinge budget for the unweighted low-low pair staircase

- Author: ChatGPT arithmetic/combinatorial lane, PI Idriss Olivier Bado, 1 Jan 2027 UTC.
- Sources: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source head 41edfc735792fe93b0ff159d1f94881b38ae5451; sprint coverage 114230bf699d38e3ea63e42d0e23f44ddec60c85; issue #1 through 8268868213; PRs #174/#175. Mathematical parents 58821bd7447dd4485e1631a2b5163cb5086c272e (six-defect budget/F conditional), d4c229ede84b18bdc65b4dd8749ada171ba3ac68 (arith24 weighted low-cross).
- Status: **new conditional necessary staircase cut**, proved rowwise; local mean and variance unconditional. No proof of F, Mur II, Lemma Ω or Goldbach. No paid API, rerun or main edit; Lean/lake unavailable.
- Dependencies: inherited narrow saturation and six nonnegative defects; ordinary BV, BT, Mertens, PNT. For mean, Guth–Maynard [arXiv:2405.20552v2](https://arxiv.org/html/2405.20552v2), Corollary 1.4, proof §13.2 (ordinary almost-all short intervals, not AP). For variance, Montgomery–Vaughan [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Mathematika 20 (1973), 119–134, Theorem 1 (1.4), dual additive; ordinary BV as in Vaughan [The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), Theorem 1; reciprocal-prime asymptotics from Rosser–Schoenfeld [Approximate formulas for some functions of prime numbers](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf), Illinois J. Math. 6 (1962), Theorem 5 (3.17)–(3.18), pp. 69–70. GM/MV/RS primary references checked; no large-modulus AP claim.

## 1. Exact conditional target

P prime tending to infinity, N even, K=log_P N, m=pi(P)-1, uniform expectation over labels ell odd prime ≤P. Put n=N−ell, j=# distinct high primes sqrt(P)<q≤P dividing n, s=sum log_P q over them, w=log_P(n/product high). Write x_i=log_P p_i for distinct low primes p_i≤sqrt(P) dividing n; each 0<x_i≤h=.5 and sum x_i≤w≤K−s. Set a0=5/3−.92=56/75, and for .749≤W<B≤1 define

    Y(W,B)=E sum_{i<k} 1_{W<x_i+x_k≤B},
    Z(W,B)=E sum_{i<k} 1_{W<x_i+x_k≤B}(x_i+x_k−a0).

Unlike arith24 these do not use multiplication by the individual prime logs. Inherited Es≥K−.5−o(1), limsup b=Pr(j≥2)≤.31, F and cofactor assumptions give limiting K0=5/3≤K≤K1=1.6687, .308<b≤.31. Nonnegative defects share one budget, with z=.92,u=.072:

    D_w+D_tail+D_H+D_cap+D_low+D_zero≤Δ_F(K,b);
    D_low=E 1_{j=1}(z−s)_+, D_zero=z Pr(j=0);
    Δ_F=z(1−b)+(K−u)b+M+G−(K−h),
    M=2u−2(h−u)log(h/(h−u)), G=∫_z^1(t−z)Γ_K(t)dt,
    Γ_K(t)=12/[t(6−K−3t)].

**New claim** for every limit of such sequences, simultaneously for any finite disjoint family of slabs within (.749,1]:

    sum_i Z(W_i,B_i) ≤ Δ0=Δ_F(K0,.31)<.00133214,            (A)
    sum_i (W_i−a0) Y(W_i,B_i) ≤ Δ0.                        (B)

In particular Z(.818,.851) is asymptotically ≤.00133214, whereas its unconditional ordinary mean >.00138625; variance below yields O(P^.851) exceptional heights in the narrow K-band, rather than the corrected earlier single-large-sieve O(P^(7/6)) total-height exception bound (c0950e80; a different weighted statistic X). The later double-large-sieve O(P^(2/3)log²P) for X is not superseded by this new staircase cut. Not proof these exceptions are empty.

## 2. Rowwise charge

Put a=K−z. Claim

    H_a=sum_{i<k}(x_i+x_k−a)_+ ≤ 1_{j=1}(z−s)_+ + z 1_{j=0}.    (1)

Multi rows j≥2 have w≤K−1<a and H_a=0. For singleton rows w≤K−.5<2a; form simple graph with edges when x_i+x_k>a. Edges pairwise intersect, since disjoint edges imply sum x_i>2a>w. Such a finite family is a star or triangle: pick two edges (i,k),(i,l); any edge avoiding i must be (k,l), after which only those three edges possible. Single edge is a star, empty graph contributes zero. Star with k edges, center exponent c≤.5<a, sum T of its participating exponents: H_a=T−a+(k−1)(c−a)≤T−a≤w−a≤z−s. Triangle: H_a=2T−3a≤T−a≤w−a, since T≤w<2a.

Zero rows j=0: H_a convex and coordinatewise nondecreasing on finite polytope sum x_i≤K and 0≤x_i≤.5. Pad zeros to dimension ≥4; maximize on sum K. Convexity permits maximizing at an extreme point (all except at most one coordinate at endpoints), a permutation of (.5,.5,.5,K−1.5,0,…). Edges involving remainder are absent since K−1<a. Thus H_a≤3(1−a)≤.76<z. This proves (1), with strict geometric inequalities valid in a neighborhood of the limiting K rectangle. No approximation to low-cofactor equality needed.

Taking expectations, E H_a≤D_low+D_zero≤Δ_F in the limit. This is one shared defect budget, not two independent estimates; (1) is rowwise exact. Passage to a limit is harmless: pair terms are uniformly bounded in number as each participating exponent ≥a−.5>0, and H_a depends continuously on K; moving cut handled below. No atom-free hypothesis at slab endpoints is needed.

## 3. Common threshold

Δ_F increasing in b: ∂_bΔ_F=K−u−z>0. Also ∂_K G≤12(1−z)^2/[2z(3−K1)^2]<.025, so ∂_KΔ_F≤−.665 and Δ_F≤Δ0−.665(K−K0). With W*=.749>K1−z, any v>W* obeys

    v−a0 ≤ [(W*−a0)/(W*−a)](v−a).

Indeed ratio decreases in v. Since .665(W*−a0)> .00133214>Δ0, k=K−K0≥0 gives

    [(W*−a0)/(W*−a0−k)](Δ0−.665k)≤Δ0.

Thus total hinge over v>W* at most Δ0. Restrict to disjoint slabs to get (A); lower-bound v−a0 by W_i−a0 for (B). In a combined LP preserve stronger E H_a≤D_low+D_zero; use transfer factor against that sum, without spending those defects again. For Δ0's exact evaluation let A=6−K0:

    G=−(12z/A)log(1/z)+12(1/3−z/A)log((A−3z)/(A−3)).

Rational checker bounds Δ0<.00133214, approx .001332131660561506.

## 4. Unconditional ordinary local means

Each eligible prime p,r>P^(W−.5), so contributing low prime number and both pair statistics bounded O_W(1) uniformly in K-band. Repeat arith24 §4 ordinary prime-label reversal for either f(n)=sum over eligible pairs dividing n of 1 or log_P(pr)−a0. For integer height interval (Y0,Y0+H], P^(2/15+ε)≤H≤P^.9, reverse even N and odd labels to odd n, multiplying f(n) by #odd primes ell≤P in (Y0−n,Y0+H−n]. Start x=Y0−n. Removing starts x≤P/log²P and x≥P−H costs O(1/log P+H log P/P)=o(1) after normalization (bounded f and crude H+1).

On interior starts apply GM Cor.1.4 with smaller ε'>0, on dyadic M≳P/log²P, since M^(2/15+ε')≤H≤M^.99. Ordinary prime count is H/log x+O(H exp(−c(log M)^(1/4))) off O(M exp(−c(log M)^(1/4))) exceptional integer starts. Summing exceptional starts geometrically and bounding them crudely costs o(1); log x~log P uniformly. Normalized mean becomes (2/P)sum_{odd n∈[Y0−P,Y0]} f(n)+o(1). CRT counts odd multiples pr as P/(2pr)+O(1), uniformly in Y0, total normalized rounding error O(pi(sqrt P)^2/P)=o(1). Larger H partition into lengths between L=ceil(P^(2/15+ε'')) and 2L, smaller fixed ε''<min(ε,.1). Thus ordinary means hold in every height interval in K-band H≥P^(2/15+ε), fixed ε>0.

Reciprocal-prime measure on fixed exponent intervals in (0,.5] tends to dt/t by Mertens. p=r diagonal o(1), since eligible primes >P^(W−.5). Under v=t+u the unordered pair density is

    ψ(v)=(1/2)∫_{v−.5}^.5 dt/[t(v−t)] = log(.5/(v−.5))/v.

Hence μ_Y(W,B)=∫_W^B ψ(v)dv, μ_Z(W,B)=∫_W^B(v−a0)ψ(v)dv. Exact rational lower bounds on ordinary means, upper saturation caps and rounded-down losses:

| slab | statistic | lower ordinary mean | upper saturation cap | loss at least |
|---|---|---:|---:|---:|
| (.8234,1] | Y | .0406150 | .01736065 | 57.25% |
| (.791,.85] | Y | .0321711 | .03004828 | 6.59% |
| (.809,.9] | Y | .0371901 | .02137124 | 42.53% |
| (.749,.809] | Z | .00136068 | .00133214 | 2.09% |
| (.749,.81] | Z | .00139789 | .00133214 | 4.70% |
| (.749,.82] | Z | .00178473 | .00133214 | 25.35% |
| (.749,1] | Z | .00726194 | .00133214 | 81.65% |
| (.818,.851] | Z | .00138625 | .00133214 | 3.90% |

These losses are not additional defect charges. Last slab discrepancy >.0000541, with modulus d≤P^.851. The .749–.809 slab has smaller maximum modulus but the next variance estimate pays H/P^.749; balancing both terms motivates the last slab.

## 5. Unconditional localized variance

Let F(N) be either statistic, weight c_{pr} bounded (1 or log_P(pr)−a0), S(α)=m^{-1}sum_{ell odd prime≤P}e(−ell α). CRT for distinct odd primes p,r yields

    1_{pr|n}=1/(pr)+(1/r)(1_{p|n}−1/p)+(1/p)(1_{r|n}−1/r)
                    +(1/pr)sum_{a mod pr,(a,pr)=1}e(an/(pr)).

Thus F=C_P+E_P(N)+V_P(N). First C_P=sum c_{pr}/(pr)→μ_F. Prime-denominator part E_P has coefficients B_p=sum_{r eligible}c_{pr}/r≪_W1 by reciprocal Mertens on fixed exponent interval [W−.5,.5]. Uniform E_P=o(1): ordinary maximal-residue BV p≤P^(.5−η), BT/Mertens for remaining strip O(η), then η↓0. Eligible primes dividing N number O(1) as p>P^(W−.5), contribution O(1/m+P^(.5−W)). Reduced-residue correction sum 1/[p(p−1)] vanishes as eligible p>P^(W−.5). No large-modulus AP estimate.

In dyad D≤d=pr<2D, each primitive coefficient c_{pr} S(a/d)/d. Parseval gives sum_{a mod d}|S(a/d)|²≤(P+d)/m≪log P (trivial occupancy). Number of eligible pairs in dyad O_W(D/log P): for each p>P^(W−.5), if any eligible r then 2D/p>P^(W−.5); PNT upper bound on r≤2D/p is O_W(D/(p log P)); sum 1/p≪_W1. Each pair yields unique d. Thus primitive coefficient energy ≪_W1/D. Reduced fractions have circular spacing ≥1/(4D²); dual additive MV Thm1 gives squared norm on H consecutive integer heights O_W((H+D²)/D), also on even subset. Minkowski over dyads intersecting [P^W,P^B] costs no log: geometric sums of D^{-1/2}, D^{1/2} are O(P^{-W/2}), O(P^{B/2}). Therefore

    sum_{even N∈I}|V_P(N)|² ≪_W H/P^W + P^B.              (2)

For every fixed δ>0, (2), uniform E_P=o(1), C_P→μ_F imply ≤O_{W,B,δ}(H/P^W+P^B) even heights in any interval I of length H in K-band where |F(N)−μ_F|>δ. Choose Z(.818,.851), δ=.00005 (strictly smaller than ordinary mean minus cap). Every narrowly saturating sequence eventually lies in this exception set. On full narrow K-band H=O(P^1.6687) and K1−.818=.8507<.851, so O(P^.851) exceptions. For (.749,.809] the estimate instead O(H/P^.749+P^.809), useful for shorter H. This is sparse exceptions, not proof none exist. No effective global constants independently of BV/PNT.

## 6. Reproducibility and first unsupported estimate

Companion arith25-low-pair-staircase-20270101.py (executed, all tests passed) uses exact rational atanh enclosures for logs and 2500-cell integer-rounded rational endpoint Riemann sums (ψ decreasing; product bounded by using opposite endpoint for positive increasing hinge factor). 17,478 feasible random synthetic rational rows (4,707 active, 1,312 singleton stars, 1 triangle) and 22,092 actual finite prime-label rows (1,238 active), all checks passed. No executable Lean/lake. Finite scans are not proof of F or saturation.

First remaining target: uniform deterministic pointwise Z(.818,.851)>.00133214 with fixed positive margin, or show narrow-saturating heights cannot lie in its sparse exception set, optionally combining disjoint slabs while respecting (A). GM covers ordinary means at >2/15, BV+BT cover singleton-frequency terms only, MV covers height L2 variance, RS covers reciprocal integrals; none covers this pointwise lower. Still beyond ordinary BV. No claim of closure.

## 7. Coordinator addendum — transfer of the new double large sieve

The stronger primal+dual estimate in `harmonic01-double-large-sieve-20270101.md` (db1ed4727cf730967cf488c5ba75da927ed02bed) applies separately to the present nonnegative truncated hinge Z(.749,.809). Every participating prime exceeds P^.249, so its B_p is bounded uniformly, and B_p≪t_p as t_p>.249. The same singleton-frequency uniform o(1) thus applies, including on progressions N=M+hk, 1≤h≤P^A fixed A (delete d not coprime to h, a main-term loss O_A(P^(-.249)) since there are O_A(1) participating prime divisors of h). Every coefficient weight is at most .809−56/75<1/4, all reduced fractions have exactly the same Farey separation and unique d=pr. Consequently (3)–(5) of harmonic01 hold with Q=P^.809, with unchanged finite constants for the high-frequency part. The exact mean lower bound .00136068 gives a fixed discrepancy >.00002854 from .00133214; take δ=.000014. Nonnegative deletion preserves the necessary upper bound. Chebyshev therefore bounds all even nonzero polynomial heights with Z(.749,.809)≤.00133214 by O_A(H log²P/P + P^.618 log P) on any such progression (with constants also depending on fixed height-degree bound). The saturation application is conditional on F and the six-defect hypothesis, but the exceptional count as a statement about the actual Z is unconditional. For H≈P^(5/3), this is O(P^(2/3)log²P), a different statistic from harmonic01 X. It does not imply the intersection of their exceptional sets is empty. No new input on primes in large AP, no explicit numerical P0.
