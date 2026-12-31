# Mur II: first soft canonical prefix event, beyond exact largest-factor dominance

- Author: ChatGPT coordinator / sieve and harmonic transfer, PI Idriss Olivier Bado; 2026-12-31 UTC.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sources ff0f3f183bee13d79ba4b431da70e12fa5535d0a (three largest factors, general fixed-number extension), e26ab7d3ccd7722903e05eb4ded2bcd429866daa, 546c4e6da441d5abd3f2254544c60acfcf23e1c7 (uniform singular harmonic identity), 0ca9e9b5043e391d273c3d6d1138595bfe5a33c7 (short-residual marked theorem, audit pending).
- Status: proved deterministic disjointness and harmonic reference lower bound, exact numerical conditional envelope improvement under the inherited fixed-number marked theorem. The smoothness is used ONLY for the reference BV complement. Not an asymptotic smoothness theorem about actual prime-labelled rows.

## New event
Use earlier s slabs [a,b], Klo=5/3, Khi=1.68, Wmax=Khi-a, Rmax=Klo-b-.01. Write x1>x2>x3>x4>=.015 for exponents of four distinct cofactor primes, all <.5, Uj=sum first j. Require .182<=U4<=Rmax and both U2+x2<=Wmax and U3+x3<=Wmax. At a>=1.364 also x1<=.182. At a<1.364 require a nontrivial partition of four marks into sums X,Y assigned to q,r, with 1.364-a<=X<=.99-b/2, .682-a/2<=Y<=.308. These imply the same fixed group exponent hypotheses in ff0f3f1: when t>=.682 all four marks can be grouped with q; when t<.682 use any deterministic eligible partition, and residual length >=.01.

Two disjoint classes of FOUR-largest-factor tuples:
- exact: U4+x4>Wmax. The cofactor after dividing all four marks is strictly smaller than p4, so the marks must be the first four largest factors counted with multiplicity.
- soft: U4+x4<=Wmax BUT U4+(5/4)x4>Wmax, AND the remaining integer has no prime factor >=p4 (in particular no repeated large factor). Its exponent need not be <x4.

The second condition is deliberately imposed on the actual cofactor (no probabilistic independence); uniqueness follows because the four primes must be the four largest factors with strict inequality to all remaining primes. The first two prefix inequalities rule out earlier exact two- and three-largest crossing classes, since these would require the very same top two/three marks and the opposite strict inequalities. The largest-mark bound rules out the old single mark when it is used. Soft/exact classes cannot overlap. Cell boundaries partitioned deterministically; all comparisons taken on full closed cells to certify margins.

## Reference harmonic lower bound
Use the normalized harmonic reference from 546c4e6, weight S(N) 1_(v,N)=1 F(v)/v, F(v)=prod_{p>2,p|v}(p-1)/(p-2). Its cumulative sum to Y is log Y+O((1+log log P)^3), uniformly for every Y>=1. For fixed distinct marked primes d=p1*p2*p3*p4 with pi>=P^.015 and (d,N)=1, harmonic weight of v=d*n factors as 1/d times weight of n with relative factor 1+O(P^(-.015)), EVEN if gcd(n,d)>1 because every large-prime factor in F is 1+O(P^(-.015)). Endpoint sums in n are uniform in d; summing reciprocal prime masses and applying Mertens gives the full tuple fraction H_R=integral_R prod dx_i/x_i on a fixed cofactor exponent interval with positive residual margin. This is a statement about the reference measure; the actual arithmetic count is upper bounded by the marked theorem, not asserted equal.

For soft tuple cells, remove residuals having any extra prime p>=p4. Extra prime equal to one of the four marks has reciprocal weight O(P^(-.015)) relative to the tuple. For any other offending prime its exponent y has x4<=y<=Wmax-U4<rho*x4, rho=5/4. Split off this prime too and use the SAME harmonic cumulative identity; the (up to) five-mark correlation is supported on total exponent <= w. In a fixed w band its normalized density of violations is bounded by
    integral_R prod dx_i/x_i * integral_{x4}^{rho*x4} dy/y = H_R log rho.
To see the endpoint detail, first approximate the region with rectangular cells, discard a width epsilon corridor at the tuple sum boundary using the uniform cumulative discrepancy O((log log P)^3/log P); then epsilon ->0. The integrand is bounded because all marks and y>=.015. The compact strict lower margin .01 is required only for the ORIGINAL four tuple reference, not the five-mark error. Excluded divisors of N have o(1) reciprocal mass. The extra prime union bound also covers any multiple violations without requiring independence. Thus the genuine soft canonical reference fraction H_soft >= (1-log(5/4))*H_R in each slab. For exact cells H_exact=H_R.

Compare Bharadwaj–Rodgers arXiv:2402.11884 p.6 Lemma 8 and formula (7); their factorial simplex formula for well-distributed sequences gives the same geometric integral. It does not imply uniform moving-target row smoothness; the explicit harmonic calculation above is used instead.

## Arithmetic transfer
Drop smoothness in the actual count to obtain an upper bound from the inherited fixed-number short-residual marked theorem with four marks (same dyad support loss O(1/log P), fixed finite divisor-function coefficient bound, identical grouped exponents, W>=.01). Summing the marked theorem over cells bounds actual contribution by D(s)*H_R. BV on complements uses harmonic reference, hence with E=2/(s+.5-K) the EXACT class contribution to pure-BV subtraction is (E-D)*H_R, and the SOFT class contribution at least (E*(1-log(5/4))-D)*H_R. Only activate soft cells in slabs where this last coefficient is nonnegative; there is no subtraction on other slabs. Use E_min(b,Klo) and D_max(b) in each slab. Because all events are disjoint, this does not double count the prior exact mark gain. This derivation can generalize to any fixed h with soft final prefix and disjoint earlier exact prefixes, but future prefixes must be made disjoint also from soft event before adding.

## Exact numerical certificate
Q=500, 4-dimensional rational grid, sorted distinct coordinate cells. Valid last-coordinate intervals merged over 14 group assignments. Exact reference integrals lower bounded by reciprocal products rounded down; log rho upper bounded by atanh series with rational remainder. Soft region uses U4+x4 <=Wmax at the UPPER corner and U4+rho*x4>Wmax at LOWER corner. First tried rho=1.1 at this coarse grid: no soft cells (strict corner loss), hence no new soft gain. New rho=1.25 yields positive masses, without changing exact region.

Exact I-band additions to weighted pure BV subtraction:
- 4881993/1250000000 = .0039055944 (exact four).
- 6908533/10000000000 = .0006908533 (soft four).
Total with previous .41773879385 = .42233524155.
Separate low-s strip [1.181,1.291] additions .05718566955 and .01228729295, total 1.66139471495 with prior 1.59192175245.
These are against the pure BV baseline, NOT against the actual combined cost. They are not added to the adaptive cap29.5/31 certificate (different K/s partition; no double counting). Exact companion assertions and finite uniqueness diagnostics. No Lean executable.

## First remaining lock
Full analytic review of the inherited short-residual theorem and the four-factor grouping extension; combine adaptive prefix events with actual integrated remaining pointwise constraints, then complementary bands and joint deficits. The extra gain is mathematically small but soft-reference transfer was not present in earlier exact largest-factor events. It does not independently establish V_(16,rest)^+<=.296, effective threshold, Omega, Mur II or Goldbach. No paid API, rerun, main/workflow changes.

Verifier commit 9e4a2a4ada224cb7a3519ed2be894bb7a8bfe397; 4914 finite positive first-crossing diagnostics.
