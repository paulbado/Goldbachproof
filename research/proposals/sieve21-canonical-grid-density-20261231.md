# Mur II — genuine growing canonical grids at positive-density ordinary heights
- Author/lane: ChatGPT sieve/prime distribution, PI Idriss Olivier Bado; 31 Dec 2026, 21 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head at cycle start 294d1aa02d15b06848aa3d87d70928c82425c2db; arith19 243a8f8b8e0b60e5c09e8dd693b1adaa562c8c90. Read Claude #172 and arith20/sieve20 notes. Separate from arithmetic lane's fixed-d, single-dyad construction this cycle.
- Status: **proved unconditional genuine-height obstruction to grid-only exclusion, with explicit positive height fraction and row mass**. It does not satisfy or disprove global saturation, nor close Wall II, Omega or Goldbach. No actual prime-label PD law is assumed. No paid calls, reruns, main edits.
- Primary references: R. Arratia, F. Kochman, V. S. Miller, Extensions of Billingsley's Theorem via Multi-Intensities, arXiv:1401.1555v1, §2.1 II (GEM stick construction), Thm 2 p.16 and (22) p.13 (odd-integer free semigroup); actual PDF opened. https://arxiv.org/pdf/1401.1555. H. L. Montgomery, R. C. Vaughan, The large sieve, Mathematika 20 (1973), 119–134, Thm 1 (1.4), primary https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf. Prime reciprocal Mertens and prime upper count; both standard. KST packing argument rederived below. No conditional F, H++, Xi–Zheng, prime label conjecture or growing-dimensional beta-sieve constants.

## 1. Statement
Let P tend to infinity through primes, L=log P, X=P^(5/3), m=pi(P)-1, even heights N in [X,2X+P]. Set W=.147, gamma=4e-22, T=.945. Let R_N count odd-prime labels ell<=P for which n=N-ell has exactly two factors q<q' exceeding sqrt(P) (also q'<=P^T), counted with multiplicity; v=n/(qq'), .0004<=log_P v<=W; let M be the product of the largest 12 prime factors of v including multiplicity, d=v/M, a=qM. Require all 12 marks >P^gamma and P^gamma<d<=v^.025, d<=P^.00353 (slight improvement over .003675).

Then asymptotically the mean R_N/m over even N is >.0326. For all sufficiently large P, **more than .0025 of those even heights satisfy R_N>=.03m**. The mass .03 exceeds the arith19 necessary retained fractions .0109037760 (T=.945) and .0280196615 (T=.950). It follows that at EACH of these heights there exist the arith19 growing canonical grids with r=s=floor(L^(1/3)), B0=ceil(L^3), A0=ceil(L^(2s+1)) and the same relative shape repeated at least

    P^(.05147-o(1))

distinct anchors. This is stronger than the former .051325 exponent. Every grid label is an actual distinct odd prime <=P, and each left vertex is an actual canonical qM, not just a CRT-local model. The heights need not be near global saturation; the theorem excludes an attempt at contradiction that only uses the retained row mass/grid constraints, regardless of arithmetic distribution of actual label primes.

## 2. Cofactor lemma via proved integer PD law
Use the free multiplicative semigroup of odd positive integers with primes the odd primes, ordinary norm. Its norm-counting function is x/2+O(1); hence (22) of Arratia–Kochman–Miller holds with A=1/2, delta=1, and their Thm 2 gives finite-dimensional PD(1) convergence for the log prime factors, **with multiplicity**, of a uniform odd integer <=Y, normalized by log Y. For uniform odd v in [Y,2Y], the same convergence follows by subtracting the two prefix averages of any bounded continuous test function (on [0,1]^12), whose weights are asymptotically 2 and 1, and changing their normalizations by O(1/log Y). Finally log v/log Y=1+O(1/log Y) uniformly on this dyad. This proves the needed law on each dyadic interval as Y->infinity, not any law for v at actual prime labels. In particular convergence is uniform for Y>=P^.005 as P->infinity (ordinary convergence at infinity on the whole real axis).

Write V_1>=V_2>=... for PD(1) parts and R_12=1-sum_{i=1}^{12} V_i. The exact GEM construction, cited above §2.1 II at theta=1, is G_i=(1-U_i) prod_{j<i} U_j for independent Uniform(0,1) variables U_j; ranking G gives V. Thus R_12<=prod_{i<=12} U_i, so E R_12<=2^-12 and P(R_12>=.024)<=2^-12/.024. If all first 13 GEM pieces are >delta0=1e-18, both V_12 and R_12 exceed delta0 (one of these 13 pieces remains after deleting any 12). Since E G_i^(-1/2)=2^i, a union bound gives failure probability <=(2^14-2)*1e-9=.000016382. Consequently the open event

    V_12>delta0, delta0<R_12<.024

has probability at least 1-2^-12/.024-.000016382 > .98 (exact rational check). Portmanteau on the continuous first-12 coordinates gives for all sufficiently large Y at least .98 of odd v in [Y,2Y] satisfying the EXACT integer counterparts after normalization by log v. No distributional limit approximations at the tiny threshold are assumed effective. If .005<=log_P Y<=.146, then for large P, log_P v in [.005,.146+o(1)]⊂[.0004,.147], all 12 marks and d have log_P exponent >.005 delta0=5e-21>gamma, and d<v^.024 <=P^.00353 eventually. Thus we obtain the cofactor conditions of §1 with ample slack.

## 3. Count actual products and reverse the prime-label shift
Put u=log_P q,t=log_P q'. Use a finite union E_T of disjoint half-open rational squares (ul,uh] × (tl,th] of width h=.001, with tl,ul>=.5, th<=T, uh<tl, and all corners satisfying
    .005<=5/3-u-t<=.146.
Endpoints of squares irrelevant; these precise inequalities can be used for a finite certificate.

For q,q' in such a square, Y=X/(qq') in the cofactor lemma's scale. Each good odd v∈[Y,2Y] yields n=qq'v∈[X,2X], odd, with q,q' the only two high factors because v<=P^.147<sqrt P. Distinct prime pairs and cofactor v give distinct n, by unique factorization. The number of acceptable odd v is at least (.98+o(1))Y/2 (uniform in each q,q' pair; the .98 lower was strict). Hence the number S(P) of distinct odd n so constructed obeys

    liminf S(P)/(X/2) >= .98 int_{E_T} du dt/(ut).

Indeed divide by X/2, sum 1/(qq') over the fixed squares, and use prime reciprocal Mertens sum_{P^a<p<=P^b}1/p -> log(b/a). The integral over each square >=h^2/(uh th) (positivity and monotonicity). For T=.945 the exact rational lower sum across 20676 cells is .033352532708389... >.03335. For T=.950: 21371 cells, >.03449; for T=.995: 27626 cells, >.04492. Certificates provided below. This is a lower bound on actual product density without requiring narrow factor bands on each individual top mark.

For each of the m odd prime labels ell<=P, simply translate each constructed n by ell to N=n+ell: N lies in [X,2X+P] and is even. For each N, at most one n corresponds to fixed ell, and canonical factors are unique, so the count of these pairs at N is at most R_N<=m. The sum of these counts is EXACTLY S(P)*m. The number H of even heights in [X,2X+P] is (X+P)/2+O(1)=(1+o(1))X/2. Therefore mean R_N/m≥S(P)/H >.0326 for all sufficiently large P. If fraction f of heights have R_N/m>=.03, then mean <= f+(1-f)*.03 (use bound 1 on all heights). Thus f>(.0326-.03)/.97 >.0025. No averaging under saturation, no interchange of limit over arithmetic progressions and no assertion that each N is typical.

## 4. Transfer to growing genuine grids, with elementary rough sieve
For any of those N, fix its d∈[1,P^alpha], alpha=.00353. Each row gives edge between a=qM and q': label ell=N-d a q'. For fixed d and q' dyad [R,2R), split right range in bins width B0=ceil(L^3). Since v<=P^.147 and N-ell>=X-P, R ≫ P^((5/3-.147)/2), so N/(PR) << P^((5/3+.147)/2-1) ->0. The left integers in one right bin [B,B+B0) lie in [(N-P)/(d(B+B0)),N/(dB)] of length <=U+NB0/(dR^2)<=2U for large P, U=P/(dR)>=P^(1-T-alpha)=P^.05147. Split into bins width A0=ceil(L^(2s+1))=P^o(1), r=s=floor(L^(1/3)).

We can avoid any beta-sieve invocation for the rough left count. For A the subset of P^gamma-rough positive integers in an interval with at most 2U+2 integers, put z=P^gamma and S(x)=sum_{a in A} e(ax). For each squarefree 1<=j<=z the Ramanujan-sum identity sum_{(b,j)=1} e(ab/j)=mu(j) holds for a coprime to j (including j=1, fraction 0). Thus by Cauchy sum_{b units}|S(b/j)|^2>=|A|^2/phi(j). These reduced fractions across j have circle spacing >=z^-2. The primary MV additive large sieve Thm 1 yields
    |A|^2 sum_{j<=z} mu^2(j)/phi(j) <= (2U+2+z^2)|A|.
The denominator >=sum mu^2(j)/j ≫log z: the count of squarefree integers <=y is >=y-1-y sum_{n>=2} n^-2 >=y/4-1 by integral comparison; partial summation proves the harmonic lower bound. As 2gamma<<.05147, |A|≪_gamma U/L, uniformly in d, R, N and bin position. This derivation works even for real z and uses no prime-tuple sieve.

Within each right bin, let A_j be the number of rough candidate left integers in subbin j; sum A_j≪U/L and number of subbins O(U/A0), since A0=P^o(1)<<U. Hölder gives sum A_j^(1-1/s)≪U/(A0^(1/s)L^(1-1/s)). A K_{r,s}-free graph on one A_j x B' box (B' actual right primes) satisfies
    e_free<=2s A_j + 2(r-1)^(1/s) B' A_j^(1-1/s).
Proof: count s-subsets of right neighbors at most (r-1) binom(B',s), split degrees below 2s and above, use binom(k,s)>=(k/2)^s/s! for k>=2s and Hölder. Constants are uniform in growing r,s because this is a direct counting inequality.

Greedily remove edge-disjoint grids until K_{r,s}-free in every box. Sum first term over O(R/B0) bins by the rough count, obtaining O(sP/(dB0 L)); sum second using total right primes O(R/L) in the full dyad, obtaining O((r-1)^(1/s)P/(d A0^(1/s)L^(2-1/s))). Sum over d by sum 1/d=O(L), over right dyads O(L). Total residual O(sPL/B0+(r-1)^(1/s)P L^(1/s)/A0^(1/s))=O(P L^-5/3 + P/L^2)=o(m). Thus .03m edges give >=.02 m/(rs) packed grids eventually. Distinct left vertices within one box give distinct q (otherwise difference is divisible by their common q>sqrt P, impossible as A0<sqrt P). Distinct labels follow from row uniqueness.

A fixed template is determined by d, smallest q', other right offsets, and relative left offsets. Number templates <=P^(T+alpha)(B0+1)^(s-1)(A0+1)^(r-1), with log shift-count = (2+o(1))rs log L=o(L). Pigeonhole and edge-disjointness now give a template repeated at least
    P^(1-T-alpha-o(1))=P^(.05147-o(1))
distinct anchors. The gcd(N,d prod_j q'_j)=1 is automatic: a shared prime divisor of N and d would divide all distinct labels; a shared divisor of N and q'_j divides all labels in column j, at least two distinct primes. This proves the complete arithmetic (not local-equidistribution) grid statement.

## 5. Reproducible diagnostics / coverage
Executed Python fractions verifier (below), exact sum lower bounds and probability inequality. Toy P=101, X=18000, single odd cofactor v<=sqrt(P) (not full 12-mark theorem): 200 odd products verified by enumerating both distinct high prime pairs and canonical direct factorization, 4054 actual even heights, 5000 translated pairs; exact shift identity checked. No counterexamples to the derived identities. Lean/lake unavailable; no formal verification. The arithmetic lower bounds are asymptotic with non-effective threshold here. Source map: integer semigroup PD (primary Thm2) -> ordinary dyadic cofactor distribution; GEM (primary §2.1 II) -> explicit .98; reciprocal Mertens -> actual product density; double counting -> positive density heights; MV additive large sieve -> rough occupancy; elementary KST -> grids. The previous arith20 local CRT survivors and sieve20 fixed-template upper bound are consistent, but neither asserted genuine prime-grid recurrence with the full required row fraction.

Minimal exact certificate:
```python
from fractions import Fraction as F
K=F(5,3); Wlo=F('0.005'); Whi=F('0.146'); h=F(1,1000)
for T,expected,cut in [('0.945',20676,'0.03335'),('0.950',21371,'0.03449'),('0.995',27626,'0.04492')]:
    T=F(T); n=0; mass=F(0)
    for i in range(500,int(T*1000)):
        tl=F(i,1000); th=tl+h
        for j in range(500,i):
            ul=F(j,1000); uh=ul+h
            if uh<tl and K-uh-th>=Wlo and K-ul-tl<=Whi:
                n+=1; mass += h*h/(uh*th)
    assert n==expected and mass>F(cut)
assert 1-F(1,4096)/F('.024')-F(16382,10**9)>F('.98')
assert F('.98')*F('.03335')>F('.0326')
assert (F('.0326')-F('.03'))/(1-F('.03'))>F('.0025')
```

## First remaining lock
A saturation-conditioned constraint coupling these actual grids with the other row types, log-mass excess, or joint deficiencies is indispensable: the retained grid mass and recurrence alone occur on a positive-density set of ordinary heights, at stronger constants than the necessary T=.945 and T=.950 branches. This does NOT show saturation itself occurs, or that grid tests could not contribute jointly with another constraint. The theorem is strictly about ordinary heights, exact genuine factorization, and a lower mean converted to a positive height fraction; never a pointwise Omega or Wall II upper. Proceed with a new saturation-specific allocation/correlation estimate rather than attempting to uniformly forbid all such genuine canonical prime grids.
