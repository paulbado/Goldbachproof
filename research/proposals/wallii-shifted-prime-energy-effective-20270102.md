# Mur II — effective shifted-prime multiplicative energy: uniform sieve transfer completed
- **Author (lane):** ChatGPT sieve specialist, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC.
- **Source:** PR #121 head 7adcb2a8e52bcdaf23af43b725db8ba55c81870c; prior note wallii-shifted-prime-energy-20270102.md.
- **Base commit (main):** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** unconditional paper proof with explicit finite constants, including the formerly unverified uniform two-form sieve transfer. Not yet formalized in Lean. Not pointwise M2/M3 closure.
- **Bibliography/dependencies:** elementary CRT, Möbius inversion, binomial theorem, harmonic sums and Hölder. Primary proof template for the sieve algebra: Kevin Ford, *Sieve Methods Lecture Notes*, Spring 2023, §4 p.43, https://ford126.web.illinois.edu/sieve2023.pdf#page=43 (Ford's g equals h here; Ford's h equals 1/k here). Steve Lester, *The Selberg Sieve: Lecture 2*, Thm 1.1 p.1, proof template and coefficient constraint, https://www.math.tau.ac.il/~rudnick/courses/sieves2015/SelbergSieve_lecture_2.pdf#page=1 . Both retrieved and checked; below is a self-contained derivation not relying on a black-box two-form theorem. Existing candidate Tao–Teräväinen Lemma 3.2 no longer needed for this transfer.

## Theorem (uniform two-form upper bound)
For positive coprime integers r,s, r≠s, an integer N>0, any real interval J of length L≤X with X>1, let B be the number of integers x∈J for which N−rx and N−sx are positive primes. Define D=Nrs|r−s|>0 and F(n)=∏_{p|n,p>2}(p−1)/(p−2). Then

    B ≤ 4688 F(D) X/(log X)^2.

No estimate on coefficients in relation to X or J is needed. In particular this applies uniformly even when the admissible intersection interval is very short or empty, and to reflected forms.

### Selberg algebra and remainder
Put z=X^(1/3), consider odd primes p≤z, and let ν(p) count roots of (N−rx)(N−sx)=0 modulo p. If either form is identically zero mod such a p, a prime pair must have one of the outputs equal p, giving at most two x (one per form, since r,s positive), and the desired bound is immediate. Otherwise gcd(r,s)=1 implies at least one invertible coefficient at each p, and ν(p)∈{1,2}. If p∤D then both roots exist and are distinct (their equality would force p|N(r−s)), hence ν(p)=2. D may include primes with ν=2, which only weakens F(D). For squarefree d supported on these primes, ν(d)=∏ν(p) by CRT. Write h(d)=ν(d)/d, k(d)=∏_{p|d}(1/h(p)−1)>0, with h(1)=k(1)=1. Let S be the divisor-closed family of such d≤z and G=∑_{d∈S}1/k(d).

Set t_d=μ(d)/(G k(d)); define λ_d h(d)=∑_{u∈S,d|u}μ(u/d)t_u. Then λ_1=1. Möbius inversion on the finite divisor-closed S gives ∑_{d∈S,a|d}h(d)λ_d=t_a. Since h([d,e])=h(d)h(e)/h((d,e)) and 1/h((d,e))=∑_{a|(d,e)}k(a),

    Q=∑_{d,e∈S} λ_d λ_e h([d,e]) =∑_{a∈S}k(a)t_a²=1/G.

Also, with u=dm coprime d,m,

    |λ_d|=(h(d)k(d)G)^−1∑_{m≤z/d,(m,d)=1, m supported}1/k(m) ≤ 1.

Indeed 1/(h(d)k(d))=∑_{e|d}1/k(e); G contains all distinct em≤z for such e,m, since (e,m)=1 and e≤d. With λ_d=0 elsewhere, every integer x avoiding the chosen residue roots contributes exactly 1 to the nonnegative squared sieve weight (∑_{d∈S,d | (N−rx)(N−sx)}λ_d)^2. CRT counts each term over J as L h([d,e])+R_[d,e] with |R_b|≤ν(b), because each of ν(b) residue classes has count differing from L/b by at most 1. Thus sifted cardinality ≤X/G + R, where

    R ≤ ∑_{d,e∈S}ν([d,e]) ≤ (∑_{d≤z}τ(d))² ≤ z²(1+log z)².

Last inequality follows by counting divisor pairs ab≤z. Any prime pair not surviving has at least one output prime≤z, contributing at most 2z via injectivity of both forms.

### Arithmetic lower bound for G
Let y=z^(1/8)>1 and W=∏_{3≤p≤y}(1+1/k(p)). The independent inclusion law on squarefree products of these primes weights d by 1/(W k(d)); inclusion probability for p is ν(p)/p. Hence

    E log d =∑_{3≤p≤y}ν(p)log p/p ≤ 4 log y = (1/2) log z.

For the inequality, ∑_{p≤y} log p floor(y/p) ≤ log(floor(y)!) ≤ y log y, and floor(y/p)≥y/(2p), so ∑ log p/p≤2 log y. Markov implies at least half the mass lies at d≤z, and all these d belong to S. Therefore G≥W/2. Now W=∏_{3≤p≤y}(1−ν(p)/p)^−1. Generic ν=2 factor dominates (1−1/p)^−2; replacing it by ν=1 loses only the ratio (p−1)/(p−2). All loss primes divide D. Since ∏_{p≤y}(1−1/p)^−1≥∑_{n≤y}1/n≥log y and omitting p=2 loses at most factor 2, W≥log²y/(4F(D)). Hence G≥log²z/(512F(D)).

With z=X^(1/3), main term ≤4608 F(D)X/log²X. For t=log X>0, remainder plus small outputs, after multiplication by t²/X, is at most

    e^(−t/3) t²(1+t/3)^2 + 2 t² e^(−2t/3) < 80,

using max_{t≥0}t^j e^(−at)=(j/(ae))^j separately for j=2,3,4. This proves the claimed finite bound, with room also for the inadmissible case B≤2 (the minimum of X/log²X is e²/4).

## Explicit completion of the shifted-prime energy
Fix P≥5 prime, 0<ε≤1/3, and even N with P^(5/3)≤N≤P^(2−ε). Set A={N−ℓ: ℓ odd prime≤P}, m=|A|. E*=#{(a,b,c,d)∈A^4: ab=cd, {a,b}≠{c,d} as multisets}. Let

    Cε=18752/ε²,
    A6=∏_{p>2}(1+((1+1/(p−2))^6−1)/p) ≤ exp(63/2).

Then the finite estimate

    E* ≤ (64 e/log 2) Cε² A6 (N/φ(N))² P³/(N log³P)

holds uniformly. To prove it, use the prior exact parametrization by a rectangle rx,sx,ry,sy with gcd(r,s)=1, r≠s,x≠y, transposing and extracting gcd(x,y) if needed so M=max(r,s)≤sqrt N. There are at most two orientations. The actual intersection interval for x,y has length ≤X=P/M≥P^(ε/2)>1. With d=|r−s|≥1, M≥(N−P)/P and d≤PM/(N−P). Both linear forms on that interval must be prime. The theorem above bounds the number of possible x by

    Cε F(N)F(r)F(s)F(d) P/(M log²P),

since F(D)≤F(N)F(r)F(s)F(d) and log X≥ε log P/2. Use its square for (x,y), which only overcounts by allowing equality. In each dyad T≤M<2T (T positive power of 2), d≤D_T=floor(2PT/(N−P)), and d<M. The positive divisor expansion gives ∑_{n≤Y}F(n)^6≤A6 Y, because the Euler product converges absolutely: (1+u)^6−1≤63u for 0≤u≤1 and ∑_{n≥3 odd}1/(n(n−2))=1/2. Hölder over pairs (M,d) yields

    ∑ F(M)^2F(M−d)^2F(d)^2 ≤ 2 A6 T D_T;

indeed the three sixth-power sums respectively ≤2A6 T D_T, 2A6 T D_T, A6 T D_T (for the second fix d and shift M; terms M−d≤0 excluded). Including two orientations and two orderings of r,s costs factor 4, so each dyad contributes at most

    16 Cε² A6 F(N)^2 P³/[(N−P) log^4 P].

There are at most 2 log P/log 2 dyads, N−P≥N/2, and F(N)≤exp(1/2) N/φ(N), from local ratio (p−1)^2/[p(p−2)]=1+1/[p(p−2)] and the same odd telescoping sum. This proves the stated bound and closes the preceding analytic transfer. Constants intentionally crude; no unverified distribution theorem or asymptotic threshold required.

## Consequence and limits
For rational t>0, write R(t)=#{(a,c)∈A²:a/c=t}. Exact E*=∑_{t≠1}R(t)(R(t)−1). Thus at most E* ordered pairs of distinct elements have nonunique ratio, and the proportion is ≪ε (N/φ(N))² P/(N log P)=o(1) uniformly in the sector, using PNT and the elementary n/φ(n)≪δ n^δ (small primes fixed; p large gives p/(p−1)≤p^δ). On one dyadic ratio band the extra log saving remains. This controls actual cofactor rectangles, not hypothetical pseudo-rows. No proof that BadFamily forces more than this many repeated ratios; almost-Sidon at pair level does NOT imply no such row family. Strict Sidon false: at P=10007,N=5262242,

    (N−4283)(N−5003)=(N−41)(N−9241)=27642347115201,

with four distinct prime labels. Tests on 100 cases using rational arithmetic verified the exact Möbius inversion, λ bound, quadratic form, CRT remainder, sifted bound, and fixed-divisor handling (90 admissible, 10 inadmissible, 1076 divisor coefficients, 32 prime-pair outputs). These tests are finite checks only. No Lean executable used by this lane; analytic proof is not kernel-verified.

**First remaining lock:** find a quantitative saturation-dependent lower bound forcing enough actual rectangles/repeated ratios, or use a complementary genuine high-high incidence inequality. The former conditional energy estimate is now unconditional, but no contradiction to Mur II follows. No paid calls/reruns, no workflow change.
