# Wall II — adaptive short-progression terminal sieve, global hyperbola sieve, and rank-cut obstruction

- **Author (lane):** ChatGPT coordinator for PI Idriss Olivier Bado; harmonic/transfer, sieve and arithmetic lanes worked separately; coordinator audited the hypotheses and derivations.
- **Date:** 2027-01-01 UTC.
- **Base commits:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 b815d418d9e24b914f1c1971c8f2a22ae1c9cd6f; first Lean commit 492112ef21539ad0fbff3216ae8970663f912f69. Issue #1 Claude audit at 12:39 confirmed the previous cycle, not these new results.
- **Task ID:** issue #1, Mur II, M2/M3 Lean-first.
- **Status:** unconditional asymptotic paper estimates and a quantified negative result (proofs below); not a formal proof of the analytic estimates, no effective starting threshold and no pointwise closure. Finite algebra in M23HyperbolaSieve.lean is distinct and subject to its own CI.
- **Assumptions:** PNT, Mertens, Montgomery–Vaughan 1973 Thms 1 and 2; Koukoulopoulos 2015 Thm 1.2 for §2 only, ordinary BV for its strongest variant; classical second-derivative and discrepancy bounds for §3. No EH, F, model-dependent premise or unverified new preprint.
- **Dependencies:** wallii-global-moving-badfamily-exception-20270101.md §§1–4,6,12 (parent all-row mass, Selberg diagonalization, uniform harmonic cofactor average, sparse collision/fallback); wallii-shaik-transfer-integrated-terminal-20270101.md §1 (previous exponent .5892).

## Statement

For every fixed ζ>0,
    #{even N≤X : ∃ prime P, P^(5/3)≤N≤P², BadFamily(P,N)}
      = O_ζ(X^(2839/5000+ζ)),       2839/5000 = .5678.
A second proof with short-AP averaging but without the additional ordinary BV low-band bound gives .569+ζ. A separate global integer-lattice proof using neither short-AP BV nor ordinary BV gives .5844+ζ (or .5833+ζ if ordinary BV is used only for the low band). These are estimates of actual BadFamily heights with moving P, NOT Goldbach exceptional counts or emptiness of the bad-family set.

The arithmetic lane proves that all necessary rank cuts by themselves have exactly the same asymptotic count H/(2 log P) as the last rank cut in I⊂[P^(5/3),2P^(5/3)], length H≍P^(5/3). This is a genuine barrier to amplifying marginal rank-cut frequency, not a counterexample to Williamson or to the joint smoothness condition.

## 1. Transfer dictionary and common core

Use the parent's dyadic Y≤P≤2Y, L=log Y, I={odd prime i≤Y}, m=|I|~Y/L, K=log_Y N, K_P=log_P N. Fix a band [a,b]⊂[5/3,2) for K_P and ε=2−b; thus a≤K≤b+O(1/L), uniformly. Set η>0, U=Y^η, Q=Y^(1−η); always 2η<ε, so Q²>N eventually. C_N(q)=#{i∈I:q|N−i}. Each row has at most one terminal q∈(Q,2Y). Under BadFamily the first-power normalized log mass is ≥K−o(1) (parent's repeated-power estimate). The middle expected mass is 1−2η+o(1). BT gives low band ≤2η/(1−η)+o(1); ordinary BV instead gives η+o(1) by summing max over reduced classes up to U (U≤Y^.03), and q|N contributes O(1/m). The discrepancy
    Z(N)=Σ_(U<q≤Q)(log q/L)(C_N(q)/m−1/q)
is therefore ≥K−1−2η²/(1−η)−B−o(1) using BT, or ≥K−1+η−B−o(1) using BV-low, where B is an upper bound on the weighted terminal mass.

For every even N in the band, all error bounds for the terminal mass below are uniform in N, *before* invoking BadFamily. For a fixed positive lower bound on Z on the alleged bad set the parent's sparse collision estimate gives |E_Y|≪Y^(1−2η), since A_s≪L Y^(−η), D0≪Q/L and the off-diagonal log-weighted difference product is ≤3. This counts distinct heights, not the pairs (P,N). Summation over dyadic Y≤X^(1/a) gives X^((1−2η)/a) on that band. For K_P≥177/100, parent's fixed moduli (2Y,4Y] argument gives O(X^(100/177) log²X), incl. N=P². This suffices for both short-AP exponents below.

## 2. Harmonic/transfer lane: short intervals, with adaptive level

### 2.1 Primary theorem and enlargement — no distribution at an individual center assumed

D. Koukoulopoulos, *Primes in short arithmetic progressions*, Oct 19 2015, pp. 1,3, Theorem 1.2. Primary PDF https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf . For log-prime discrepancy E(y,h;d)=max_(r,d)=1 |Σ_(y<p≤y+h,p≡r mod d) log p−h/φ(d)|, the theorem gives
    ∫_x^(2x) Σ_(d≤D) E(y,h;d)dy ≪_(u,A) hx/(log x)^A
provided h=x^θ, 1/6+2u≤θ≤1/2, D²≤h/x^(1/6+u), for fixed u∈(0,1/3], arbitrary A≥1. This is the unconditional first branch of Thm 1.2, not the conditional density hypothesis in Thm 1.1. The proof is in §4 of the cited paper. Note carefully that it integrates over y and maximizes only over reduced residue classes, not over h.

Write terminal pairs as (j,q) with j=(N−i)/q and
    A0=(N−Y)/(2Y)≤j≤B0=N/Q.
Discard i|N and i≤max z at cost O(log N+max z)=o(m), since terminal q unique. Then (j,N)=1. Prime q lies in [(N−Y)/j,N/j]; let t_j=N/j. Bin t_j in geometric bins x≤t_j<(1+δ)x spanning [Q,3Y], fixed δ>0. Set H=xY/N, h=(1+2δ)H, a_j=(N−Y)/j. For every y∈[a_j−δH,a_j] (aside from a measure-zero endpoint), original q interval is contained in (y,y+h]. Indeed width Y/j≤(1+δ)H. Each y-range lies in [x/2,2x] eventually. Within a bin neighboring a_j have spacing ≥x²/(8N), by exact difference (N−Y)/(j(j+1)) and j≤N/x. Consequently no y belongs to more than 1+8δY/x of these ranges. This is the quantitative transfer from a continuous integrated theorem to our discrete cofactor centers; no pointwise short-interval assertion is invoked.

For each bin set z=Y^σ_x; λ are Selberg weights at level z for the single form N−jq among already prime q. For r prime not dividing Nj, congruence q≡N/j (mod r) is reduced, density g(r)=1/(r−1); if r|Nj the density is zero (gcd(j,N)=1, q≫z). In particular g(2)=0. Use weights on squarefree d coprime to Nj. The main quadratic form is minimized to 1/G_M(z), M=Nj, where h_r=g(r)/(1−g(r))=1/(r−2) for r∤M, zero otherwise, G=Σ_(d≤z)μ²(d)∏h_r. The parent diagonalization also gives |λ_d|≤1 (multiplying j coprime to d by all divisors of d maps into the sum G). Uniform lower bound
    G_M(z) ≥ c_M(log z−O(1)),  c_M=∏_(r|M)(1−1/r)∏_(r∤M)(r−1)²/[r(r−2)].
Proof: relative to M=2, deleting Bernoulli inclusion of primes dividing M cannot decrease the probability that the product is ≤z; normalizing gives G_M/G_2≥∏_(2<r≤z,r|M)(r−2)/(r−1)≥c_M/c_2. For G_2 convolve 1/n with Euler coefficients (1+X/(r−2))(1−X/r) at r>2 and 1−X/2 at 2. Absolute first logarithmic moment converges, coefficient sum c_2; elementary harmonic sum gives G_2=c_2 log z+O(1).

Expanding the upper-bound sieve square for prime q and weight log q (nonnegative), main term is h/G_M(z); error ≤Σ_(d≤z²)τ(d)^2 E(y,h;d). Uniform bin-integrated version with any log saving follows from Koukoulopoulos: for τ(d)^2≤L^B use its arbitrary A; for complement τ²≤τ⁴/L^B and elementary E≪h L/φ(d) since d<h. Only squarefree d occur, and Σ_(d≤D)μ²(d)τ(d)^4/φ(d)≪L^16 by the Euler product and Mertens. Thus the weighted integrate error is O_(A)(hx/L^A) after choosing B and the theorem's A sufficiently large. Apply on x/2 and x (same h). Average the upper bound over the y-range of length δH for each j. Summing all errors in a bin gives O_(δ,A)((1+8δY/x)hx/(δH L^A))=O_(δ,A)(Y/L^A). There are O_δ(L) bins; total error o(Y). No factor proportional to number of possible j is lost. All constants independent of N for fixed parameters; ineffective threshold may enter through prime distribution.

### 2.2 Adaptive level and exact margin

Let ω=ε−1/6, κ=δ=10^−6, u=κ/2, and η=cω. For ε∈[.23,1/3] we have ω∈[19/300,1/6]. Put v_x=log_Y(Y/x) and
    σ_x=(ω−κ−5v_x/6)/4.
Since −log_Y3≤v_x≤η, σ_x≥[(1−5c/6)ω−κ]/4> .013 for c≤.161; the largest z≪Y^.043, so discarded small prime labels are negligible. Also h≈xY/N, and uniformly
    (z²)²=Y^(ω−κ−5v_x/6) ≤ h/x^(1/6+u)
for all large Y: RHS ≫Y^(ω−5v_x/6−u(1−v_x)), and slack κ−u(1−v_x)≥κ/3 eventually. This also holds with x/2 as base. The exponent θ=log h/log x lies uniformly between 1/6+2u and 1/2 (h≲Y^(1/3), x≥Y^.973 for c=.161, plus O(1/L)); h>D. Thus every bin satisfies the primary theorem's hypotheses with the same u and arbitrary log-saving A.

Let v_j=log_Y j−(K−1); then v_x−v_j∈[0,log_Y(1+δ)]. Replacing 1/σ_x by 4/(ω−κ−5v_j/6) incurs O_δ(1/L) uniformly. By the parent's uniform cofactor harmonic average Σ_(A0≤j≤t,(j,N)=1)1/(j c_(Nj))=log(t/A0)+o(1) (uniform in t; exp(O(sqrt L))A0^−1/2 factor), Abel summation applies to this increasing function of v_j. Since h≤(1+2δ)Y/j, mL~Y, the weighted terminal mass has upper bound
    B(ε,c)=(1+2δ) 4∫_0^η dv/(ω−κ−5v/6)+o(1)
          =(1+2δ)(24/5) log[(ω−κ)/(ω−κ−5cω/6)]+o(1).
The actual v_j lower endpoint is −log_Y2+o(1/L), whose integral is O(1/L). This replaces a worst-terminal-level bound by an integral, not by an unproved average of individual AP errors.

Exact cap certificate: r=5cω/[6(ω−κ)]∈(0,1). Use −log(1−r)≤Σ_(j=1)^7 r^j/j+r^8/[8(1−r)], a rational upper bound (tail all denominators ≥8). For c=31/200=.155 it decreases with ω, worst at ω=19/300, where r=73625/569991 and B<.663875. Since η≤31/1200,
    2/3−2(31/1200)²/(1−31/1200)−.663875 > .0014.
Hence pointwise Z≥.001 on every bad height, using elementary BT low band. The parent transfers this to global exponent .569+ζ.

For c=161/1000=.161 use ordinary BV low band (§1). At ω=1/6, r=8750/65217 gives B<.691508 and
    2/3+161/6000−.691508 > .00199.
For f(ε)=1−ε+c(ε−1/6)−B(ε,c), derivative f'=−1+c−B', where
    B'=(1+2δ)(24/5) r'/(1−r),   r'=−(5c/6)κ/(ω−κ)².
The magnitude |B'| is maximal at ωmin (both factors decrease with ω), bounded above by 2173504347/11720819931500<.0002; thus f'<−.838. For band [a,b], ε=2−b and K≥a; the loss from replacing 2−ε with a is ≤b−a. With mesh≤.0002 and Y sufficiently large, Z≥.001 uniformly. This is the refined result. At limiting k=a=b:
    (1−2c(2−k−1/6))/k = 2c+(1−11c/3)/k,
which decreases for k≥5/3 since c<3/11. Its maximum equals 3/5−c/5, giving .569 or .5678 respectively. Fixed finite mesh may be chosen small enough for any ζ>0 by uniform continuity, as well as the discrepancy budget. Fallback above k=1.77 is strictly lower exponent. No limit transition gives a claim at ζ=0.

A simpler fixed-level option (initial harmonic derivation, useful cross-check) takes c=.142, δ=.0002, κ=.0001, ε∈[1/4,1/3], σ=((1−c)ω−κ)/4. Cap ≤(1+2δ)4cω/[(1−c)ω−κ], worst at ω=1/12, ≤.663197013. BT margin >.0023, yielding .5716+ζ. Exact constants and scalar exponent transfer are included in the initial Lean module; the adaptive variant improves it.

## 3. Independent coordinator/sieve lane: global two-dimensional integer-lattice estimate (no short-AP theorem)

Count all pairs (j,q) with integers A0≤j≤B0 and n1<jq≤n2, n1=N−floor Y−1, n2=N−3. This enlarged set contains all original terminal pairs. Actual terminal primes are q>Q, i>z after removing ≤z labels. Use one dimension-two Selberg square with λ at z=Y^(σ/2), D=z². In contrast with the separate-cofactor sieve, the forbidden polynomial q(N−jq) has exactly 2p−1 roots (j,q) mod p for EVERY N: q=0 gives p pairs, each of p−1 nonzero q determines one j. Let g(d)=∏_(p|d)(2p−1)/p² and v=(n2−n1)Σ_(A0≤j≤B0)1/j=(η+o(1))YL. We prove, for each squarefree d≤D,
    count_{d|q(N−jq)} = g(d)v+R_d,
    |R_d| ≪_ξ Y^ξ (N^(1/3) + Nd/Q^(3/2) + Y/A0)
provided σ<a/3 and fixed K band, 5/3≤K≤b+o(1).

Proof: partition j into partial dyads [J,2J], M=N/J. Root exponential coefficient
    W_{d,k}(j)=Σ_(q0 mod d: d|q0(N−jq0)) e(−k q0/d)
is d-periodic. CRT factorization of W holds with invertible frequency twists at each p. At nonexceptional j mod p there ≤2 roots; exceptional p|N,j=0 has all p roots and contributes only for p|k. Consequently local mean square ≤4 if p does not divide gcd(d,k,N), and ≤4p otherwise. Thus Parseval and finite Cauchy give normalized Fourier coefficient l1 ≤2^ω(d) sqrt(d gcd(d,k,N)). For n=n1 or n2, second derivative of kn/(dj)+tj/d on this dyad is ≍kM/(dJ²). By Graham–Kolesnik, *Van der Corput's Method of Exponential Sums*, Thm 2.2 p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf, the sum over j is O(sqrt(kM/d)+J sqrt(d/(kM))), uniformly in t and partial dyad endpoints (the derivative ratio is bounded). Hence
    |Σ_j W_{d,k}(j)e(kn/(dj))|
      ≪2^ω(d) sqrt((d,k,N)) [sqrt(kM)+Jd/sqrt(kM)].
For multiset of n/(dj)−q0/d, real floor error is controlled by star discrepancy; exact at integer endpoints by half-open arcs. Montgomery–Vaughan, *Multiplicative Number Theory I*, Thm 16.3 https://public.websites.umich.edu/hlm/math775/ch16.pdf p.6 gives discrepancy at most cardinal/(H+1)+3Σ_(k≤H)|S_k|/k; integrating arc counts gives same bound on sum of fractional parts minus 1/2. (Also Holt, Acta Arith. 74 (1996), (1.2), https://bibliotekanauki.pl/articles/1391221.pdf.) Cardinal ≤(J+d)2^ω(d) by periodic average dg(d)≤2^ω(d). Choose H=floor((J²/M)^(1/3))≥1, with J²/M≫1 for K≥5/3. Since sqrt(gcd(d,k,N))≤Σ_(l|d,l|k) sqrt l, the weighted sums /sqrt k and /k^(3/2) are O(τ(d)sqrt H) and O(τ(d)) respectively. Now J/H≪N^(1/3), sqrt(MH)≪N^(1/3), d/H≤D≤N^(1/3). The dyad error is O(d^o(1)(N^(1/3)+Jd/sqrt M)). Zero-frequency main: ν_d(j)=W_d,0(j) has mean dg(d); partial sums of its deviations over any interval ≤2d·2^ω(d) by positivity and periodicity. Abel against (n2−n1)/(dj) gives main deviation O(2^ω(d)Y/J). Summing O(L) dyads, J≤B0, M≫Q, proves the displayed remainder. This directly averages oscillation in the cofactor variable; it does not assume distribution of primes at large modulus. The sieve lane independently derived a different third-derivative CRT splitting remainder, sufficient for .5868; the second-derivative Fourier argument above is stronger, and was independently checked by the harmonic lane.

Selberg expansion as in parent: h(p)=g(p)/(1−g(p))=(2p−1)/(p−1)^2. G(z)=Σ μ²h ~log²(z)/2 with singular constant exactly ONE, because (1+h(p))(1−1/p)^2=1. Convolve τ(n)/n with Euler coefficient polynomial (1+h(p)X)(1−X/p)^2; each nonconstant coefficient O(p^−2), absolute second logarithmic moment finite, total product one. |λ|≤1 and at most 3^ω(d) lcm terms, so error ≪_ξ Y^ξ (D N^(1/3)+D²N/Q^(3/2)+D Y/A0). This is o(m) if all strict inequalities
    σ+b/3<1,  2σ+b−3(1−η)/2<1,  σ+2−a<1,  σ<a/3
hold (fix ξ small compared with the power slack). Main v/G gives normalized terminal mass ≤8η/σ²+o(1) as log q≤(1+o(1))L for original pairs. This proof handles N divisible by small p, zero roots, d=1, clipped dyads, and no primality on the enlarged pair set.

Parameter table (exact rationals certified by companion Python):
    [a,b]             η         σ          low band   discrepancy margin (before o(1))    exponent
    [5/3,1.684]       .013      .398       BT         .0097751377...                        .5844
    [5/3,1.6697]      .01392    .40458     BV         .0002554447...                        .583296
    [1.6697,1.69]     .01304    .39098     BV         .0003093974...                        .583290411...
Above the respective join points use the previous integrated estimate (1−.162(2−k)^2)/k (decreasing on [5/3,1.8], by differentiation). At 1.684 it is .5842181<.5844; at 1.69 it is .5825041<.5833. Fallback at 1.8 as parent. Thus the independent integer-sieve branch, without even short-interval BV, improves .5892 to .5844; with BV low to .5833. No threshold is explicitly computed.

## 4. Arithmetic lane: asymptotically all rank cuts cost no more than the last one

Let P tend to infinity through primes, p its predecessor. I⊂[P^(5/3),2P^(5/3)] interval length H≍P^(5/3). Define C by ∀ odd prime s<P, ∃ odd primes i≤s≤q<P with q|N−i. Restrict even N∈I. Last cut s=p forces q=p, i≤p, with unique owner i modulo p, so number satisfying last cut is (π(p)−1)(H/(2p)+O(1))~H/(2 log P). Also N−i=pb with 1<b<P eventually, so that particular predecessor row is P-smooth. We prove asymptotic C cardinal equals last-cut cardinal.

Fix any ρ>0, choose a>1 close enough to 1 that a^−2>1−ρ. Keep i≤p/a² in last-cut progressions; their fraction tends to a^−2. For fixed R0 sufficiently large, geometric r_j=R0 a^j, a²r_j≤p: a hit ℓ odd prime≤r_j, q prime in [a r_j,a²r_j) dividing N−ℓ covers all ranks s∈[r_j,a r_j]. The last such j has ar_j>p/a² so predecessor covers the final ranks. Small s≤R0: choose finite primes q∈[R0,Q0] with product(1−1/q)<ρ by divergence of reciprocal primes. Each predecessor progression step 2p is coprime to their product for P large; CRT shows N−3 divisible by some q except a fraction ≤ρ+o(1). Such a hit covers every s≤R0.

For an interval of T consecutive progression parameters, with step coprime to the primes in [ar,a²r), the no-hit set E omits m_r=π(r)−1 distinct classes mod q. Parseval and Cauchy give Σ_(u=1)^(q−1)|Σ_(n∈E)e(un/q)|²≥|E|² m_r/(q−m_r). By PNT, Σ_q m_r/q ≫_a r/log² r for r≥R0. Montgomery–Vaughan *The large sieve* (1973), Thm 1 p119 Eq (1.4), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf, gives
    |E|≪_a (T+a⁴r²)log²r/r.
For r≤P^(1/3) apply separately in each predecessor progression, T≍P^(2/3). Choose R0 so that the convergent geometric tail of const_a Σ_j log²r_j/r_j is <ρ. Remaining sum O_a(P^(1/3)log²P)=o(T). For larger r apply directly to all I (step 1), summing O_a(H P^−1/3 log²P+P log²P)=o(H/log P). No q equals p because upper end strict. Total survivors ≥a^−2(1−2ρ−o(1)) times last-cut count. Let ρ→0 and a→1 to prove asymptotic equality. This refutes improving density solely by imposing more rank cuts; it does not say rank cuts are worthless under conditioning on all actual rows.

Arithmetic lane exact finite scan (even N from ceil(P^(5/3)) to that value plus floor(ceil(P^(5/3))/2)):
    P     last cut   all cuts   all cuts with ≥2 actual deficient rows
    101       142         71                  15
    503      1495       1094                1078
    1009     4204       3219                3218
    2003    11997       9524                9524
    5003    48880      40355               40355
No actual BadFamily found. For P=5003,N=1464710 labels 67 and 107 actually deficient but N−61 prime. Thus even rank cuts and multiple deficits on ordinary heights cannot be conflated with actual BadFamily. These are finite checks, not a proof of the asymptotic.

## 5. Audit / coverage / first unsupported estimate

Coverage matrix:
- Harmonic/prime distribution: Koukoulopoulos Thm 1.2 (definition p1, statement p3, proof §4), short moving centers + adaptive sieve level; imported unconditional theorem with explicit parameter slack and no pointwise AP claim. Classical BV-low and sparse collision reused, audited.
- Sieve/analytic: global two-variable CRT local density, finite periodic Fourier and global Selberg remainder; MV discrepancy, Graham–Kolesnik second derivative. Independent third-derivative splitting gives weaker .5868. No unverified Hughes transfer needed; earlier reflected-target/moving-window obstacle not asserted closed by this result.
- Arithmetic/combinatorics: rank cuts no extra marginal power; primary MV finite sieve. Does not address Lemma Ω nor prove joint-deficit density on smooth rows.
- Polymath/transfer: overlap-control (continuous y to discrete hyperbola centers), adaptive local level, exact rational log envelope, and transfer from dyadic radii to distinct heights. These are concrete bridges, not publication summaries.
- Referee/coordinator: checked domain of every bin's h, reduced residues, divisor-weight tail, upper bound for G_M inverse, uniform partial summation, and off-diagonal sparse collision. Harmonic lane independently checked the global 2D argument. Local Lean not executable; existing repository CI triggered by Lean-first commit. No analytic formalization or effectivity certification implied.

Independent numerical checks from the companion script: 200 exact CRT root-density configurations, 1600 complex Fourier norm smoke tests (floating point, not certificates), 10000 exact floor identities, all exact rational band/log envelope/derivative inequalities, and interval containment/spacings. Harmonic lane additionally tested 745 enclosures and 1490 overlaps; sieve lane 108 exact CRT configurations and 800 floor-count configurations. Tests do not establish asymptotics.

Campaign Jan 1: latest visible scheduled run 53106682036 failed two roles, already audited in previous cycle; no new artifact registered at 13:11 UTC. Known 14/42 counted; logged estimate $7.075790, conservative planning estimate $10.307790. No additional API calls, reruns, workflow edits or main edits. Recheck the 12:27 slot separately when registered.

**First unsupported estimate:** despite .5678, the diagonal in finite collision bound can be large. To close Wall II need a pointwise upper bound for the actual primitive discrepancy on every height incompatible with smoothness, or a strengthened joint constraint that reduces the remaining height count below one, with an effective initial bound. The rank-cut theorem shows marginal cuts alone cannot be the missing amplifier. M2/M3 pointwise and Lemma Ω remain open separately. No Goldbach closure.

**Next action:** Lean-first formalize CRT local root cardinal and exact finite Fourier identities where possible; then formalize analytic inputs and try use short-AP transfer on joint deficits instead of all-row mass alone. Look for a way to make the diagonal conditional on genuine smoothness, not all rank cuts. Verify CI and axioms; no sorry/admit or replacement of analytic gap by an equivalent hypothesis.

## 6. Lean audit and strengthened analytic sublemma (13:23 UTC)

Run 53143524636, job 164566433209, completed successfully. All 8 declarations in M23HyperbolaSieve compiled and printed precisely [propext, Classical.choice, Quot.sound]; forbidden-hole and transitive-axiom checks passed. The adaptive rational file also built successfully in the initial steps of run 53144198541, final axiom check pending as of this entry.

A Mathlib primary declaration, Real.abs_log_sub_add_sum_range_le in Mathlib/Analysis/SpecialFunctions/Log/Deriv (https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/SpecialFunctions/Log/Deriv.html), allows a direct Lean analytic proof of
    −log(1−r) ≤ Σ_(j=1)^7 r^j/j + r^8/(1−r), 0≤r<1.
This version has a larger remainder than our paper certificate, but the exact endpoints still satisfy relaxed caps .663876 and .691509, respectively, with positive discrepancy margins after the mesh loss. The new Lean declarations attempt this real-log estimate itself and its endpoint specialization, not merely arithmetic on a hypothesized bound. They require their own CI before claiming verification. They do NOT formalize short-AP BV or the global analytic estimate.

Extra numerical smoke test: 600 sampled even heights at Y=1,000,5,000,20,000,100,000, K=5/3,1.70,1.76, adaptive η=.161(2−K−1/6), exact modular prime-label counts and floating-point log mass. Maximum observed terminal mass ≈.17481 (Y=1000); for Y=100000 max values .09246,.08665,.07749. These much smaller finite values do not certify limiting pointwise bounds or replace the sieve. Code wallii-adaptive-terminal-smoke-20270101.py added. Campaign rechecked at 13:24 UTC: same completed/failed sprint 53106682036; no new scheduled 12:27 artifact registered under unchanged main. No paid action.
