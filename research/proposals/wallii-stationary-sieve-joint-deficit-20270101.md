# Wall II — stationary Fourier mask and two genuine arithmetic obstructions
- **Author (lane):** ChatGPT coordinator for PI Idriss Olivier Bado; independent sieve, arithmetic and harmonic tasks, coordinator/referee transfer.
- **Date:** 2027-01-01 UTC.
- **Source commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source ea3d0d8a8d3d606ae5f297331d95a3fbd4195a53.
- **Task:** issue #1, M2/M3 Lean-first.
- **Status:** unconditional asymptotic paper bounds and obstructions, not closure. Lean finite/algebraic components, not formalization of the analytic estimates. No effectivity threshold.
- **Dependencies:** wallii-hyperbola-short-ap-20270101.md §§3–4 (integer sieve and rank-cut theorem), wallii-global-moving-badfamily-exception-20270101.md §§3–4 (low-band mass and sparse collision). Previous strongest exponent .5678+ζ uses short-AP BV.

## 1. Coordinator / sieve lane: stationary Fourier localization

Fix K=log_Y N in [a,b+O(1/log Y)], 5/3≤a≤b<2, Q=Y^(1−η), A0=(N−Y)/(2Y), B0=N/Q. Count integer pairs (j,q), A0≤j≤B0, n1<jq≤n2 with n1=N−floor(Y)−1, n2=N−3, and d|q(N−jq), squarefree d. Enlarges terminal prime pairs. Density g(d)=∏_{p|d}(2p−1)/p²; volume v=(n2−n1)Σ_j 1/j, remainder R_d=count−g(d)v.

On clipped dyads [J,2J], M=N/J, define W(j)=Σ_{q0 mod d:d|q0(N−jq0)} e(−kq0/d), Ŵ(t)=d^−1Σ_j W(j)e(−tj/d). CRT and Parseval give ||Ŵ||₂≤2^ω(d)√gcd(d,k,N): at p, ≤2 roots unless p|N,j=0, in which case complete q-sum vanishes unless p|k. Exceptional mean-square ≤4p when both divisible. For n=n1,n2, k≥1 let S_t=Σ_{j in clipped dyad}e(kn/(dj)+tj/d).

Phase derivative is (t−kn/j²)/d, monotone. Put W0=kn/J²≈kM/J. Active residues are at circle distance ≤1 from projection of [W0/4,W0] modulo d. Their number is O(min(d,W0)) (arc wraps at most once if length<d; otherwise all active). W0≫1 uniformly since J≪N/Q and b<2(1−η). Second derivative theorem yields |S_t|≪√(kM/d)+J√(d/(kM)). Apply Cauchy with active cardinal separately to each term, obtaining √(kM)+√(Jd) times ||Ŵ||₂. For nonactive residues the monotone derivative avoids integers by dist(t,arc)/d. Kusmin–Landau gives |S_t|≪d/dist(t,arc); squared sum O(d²) by O(1) residues per unit distance shell on the two sides of a proper arc. No nonactive if full circle. Thus
    |Σ_j W(j)e(kn/(dj))| ≪ 2^ω(d)√gcd(d,k,N)(√(kM)+√(Jd)+d).   (1)
No primality distribution or Weil used.

Same Erdős–Turán floor control as parent, cardinal ≤(J+d)2^ω(d), H=floor((J²/M)^(1/3))≥1 eventually. From √gcd≤Σ_{l|d,l|k}√l and k=lh get Σ_{k≤H}√gcd/√k≪τ(d)√H and Σ√gcd/k≪τ(d)(1+log H). J/H+√(MH)≪N^(1/3); d/H≤d, √(Jd)≪√(Nd/Q). Periodic zero-mode Abel bound O(2^ω(d)Y/J) as parent. Sum O(log Y) dyads: for every fixed ξ>0,
    |R_d|≪_ξ Y^ξ(N^(1/3)+√(Nd/Q)+d+Y/A0).                      (2)
Uniform in N,d≤D=Y^σ in each fixed band.

Dimension-two Selberg square at z=Y^(σ/2), as parent exact density and λ bound give G(z)~(log z)²/2, |λ|≤1; ≤3^ω(d) pairs lcm d. Total error ≪_ξ Y^ξ(D N^(1/3)+D^(3/2)√(N/Q)+D²+DY/A0)=o(Y/log Y) when
    σ+b/3<1, 3σ/2+(b−1+η)/2<1, 2σ<1, σ+2−a<1, σ<a/3, b<2(1−η).
Shrink ξ relative to strict slack. Terminal log mass ≤8η/σ²+o(1) (discard i≤z; q>Q>z, at most one terminal divisor per row). Primitive discrepancy on actual BadFamily ≥a−1−2η²/(1−η)−8η/σ²−o(1) with elementary BT low q≤Y^η. Prior sparse collision yields O(Q²/Y) distinct heights per dyadic radius, exponent (1−2η)/a in X. Exact bands:
    [a,b]               η        σ         target
    [5/3,1.6679]        .01601   .43859    .5808
    [1.6679,1.684]      .01565   .43325    .5808
    [1.684,1.75]        .011     .36       .5808
All margins >.0003, strict level inequalities. For K≥7/4, Y≤X^(4/7) and parent O_ε(Y) sparse bound per dyad suffices. All claims concern fixed ε>0 sector P^(5/3)≤N≤P^(2−ε), not near-square ε→0. Summing dyads gives O_{ε,ζ}(X^(.5808+ζ)) without BV, improving previous independent .5844 branch.

## 2. Sieve + coordinator: further saving via Kloosterman coefficients

For p prime, q=0 contributes 1_{t=0}; each q≠0 requires j=N/q. Hence exactly
    Ŵ_p(t)=1_{t=0}+p^−1Σ_{q≠0}e_p(−kq−tN/q).
CRT twists k,t by units at each p. Weil bound |K(a,b;p)|≤2√p for both arguments nonzero; one zero gives −1, both zero p−1. Therefore, including p=2 and all degeneracies,
    |Ŵ_d(t)|≤3^ω(d)√(gcd(d,k,N)gcd(d,t)/d).                       (3)
For W0≲d active arc covered by O(1) intervals of total length O(W0); Σ_active√gcd(d,t)≪τ(d)(W0+√d) by counting multiples of l|d (≤O(W0/l+1), including t=0). Impose σ/2<2(1−η)−b, ensuring W0≫√d uniformly because W0≫Q²/N. Then (3) gives active l1≪d^o(1)√gcd · W0/√d. Multiply by second derivative terms: both ≪d^o(1)√gcd√(kM), using W0≲d for first, W0≈kM/J for second. If W0≥d use RMS over all d instead, Jd≪kM so both terms still bounded by √(kM). Nonactive same O(d). Now (1) without √(Jd), hence
    |R_d|≪_ξ Y^ξ(N^(1/3)+d+Y/A0);
    total error ≪_ξ Y^ξ(D N^(1/3)+D²+DY/A0).
Exact bands meeting σ+b/3<1, 2σ<1, σ+2−a<1, σ<a/3, σ/2<2(1−η)−b and BT margin >.0002:
    [a,b]               η        σ         target
    [5/3,1.66727]       .01642   .44416    .5803
    [1.66727,1.6748]    .01625   .44165    .5803
    [1.6748,1.75]       .01406   .40847    .5803
The independent sieve derivation also obtained a weaker remainder N^(1/3)+N√d/Q^(3/2)+d+Y/A0 without W0≫√d, attaining .5803 with finer bands. Outcome: O_{ε,ζ}(X^(.5803+ζ)) for distinct actual moving-radius BadFamily heights, fixed ε, no BV/short-AP theorem, but using Weil. Strongest .5678+ζ unchanged.

## 3. Arithmetic lane: genuine deficient rows persist at positive density among all rank cuts

Let Y→∞, p∈[Y,21Y/20] prime, P successor, J=[5Y^(5/3)/4,3Y^(5/3)/2], H=length J. P≤1.1Y eventually, so J inside [P^(5/3),2P^(5/3)] and upper end <P². Let B_p be even N∈J satisfying last rank cut, i.e. N mod p in C_p={odd primes≤p mod p}, M_p=|C_p|=π(p)−1. Then |B_p|=M_p(H/(2p)+O(1))∼H/(2 log p). Prior rank-cut theorem gives all cuts on (1−o(1)) of B_p uniformly.

Put L=log Y, T=√Y/L^12. Call prime power d≤T bad if some reduced class contains fewer than three odd primes ≤Y. For that class ψ at Y≤3L+O(√Y L²), bounding all proper powers; this is o(Y/φ(d)) since T≤√Y/L^12. Vaughan ordinary BV p3, Σ_{d≤T}max_{(a,d)=1}sup_{y≤Y}|ψ(y;d,a)−y/φ(d)|≪_A YL^−A+√Y T(log(YT))^6, gives Σ_bad 1/d≪L^−5 at A=5. No effectivity asserted.

A=odd T-smooth integers n∈[min J,max J−Y], excluding all n divisible by bad prime powers or powers >T of exponent≥2. Deletions o(H): bad powers reciprocal sum above and O(T) rounding; larger powers Σ_{q^a>T,a≥2}1/q^a≪T^−1/2 (q≤√T geometric tail ≤2/T, q>√T sum≤2Σ_{q>√T}q^−2), and number of powers up to max J is O(√(max J)log(max J))=o(H). Hildebrand–Tenenbaum Thm1.1 fixed-u asymptotic gives |A|=(ρ(10/3)+o(1))H/2 because log n/log T→10/3 uniformly. Odd count subtracts even T-smooth n via n=2m (T≥2), evaluating four endpoints; H is fixed proportional width and Y=o(H).

For each prime label i∈[Y/2,Y] (m0∼Y/(2L)) and n∈A, N=n+i is even in J. Row i is genuinely deficient: every prime power d|N−i is ≤T<i and good; its reduced class i mod d contains ≥3 odd primes≤Y, hence another label j<P, j≠i with d|N−j. This ensures smoothness of this row, not all rows.

Transfer to B_p via variance: E_p=(1/p)Σ_{u=1}^{p−1}|Σ_{n∈A}e(un/p)|². MV Thm1, support length ≤H and distinct reduced frequencies separated by ≥(21Y/20)^−2, gives Σ_p E_p≪Y H. Except O(Y^(2/3)) primes, E_p≤H Y^(1/3). Orthogonality/Cauchy yields uniformly in i and good p:
    #{n∈A:n+i mod p∈C_p}=|A|M_p/p+O(√(M_p E_p))
       =(ρ(10/3)+o(1))|B_p|.
Error O(Y^(3/2)/√L)=o(H/L). Sum over i then divide by m0|B_p|: mean certified deficient fraction ≥ρ(10/3)+o(1). No independence. For 0≤f≤1 fraction with f≥t is ≥(mean−t)/(1−t); take t=.01.

Exact Dickman lower bound: uρ(u)=∫_{u−1}^uρ(v)dv for u≥1, ρ nonincreasing. Set R_j=10^9 for 0≤j≤30; for j=31..100
    R_j=floor[(Σ_{l=j−29}^{j−1}R_l)/(j−1)].
Right endpoint Riemann sum, moving ρ(j/30) term to LHS, yields (j−1)ρ(j/30)≥Σ_{l=j−29}^{j−1}ρ(l/30). Hence by induction R_j/10^9≤ρ(j/30). Exact integer R100=21640712. Fraction ≥(.021640712−.01)/.99+o(1)>.0117. Remove o(B_p) failing all cuts (prior rank theorem) and o(B_p) actual BadFamily heights (any prior fixed-sector moving-radius bound exponent <3/5 and N~Y^(5/3)). Therefore **at least 1% of last-cut heights have all cuts and ≥m0/100 genuine deficient rows, yet are ordinary non-BadFamily heights, for all but O(Y^(2/3)) primes p in the specified interval.** This excludes closure from only all marginal rank cuts and a small proportion of actual deficient rows. Does not assert full-row smoothness or refute Wall II.

Arithmetic diagnostic, different threshold T=floor√Y (NOT √Y/L^12):
    Y       p       |A|    m0   |B_p|   all cuts + ≥ceil(m0/100) certified deficits
    5000    5003    811    302  24531   1072
    10000   10007   3215   560  71232   6815
    10000   10253   3215   560  70577   6539
    10000   10499   3215   560  70807   6731
Finite diagnostics, no asymptotic inference.

## 4. Harmonic lane: actual-label integrality blocks scalar diagonal closure

For fixed β∈(2/3,1), Q=Y^β, m=#odd primes≤Y, L=logY, use the actual full label set I, and shell Q/2<q≤Q:
    S(x)=m^−1Σ_{i∈I}e(−ix),
    A_shell=Σ_q (t_q/q)Σ_{a=1}^{q−1}|S(a/q)|²; D_shell=Σ_q t_q; t_q=log q/L.
Let C_r integer class counts, k=floor(m/q), b=m−qk. Parseval gives q contribution A_q=t_q(Σ C_r²/m²−1/q). Since (C_r−k)(C_r−k−1)≥0, Σ C_r²≥qk²+(2k+1)b, hence
    qΣ C_r²−m²≥b(q−b),   Σ C_r²/m²−1/q≥(q/m²){m/q}(1−{m/q}).
Put δ=(2β−1)/(384β), eventually Y/(2L)≤m≤2Y/L. In shell at most 4m/Q integers k with |m/q−k|<δ. The inverse image interval within shell has length ≤2δ Q²/m by derivative |dq/dt|≤Q²/m. Cover each by positive-start interval (M,M+h], 2δ Q²/m≤h≤4δ Q²/m. Eventually log h≥(2β−1)L/2, so BT modulus 1 gives ≤2h/log h≤16δ Q²/((2β−1)mL) primes per interval. Sum ≤64δQ/((2β−1)L)=Q/(6βL). PNT ≥Q/(3βL) shell primes eventually; hence ≥Q/(6βL) good primes at distance ≥δ from integers. With t_q≥β/2, q≥Q/2, fractional product ≥δ/2:
    A_shell≥δ Q²/(48m² L), D_shell≥Q/(6L),
    A_shell D_shell≥δ Q³/(288m²L²)≥δ Q³/(1152Y²)→∞.               (4)
All constants explicit, eventual threshold not computed. At β=.7839 exponent 3β−2=.3517. Since A_s,D0 include this shell with nonnegative contributions, A_sD0 cannot be o(1); hence scalar Cauchy budget cannot prove singleton exclusion by improving separate energies alone.

Even per-modulus rescaling λ_q>0 cannot repair that mechanism: singleton B_q=t_q(1−1/q), and (Σ λ_q A_q)(Σ B_q/λ_q)≥(Σ√(A_qB_q))². Good q gives √(A_qB_q)≥β√(δ Q/2)/(4m); summing ≥Q/(6βL) good primes yields product ≥δQ³/(1152m²L²)≥δQ³/(4608Y²). Retaining the negative principal mode does not suffice either: exact Gram factor for E of h heights is
    B_E=hD0+Σ_{N≠M∈E}Σ_{q|N−M}t_q−h²Σ_q t_q/q ≥hD0−h²Σ_q t_q/q.
If h=O(Q²/Y), then h/D0≪(Q/Y)L→0 and Σ_q t_q/q=O(1). Thus B_E≥(1−o(1))hD0 in the relevant sparse regime. No claim that all sets saturate the first Cauchy inequality; genuine phase pairing could still help. This is a structural obstruction to closing by the decoupled scalar energy/Gram estimates, not a lower bound on number of BadFamily heights, nor a refutation of Goldbach.

Numerical β=.7839, all shell q checked exact integer inequality; weighted logs floating-point:
    Y          m        Qfloor     floor-lower A_shell D_shell   actual A_shell D_shell
    10000      1228     1366       .43700526                     2.28654264
    100000     9591     8308       1.60648166                    8.08653840
    1000000    78497    50512      3.35158953                    26.84353545

## 5. Primary-source coverage and referee

- Sieve: Graham–Kolesnik, *Van der Corput's Method of Exponential Sums*, Thms 2.1, 2.2 pp7–8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf. Hypotheses: monotonic derivative avoiding integers for first derivative; second derivative sign and bounded size ratio on dyad for second. Parent uses MV, *Multiplicative Number Theory I*, Thm16.3 p6 ch16 https://public.websites.umich.edu/hlm/math775/ch16.pdf for discrepancy; exact floors and half-open endpoints handled there.
- Weil: original PNAS 34 (1948), 204–207, DOI 10.1073/pnas.34.5.204; primary proof also Stepanov, *An estimation of Kloosterman sums*, Math. USSR Izv. 5 (1971), pp319–336, Theorem 1 p319 and proof §5 pp335–336, https://www.mathnet.ru/links/17e94059f5ebdf9a92364946506bd72f/im1974_eng.pdf. Statement for ν nonzero mod p and all n≥1: |Σ_{x in F_{p^n} nonzero} e_p(ν Tr(ax+1/x))|≤2p^(n/2). Set n=1, ν=−tN, a=k/(tN) for both nonzero; treat degeneracies directly. Proof §5 bounds reciprocal roots via large-extension power sums; not formalized here. For p=2 trivial direct sum; p=3 direct |K|≤2. Original Weil text not relied upon as full-text audited. Elkies notes p1 eq(2) https://people.math.harvard.edu/~elkies/M229.15/kloos.pdf independently consulted.
- Arithmetic: Hildebrand–Tenenbaum (1993) JTNB 5, 411–484 Thm1.1 p415 and eq(1.8), (1.5)–(1.6) p414 (fixed u), https://www.numdam.org/item/JTNB_1993__5_2_411_0.pdf; Vaughan BV p3 https://personal.science.psu.edu/rcv4/Bombieri.pdf; MV *The large sieve* (1973) Thm1 p119 eq(1.4) https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf. Dictionary and uniform transfer in §3; no use of independence or reflected prime distribution.
- Harmonic: same MV Thm2 p121 eq(1.12) (BT for modulus 1), PNT, exact Parseval and integer occupancy. Fixed β>2/3, β<1 essential for conclusion. Verified exact positive-frequency removal; distinction from Cauchy phase coupling.
- Polymath/transfer: stationary arc + gcd counting; smooth-integer density + additive variance; integer occupancy + prime ratio avoidance. Negative audit of Koukoulopoulos Thm1.3: signed lower weight in §5, (5.2), cannot yield upper sieve on multiplying by Selberg square since ρ may be negative on composites (no new majorant). Hughes Thm12 reflected mobile N not relied on: no verified transfer closing target. Lemma Ω remains distinct.
- Referee: checked clipped derivatives, CRT twists, t=0,d=1, squarefree support, exact endpoints, powers versus logs, parity/cut containment, reduced-residue BV, uniform p and strict density slack. Source theorem imported, not certified by model agreement.

**First unsupported estimate:** pointwise joint-deficit exclusion conditioned on genuine smooth full-row structure, or an inequality using actual joint phases rather than scalar energy times Gram budget. Both new obstructions rule out specific marginal amplifications, not all strategies. Need effective constants and finite-to-infinite bridge, no threshold currently computed. Best previous moving-radius exponent .5678+ζ remains strongest. No Goldbach closure. 
**Next action:** Lean-first formalize actual primitive Fourier identity and the deficits arithmetic profile, then seek a sufficient estimate exploiting phase/multiplicative support to evade (4). Reuse no refuted scalar or signed-minorant route without new estimate.

## 6. Exact checks and campaign / CI status at 14:23 UTC

Companion script validates all six rational band certificates, R100=21640712 and density slack, 1000 exact random integer occupancies, 3000 rational projected arcs (including wrap, shell and divisor counts), 110 numerical prime-local Fourier configurations (not formal certificates). Sieve lane independently tested 9424 CRT coefficients (floating point) across 15 squarefree d≤210, including degeneracies. Arithmetic and harmonic diagnostics above. No numerical observation used as an asymptotic premise.

Prior cycle CI 53144675252 completed green; all eight M23AdaptiveTerminal declarations, including real logarithm upper bound, printed only [propext, Classical.choice, Quot.sound]. Initial current-cycle CI 53150044708 found scalar multiplication order mismatch in active_square_terms; the root equivalence, finite 2p−1 root count and both rational band theorems compiled and printed only these three standard axioms. Repaired multiplication in commit 899dbe526b0f11cdb9e33db1291c673479b7049d; CI 53150456983, job 164588236532, successfully completed build and forbidden-hole check; final axiom check was still in progress as of 14:23. Additional exact integer-mod energy theorem / Dickman recurrence certificate submitted in this revision: wait for its own CI. No local executable Lean available; no full analytical theorem purportedly formalized.

Campaign Jan 1: at 14:22 UTC no new scheduled 12:27 artifact registered under main, latest sprint 53106682036 failed two roles (previously audited); known 14/42 counted, logged estimate USD 7.075790, conservative planning estimate USD 10.307790. Cannot infer success/failure of unregistered slot or true billing. No extra API calls, paid reruns or workflow edits; no main edits. Recheck next scheduled cycle.

## 7. Hughes explicit partial transfer: remove large shift divisors before the primitive-position step

Primary text Scott D. Hughes, arXiv:2612.15815v1, https://arxiv.org/html/2612.15815v1, Thm12 (almost-every-cofactor, fixed nonzero ν, uniform T,ξ,g,w only), Thm28 (§8), Lemmas31–32. The stated comparison of Λ(ah−ν) with Λ_w is L1 over h with implied constant and threshold depending on ν. Reflected Λ(N−ah) with N of polynomial scale is not a corollary; even a valid almost-every-cofactor estimate is not pointwise in N. No claim that the preprint or its Lean hypotheses have been independently certified.

In §8 after (8.4) the proof of primitive positions uses |t|≪|ν|Y=o(Z), where Y here is Hughes's subexponential band-product scale (log Y≤K0 L^ϑ), Z=exp(L^(1−κ)), L=log x. For ν=N∼x^c this fails. A limited repair of this particular arithmetic implication is possible and does not attempt to close the analytic theorem:

**Lemma.** Suppose integers a,b,D,m,k,r,s are positive, all prime factors of Dab are ≤Z, k,s have no prime factor ≤Z, and m,r are not divisible by any prime >Z dividing ν. Let t=bmk−ars be nonzero, ν|t, |t/ν|<Z. Then P=(Dbm,s), Q=(Dar,k) are primitive. Proof: a prime ℓ dividing both Dbm,s must exceed Z, hence ℓ|m,s and ℓ|t. Since ℓ>|t/ν|, ℓ|ν, contradicting m's restriction. For Q exchange r,k. The same proof works with reversed sign of t. In actual raw term t=ν(a−b) and a,b≍Y=o(Z). For comparison term, the preimage major arcs are invariant by translation 1/ν, making the integral with frequency t−ν(a−b) vanish unless ν|t (source Lemma31(v), (8.2)); cutoff imposes |t/ν|=O(Y)<Z for nonzero t. This repairs the primitivity implication *assuming that preimage kernel has been justified* in the moving-shift setup; diagonal t=0 is not treated by this lemma.

**Uniform cost of the restriction in bounded bilinear input:** assume 1≤|ν|≤x^C0, m∈[M,2M], k∈[N',2N'], MN'≍x, coefficients bounded by L^C1 as in Thm28. The number of ℓ>Z dividing ν is ≤C0 L/log Z, hence Σ_{ℓ|ν,ℓ>Z}1/ℓ≤C0 L/(Z log Z). The number of m divisible by at least one such ℓ is ≤2M times this sum (bound by count on [1,2M], no +1 per prime). For each a, at most one h for each m,k in mk+ν=ah (or mk+ah=N). The absolute discarded bilinear sum is O(x L^(2C1+1) |A_T|/(Z log Z)), also if the same restriction is applied to k. Since |A_T|≤exp(K0 L^ϑ), ϑ<1−κ, this is O_A(xL^−A) for every fixed A, uniformly for polynomial ν. The source's separate admissibility/small-modulus estimates for modified α are not assumed: this is a direct discrepancy cost relative to the original bounded bilinear input. Similarly primes p|ν in the bands may be omitted at total harmonic mass ≤C0 L/(f log f) for f≥L^Cflat (relative normalized cost O(L/(f log f)) for each fixed band). Transfer of every higher moment after deletion is not asserted.

Remaining decisive obstruction: §8 preceding Lemma32 uses position radius C_pos R d0Y with C_pos depending on |ν|; (U3) and proof of Lemma32 need subexponential path count and boundary complexity. The derivatives of goodness coordinates are ρ_j'(r)=−ν/τ_j², with τ_j∈[1/16,16]; at initial z=e1, ρ_j(r)=−ν r modulo 1. The published cube mesh x^−1/3600 and x^o(1) boundary argument cannot simply be retained. For example, any nontrivial single periodic interval test {νr mod 1 ∈ [0,1/2]} has 2|ν| jumps; if |ν|≫x^(1/3600), every complete mesh interval contains both values, so boundary-cell volume approaches one rather than x^−1/3600+o(1). This is a precise obstruction to the proof's mesh counting, not a counterexample to a different uniform estimate. Also §9 major-arc disjointness for denominators multiplied by ν is only for fixed ν; comparison cutoff and major arcs must be rederived. New primitive-position repair above does not fix either. Need an estimate of modular equidistribution with the actual oscillatory goodness tests or a different summation in N−ah; no use of this as an established reflected asymptotic.

CI supplement: run 53150456983 / job 164588236532 completed success. Both finite Python rank checks and Lean build/forbidden-hole/transitive axiom audit green. All seven declarations (rootEquiv, root_card, active_square_terms, rms_bands, weil_bands, integer_occupancy_bound, many_large_rows) printed only [propext, Classical.choice, Quot.sound]. Latest build 53151307749 / job 164590889277 for e7969e694cfcb040a85722a80c4252f853f40414 also completed Lake build and forbidden-hole check as observed at 14:27; final transitive audit still pending. No analytic claim inferred from these.
