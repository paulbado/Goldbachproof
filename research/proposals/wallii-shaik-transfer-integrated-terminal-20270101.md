# Wall II — integrated terminal-band exponent and Shaik transfer at the actual radius

- **Author (lane):** ChatGPT coordinator for PI Idriss Olivier Bado; separate sieve, arithmetic and harmonic/transfer lanes, with a coordinator audit.
- **Date:** 2027-01-01 UTC.
- **Base commits:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, PR #121 c02672144a6d92b75eab5f19be247b2088ad7672; Claude referee PR #180 (read in full; no error in parent exceptional count, no pointwise closure).
- **Task:** issue #1 / Mur II, actual reflected rows and M2/M3 (Lean-first).
- **Status:** new unconditional paper estimates, asymptotic, no explicit threshold. Three independent gains below; first and second use no BV or EH. Third uses unconditional BV, ineffective in starting threshold. None proves Goldbach, Wall II, M2/M3 or Lemma Ω. Lean finite algebra is separate, not the analytic concentration.
- **Dependencies:** preceding wallii-global-moving-badfamily-exception-20270101.md §§2–4,9,12 (audited #180); Montgomery–Vaughan 1973 Thms 1,2; Rosser–Schoenfeld explicit prime count; ordinary PNT/Mertens; for §5 only, Bombieri–Vinogradov.

## 1. Strict improvement of the entire balanced-sector exception exponent

The parent bound O_ζ(X^(62/105+ζ)) for distinct N admitting actual BadFamily(P,N), P^(5/3)≤N≤P², can be improved to

    # {even N≤X: ∃ prime P, P^(5/3)≤N≤P², BadFamily(P,N)}
         = O_ζ(X^(1473/2500+ζ)),    1473/2500 = .5892.

This is strictly smaller than .590476190476, not a singleton exclusion. Proof: dyadic moving P∈[Y,2Y], L=log Y, fixed 0<ε≤1/3 and N≤P^(2−ε). Replace η=ε²/14 by η=(81/1000)ε², cutoff Q=Y^(1−η), U=Y^η. Keep all other notation of the parent. Its dimension-two Selberg proof bounds the number per cofactor b in [A,B] by

    (8+o_ε(1)) Y/[b c_(Nb) log²(Y/b)] + O(Y/(b L^8)),
    A=(N−Y)/(2Y), B=N/Q.

The earlier proof replaced log(Y/b) by the worst endpoint. Instead let R_N(b)=1_(b,N)=1/(b c_(Nb)). The parent proves, uniformly for A≤t≤B,

    Σ_(A≤b≤t) R_N(b)=log(t/A)+O(A^−1/2 exp(O(√L))(1+log(B/A))).

Abel partial summation with increasing f(b)=log^−2(Y/b) costs at most twice sup f times the uniform error. After dividing by m≥Y/L−1, the normalized terminal mass (weights log q/L≤1+o) is at most

    (8+o_ε(1)) L ∫_A^B db/[b log²(Y/b)]
      = 8 L[1/log(Y/B)−1/log(Y/A)] + o_ε(1)
      ≤ 8η/[ε(ε−η)] + o_ε(1)
      ≤ 648/973 + o_ε(1).

Here log(Y/B)=(2−log_Y N−η)L, log(Y/A)=(2−log_Y N)L+O(1); log_Y N≤2−ε+O(1/L), so this comparison is uniform at fixed ε. Q²>N eventually since 2η<ε. Sum of the sieve errors is o(Y/L). The low band BT cost is now 2η/(1−η), the middle-band expected mass is 1−2η+o, and actual total mass ≥K−o by the parent repeated-power proof. Thus for every bad height,

    Z(N)≥K−1−2η²/(1−η)−648/973−o
         ≥2/3−162/991000−648/973−o > 1/2500.

The rational margin before errors is 754561/1446364500 > 1/2500. The unchanged sparse collision inequality gives |E_Y|≤2 A_s D0·2500² with A_s≤20 L Q/Y (now U=Y^η gives Y/U=Q), D0≤1.01624 Q/L, and 3 A_s≤1/(2·2500²) eventually. Hence |E_Y|≤255000000 Y^(1−(81/500) ε²), with no numerical Y0 claimed. The upper bound constant 255000000 is rounded upward from 254060000. Relative to parent this trades a smaller discrepancy margin for a stronger power.

For 5/3≤K_P=log_P N≤9/5, partition the compact interval with sufficiently fine mesh as previously. The band [a,b] contributes exponent (1−(81/500)(2−b)²)/a. At b=a=k the exact identity

    2500 k [1473/2500−(1−(81/500)(2−k)²)/k]
      =(3k−5)(135k+176)≥0

permits an arbitrarily small loss ζ by uniform continuity. K_P≥9/5 is covered by the parent's fixed-modulus avoidance fallback O(X^(5/9) log² X), including N=P². The result concerns BadFamily heights, not binary Goldbach exceptions. No use of BV, Proposition F, narrow saturation or Hughes.

## 2. New dyadic high-frequency bound (sieve lane, Shaik audit)

Primary Shaik: *Goldbach representations with a summand at most X^(0.37+ε) for almost all even integers in (X,X+X^(3/4)]*, v2, 30 Dec 2026, https://hexagonmath.org/pdf/2612.03609v2, pp.12–15 (PDF pages 12–15, equations (3)–(6), quadratic charge pp.14–15 in PDF). Read through author's site -> Hexagon record -> PDF; also cites PI's Lemma E and Theorem 15.1 in comparison. The .76107932 result concerns h≈X^(3/8), almost all heights; we do not import it at larger radius. Source check: the author's listed formal composite coefficient is .752629, not the improved paper coefficient. No claim of formal certification of his analytic preprint.

Let L=log X, I any prescribed block (X,X+Y], Y=floor(X^(3/4)), h≈X^α, α∈[1/2,3/5] (including constant factors; at endpoints an o(1) change in α is harmless), m=π(h)−1, Z=h L (or a fixed multiplicative enlargement), a_r=log r/L. All row averages below use odd prime p≤h and n=N−p. For finite divisor sums F0(n)=Σ_d c_d 1_(d|n), possibly nonsquarefree, let μ=Σ c_d/d, b_q=Σ_(q|d)c_d/d, V(x)=m^−1 Σ_p e(−px). Exactly

    F̄0(N)−μ=Σ_(q>1) b_q Σ_(u mod q)^* V(u/q)e(uN/q).

Suppose q≤D and |b_q|≤A0/q. On any shell Q<q≤2Q the direct and dual MV Thm 1 with spacing ≥1/(4Q²) give a squared block-average norm at most

    A0²/m · (1+4Q²/Y)(h/Q²+4).

The primal sum is over m labels in [1,h]. This also holds for truncated shells and non-squarefree denominators. Minkowski over shells above w, J≤2+log₂(D/w), gives

    ||Σ_(q>w) ...||_(L²(I,avg)) ≤ A0/√m ·
      (4√h/w + 2J + 2J√(h/Y) + 8 D/√Y).             (A)

Use all integers for this bound; restricting to even integers cannot increase the exceptional COUNT. This separate use of dual sieve per shell is essential; applying D² uniformly to low frequencies is not justified for the larger radii. The arithmetic band moments are below.

## 3. No BV: a uniform 43% composite-witness proportion at actual radii

Set δ=1/100000, w=X^δ, choose t=3/10 for α≤.59, t=1/3 for α≥.59 (at the split use either), y=X^t. Define S=Σ_(w<r≤y) a_r 1_(r|n), T=Σ_(w<r≤Z) a_r 1_(r|n), V=T−S, H2=Σ_(y<r≤Z) a_r² 1_(r|n), k=Σ_(y<r≤Z)1_(r|n), prime r only. For T,S,H2,k,S², (A) applies with A0=O(1), D≤max(Z,y²); the only product denominators in S² are pq, coefficients 2 a_p a_q. The prime denominator coefficient is [a_r²+2a_rΣ_(s≠r)a_s/s]/r. Mertens by partial summation yields:
    Erow S=t−δ+o, Var_row S=(t²−δ²)/2+o,
    Erow T=α−δ+o, Erow V=α−t+o,
    Erow H2=(α²−t²)/2+o, Erow k=log(α/t)+o.
These equalities (Erow at fixed N) hold to any fixed positive tolerance outside O(Y X^(-2δ) L^3) endpoints per fixed h, for all sufficiently large X. Indeed 4t<.75+α with uniform slack ≥1/150, and Z²/(Ym)=O(X^−.15 L³); other terms in (A) are O(X^(-2δ) L^3). Mertens errors tend to zero uniformly on the compact α range. The positive tolerance is fixed before increasing X, not claimed to be a uniform power-sized error.

Omitted small prime-power mass B=Σ_(r≤w) a_r v_r(n) has deterministic row mean ≤2δ/(1−δ/α)+o<.0000201. For first powers use MV-BT r∤N and weighted Mertens. If r|N only p=r contributes, total O(L/m). For k≥2 with r^k≤h^(1/2), use BT with log(h/r^k)≥log(h)/2 and Σ_(r,k≥2) log r/φ(r^k)<∞. For larger r^k use h/r^k+1 over at most O(w L) pairs, negligible after dividing by m; all bounds uniform. The repeated high-prime excess R=Σ_(r>w,k≥2) a_r1_(r^k|n) is also small outside the same exceptional count: for r^k≤D0=X^.55 use (A) since b_(r^j)≤2/r^j, μ=O(1/w), and D0²/(Ym) has power saving. For r^k>D0, averaging over N first for each p gives O(L D0^−1/2+L√X/Y)=O(L X^−1/4); this follows by comparing each k-th power tail with the geometric integral and counting O(L√X) prime powers. Markov gives O(X^.5 L) exceptional heights at any fixed positive tolerance. Thus B+R has row mean <.000023 outside the stated exceptions (take R<.000002).

Write x=Erow 1_A with A the smooth row event P^+(n)≤Z. For α≤.59, T≥1−B−R−o on A and T≥S otherwise, so

    α−δ+small ≥ x+(1−x)(t−δ)−c−Erow(B+R)−small,
    c²≤((t²−δ²)/2+small)x(1−x).

At x=.57 and α=.59, t=.3, in the zero-error case c≥.109 and .109²>.045·.57·.43=.0110295. Both inequalities become stricter for x≥.57. The fixed small omissions above and moment tolerances preserve a margin even at x=.5699; e.g. c≥.1088 while variance≤.04501, giving a strict square contradiction. Hence fraction of nonsmooth rows >.4301.

For α≥.59, use the arithmetic lane's quadratic improvement. Take a=.93, C=2t²=2/9. For each row let v_i denote the distinct upper factors' logarithmic weights. Define
    Qrow=(S−(1−a))²+Σ_i(2a v_i−v_i²−C).
Nonnegative on all rows (the concave summands are positive at t and .6+o). On smooth rows S+Σ_i v_i=1−e with e=B+R+O(log(n)/L−1); the expansion gives Qrow=a²+2Σ_(i<j)v_i v_j−kC−2e(a−Σ_i v_i)+e². Since v_i≥t and k(k−1)t²≥(k−1)C for k≥1, Qrow≥(a²−C)−2a(B+R)−o; for k=0 the inequality holds too. Mean error ≤.000043, since omitted log mass nonnegative up to a uniform o(1). Adding the mean of the upper weights and S variance gives

    1−x ≥ [2a(1−α)−A0+C(log(α/t)−1)−.0001]/(a²−C),
    A0=(1−t)²+t²−α²/2.

Here .0001 covers all errors: 2aErow(B+R)<.000043, the shift from t to t−δ in the square mean is nonpositive (t−1+a>0), and choose each of finitely many fixed moment tolerances sufficiently small so the remaining error <.000057. The numerator without error decreases in α∈[.59,.6] (derivative −2a+α+C/α<0). At α=.6, use log(9/5)>604/1029 from the first two positive terms of 2 arctanh(2/7); then numerator ≥640541/2315250, denominator=57841/90000. Exact margin over .43 times denominator is 2873273/9261000000>.00031. Even after .0001 loss, >.4303 nonsmooth rows. This transfer improves the simple covariance certificate, without higher mixed moments.

Take common geometric grid with ratio 1+10^−4 for h∈[√X,2X^.6], with Z=(1+10^−4)h L on the lower grid point. The grid has O(L) points. Each intervening radius inherits lower point witnesses (Z≥h_actual L), and m_low/m_actual ≥(1+10^−4)^−1−o(1) by PNT. For low band, >.4301/(1+.0001)>.43; for high band even more margin. Remove the prime complements via §4 below; the o(1) loss and grid loss fit these strict margins. Consequently, simultaneously for actual h∈[√N,N^.6], at least **.43 of all odd prime labels have composite complements bearing pairwise distinct q>h L**, outside O(X^(.75−.00002) L^4) even endpoints in every prescribed block. The lower bound is for large X with unspecified threshold; the constants in O are independent of the chosen block and radius. This says much more than absence of all-row smoothness on generic heights, but does not exclude isolated bad N. The exponent .74998 is NOT an improvement of §1's global actual-BadFamily count; the claim is a stronger row density property.

## 4. Prime complements and uniqueness (no extra prime distribution hypothesis)

For even N all rows n=N−p are odd. The dimension-two Selberg square calculation in the parent (cofactor b=1) gives uniform count of p≤h, p and N−p prime, O(h loglog X/(log h)^2)=o(m): choose z=√h/(log h)^5, drop p≤z (o(m)), N−p>z, and use ν(r)=1 if r|N, 2 otherwise. G_N(z)≥c_N[(log z)^2/2−O(log z)] exactly as in parent; c_N^−1≪loglog X follows from Mertens by splitting the primes dividing N at L² (upper tail product bounded using ω(N)=O(L)). Error O(z²(1+log z)²). Therefore nonsmooth prime complements can be discarded. If q>h L divides two rows, it divides nonzero p−p' of magnitude <h, impossible. For h≥√X, q²>N for sufficiently large X, so q unique per row as well. Each composite complement yields N=p+aq with odd a≥3, a≤(X+Y)/(h L). This is still not p+q, nor a bound on the minimum such cofactor.

## 5. BV route: 42% robust property outside O(X^.6 L^4) endpoints per prescribed block

A separate sieve-lane strengthening in exceptional count uses unconditional Bombieri–Vinogradov (effectivity not certified here) on the **label length h**, not on N. Set w=1 for S,T, and t=(α+.59)/4, W=X^.2. The needed standard BV form is Σ_(d≤W) max_(a,d)=1 |π(h;d,a)−Li(h)/φ(d)|≪_A h/(log h)^A, since W≤h^.4 and h→∞; see Bombieri, *Le grand crible dans la théorie analytique des nombres*, Astérisque 18 (1987), §7, and Evertse notes Theorem 11.4.4 for the precise π version. Replacing Li(h) with m costs PNT error times Σ_d≤W 1/φ(d)=O(log W), with arbitrary log saving. For all N let A_d count normalized labels in N mod d, A_d^0=1_(d,N)=1/φ(d). Non-reduced residue classes contain ≤ω(d) prime labels, and removing label 2 costs ≤1; Σ these normalized errors≪W L/m. Thus Σ_(d≤W) max_N|A_d−A_d^0|≪_A L^−A.

The Ramanujan identity
    Σ_u^* V(u/q)e(uN/q)=Σ_(d|q) d μ_Mob(q/d) A_d(N)
makes the contribution of q≤W after substituting A_d^0 differ by at most A0(1+log W)Σ_(d≤W)max_N|A_d−A_d^0|=o(1). For squarefree q the substituted value is the product of e_r=1/(r−1) if r∤N and −1 if r|N. Using the weights a_r, the low main terms of T,S,S² are O(G+G²), where G=Σ_(r≤Z)a_r|e_r|/r=O(loglog X/L) uniformly (split r|N at L²). For R_small (all odd prime powers k≥2, r^k≤X^.55), b_(r^j)≤2/r^j, mean O(1/L), and the primitive low main vanishes for j≥2 because r^j A^0_(r^j)−r^(j−1) A^0_(r^(j−1))=0; j=1 is bounded by O(G). No unweighted k moment is needed in this lane.

Use (A) on q>W. Multiplying squared norm by Y to count exceptions, the dominating terms are D²/m and Yh/(W² m). For S², D²/m≪X^.59 L; for T, D²/m≪X^.6 L³; for R_small, D²/m≪X^.6 L. The other terms are ≪X^.35 L^3 and X^.25 L^3. Tail R as in §3. Thus with any fixed tolerance, T̄≈α, S̄≈t, Var S≈t²/2, R̄≈0 outside O(X^.6 L³) endpoints. If x≥.5799, fix tolerance 10^−5 (individual moment tolerances can be made smaller to ensure variance tolerance). The covariance inequality forces at α=.6, t=.2975,
    c≥.5799+.29749·.4201−.60003=.104845549,
    c²≤(.2975²/2+.00001)·.5799·.4201.
The squared gap is .000209384127742651>0; as α decreases the lower c increases because t has slope 1/4, variance decreases, and x≥.5799 worsens both bounds. Hence >.4201 nonsmooth rows; §4 and the same geometric grid then give **.42 distinct composite witnesses uniformly at every h in the actual balanced-radius range**, outside O(X^.6 L^4) even N in each prescribed block. No EH, no Proposition F. This count is far smaller than the O(X^.74998 L^4) robust-property count in §3, but the guaranteed fraction is slightly weaker and BV prevents an effective starting threshold here.

## 6. Other transfer, negative results and coverage matrix

- **Harmonic lane**: for moments supported on squarefree q≤Dmax with at most two prime factors>w=L^B, sparse endpoints can replace block averaging for Dmax<h/L^8. On shell D<q≤2D write coefficient b_q q, use weighted Cauchy with 1/q. Label energy A_D≤A0²(h+4D²)/(mD). For E of u endpoints with one-signed shell discrepancy≥ρ, dual energy ≤u·2D+u(u−1)(1+(log(2X)/log w)^2) by orthogonality and counting divisors of N−M with ≤2 factors>w. At ρ≈1/L and B≥8, A_D times off-diagonal bound=o(L^−2), hence u≪L³(1+D²/h). Union O(L) dyads gives global count O(L^4(1+Dmax²/h)) at fixed discrepancy tolerance. For S² this can be polylogarithmic if t≤α/4. But for full T, D≈hL violates the needed cutoff: this is an exact remaining diagonal/off-diagonal obstruction, not a pointwise claim.
- **Arithmetic lane**: the stronger Shaik mixed certificate using kU, middle pairs and f(v)=min(C,C/2−t²+2tv), 2t²≤C≤3t², gives fixed-α numerical candidates .5748 at α=.5 and .4996 at α=.55. Not needed for §3; not declared certified uniform. The simple 43% proof already uses no mixed products beyond S².
- **Bibliographic coverage:** Shaik v2 pp.12–15 (primary exact primitive expansion and quadratic charge read); MV *The large sieve*, Mathematika 20 (1973), Thms 1 and 2, pp.119,121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (verified parent); Rosser–Schoenfeld (1962) Cor.1 and Thm.9, https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf (verified parent); Bombieri Astérisque §7 https://www.numdam.org/item/AST_1987__18__1_0.pdf and Evertse Thm 11.4.4 https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf for the π formulation (checked this cycle). No new reflected Hughes Theorem 12 application; the mobility and two-linear-form obstacle is not removed. No Lemma Ω claim; its target differs.
- **CI:** prior c026721 run 53131366795 green, job 164528412920 logs explicitly show both M23CollisionAbsorb axioms lists [propext, Classical.choice, Quot.sound], no forbidden dependency. New M23ShaikQuadratic module on b51cf267 is submitted to existing Lean CI; only declarations actually built with printed axioms may be called certified.
- **Campaign:** active Jan 1. At source check 12:10 UTC, latest visible specialist run 53106682036 (prior audit ac531633/#179, failed two lanes). Known logged estimates $7.075790, conservative planning $10.307790 including failed guards, 14/42 counted, no additional API calls, reruns or cap changes. Next scheduled run 12:27 UTC. No main changes.
- **First unsupported estimate:** uniform pointwise control of actual full middle-band discrepancy at every N/P, or an argument converting a single FirstFailure into enough distinct failures to exceed the sparse-set bound. The high-frequency diagonal remains growing. The arithmetic proportion bounds are unconditional paper estimates, not formal analytic proofs or proof of Goldbach. The numerical checks are finite. The BT cost ledger is unchanged.

## 7. Numerical certificate
The companion `wallii-shaik-transfer-check-20270101.py` ran successfully: exact terminal margin and exponent identities on 1001 rational K, exact covariance gap 209384127742651/10^18, exact 43% numerator margin; 10,400 rational quadratic checks; 28,000 actual reflected rows at scales X=10^4,4·10^4,2.5·10^5,10^6, of which 10,784 had distinct large factors (only finite smoke checks, not the asymptotic proportion). CI run 53137601686 build and forbidden-source step successful at b51cf267; explicit axiom step still running at 12:24 UTC.
