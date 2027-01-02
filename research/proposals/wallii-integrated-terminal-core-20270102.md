# Mur II — terminal-density correction to the low-mass cut; stronger internally weighted and residual bounds

- **Author/lane:** ChatGPT sieve/distribution specialist, PI Idriss Olivier Bado.
- **Date:** 2027-01-02, cycle 12.
- **Source:** PR #121 c1191345d2b4d39374ab131052c15c4fca84fc66.
- **Status:** unconditional asymptotic PAPER derivation of stronger necessary conditions on any actual BadFamily, not existence or closure. Uniform over the compact balanced sector. Also a separate averaged ordinary-height counter-obstruction refinement. Finite rational constants certified by companion checker; no executable Lean for analytic dependencies available locally, no claim that these analytic results are kernel certified.
- **Dependencies:** `wallii-unweighted-reciprocal-terminal-20270102.md` §1 (unweighted terminal pointwise cap, with δ≤.015 unchanged); near-full internal peeling lemma in preceding-cycle note accompanying M23PeelingCore.lean; `wallii-adaptive-reciprocal-wedges-20270102.md` §§2–4 (uniform low-prime-power mass, reciprocal budget and small-residual bound); `wallii-exact-double-wedge-obstruction-20270101.md` exact double-prime mean. All four source proofs available at the pinned commit. PNT and reciprocal-prime Mertens; Montgomery–Vaughan large sieve for optional ordinary-height section (primary The Large Sieve, Mathematika 20 (1973) 119–134, theorem 1 (1.4) p.119, reopened https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf). PNT: D. Zagier, Newman's Short Proof of the Prime Number Theorem, AMM 104 (1997) 705–708 (reopened https://www.ms.uky.edu/~sohum/ma330/files/manuscripts/newman_prime_no_thm.pdf ). No F, no EH, no prime pair independence, no assertion about Hughes or Ω.

## 1. New necessary bound, with simultaneous internal multiplicity

Let P run through primes, N even, L=log P, K=log N/L in [5/3,42/25], I={odd prime labels i≤P}, m=|I|~P/L. Assume actual BadFamily(P,N): each N−i is composite with all prime factors strictly less than P.

Put Q=sqrt(P/2), D=3/200=.015, sigma=29/250=.116, c=2/sigma=500/29. By the prior internal peeling result (take R=floor(L), U=P/L^5), there is a core C⊂I with |C|=(1−o(1))m such that every actual prime power dividing N−i, i∈C, is ≤U and has ≥R OTHER owners in C. All errors here and below are uniform in N in the stated sector. Briefly: delete first powers >U at cost O(m log L/L) by the uniform terminal asymptotic at δ=0; higher powers >U each have ≤P/U+1 labels and there are O(sqrt N log N) such powers. That costs o(m). Peeling all the remaining prime-power classes of size ≤R loses at most R*(π(U)+sqrt(U)log U/log 2)=o(m), since a retired class never reappears. No independence of deletions is needed. In particular for sufficiently large P, every high prime q>Q occurs to exponent exactly 1 in each row of C containing it, because q²>P/2>U.

Let H be the subset of C whose complements have ≥2 DISTINCT primes >Q; h=|H|. Prior low-factor bound treated a row in S=C\H as having up to L high-prime log mass and obtained h/m≥1−1/[2(K−1)]−o(1)≥.25−o(1). We can improve that by observing that a macroscopic fraction of S cannot all use terminal high primes.

For i∈S let a_i=log q/L if it has one high factor q and a_i=0 if none, so 0≤a_i<1. Its low-prime-power log mass is exactly log(N−i)−a_i L, hence at least (K−1+min(D,1−a_i)−o(1))L, by N−i≥N−P. This includes the row without a high factor (then the true deficit is 1). Let J=128 and δ_j=Dj/J, j=1,...,J. Exact finite inequality:
    
    min(D,1−a_i) ≥ D − (D/J) Σ_j 1_{a_i>1−δ_j}.           (1)

Indeed for 1−a_i≥D the sum is zero; otherwise its count is J−floor[J(1−a_i)/D]. This includes exact equality of a threshold, since the comparison is strict. The indicator means a terminal prime factor above P^(1−δ_j), and every counted row contributes to the actual terminal incidence H_{δ_j}(P,N). Thus the previous unweighted reciprocal terminal bound gives for each fixed j
    
    Σ_(i∈S) 1_{a_i>1−δ_j} ≤ H_{δ_j}(P,N)
                             ≤ [c(−log(1−δ_j))+o(1)]m.   (2)

Only 128 fixed parameters occur; taking a maximum of the 128 uniform error functions remains o(1). No uniformity over a growing grid, continuum of δ or a moving δ_j is assumed. Use the audited uniform total low-power log mass ≤(.5+o(1))P = (.5+o(1))mL. Sum (1) over S and insert (2):

    (.5+o(1))m ≥ (K−1+D)|S| − (cD/J)m Σ_j[−log(1−δ_j)] − o(m). (3)

Since −log(1−u)≤u/(1−D) for 0≤u≤D (integrate 1/(1−u)), the finite grid sum is bounded by

    (D/J) Σ_j[−log(1−δ_j)] ≤ D²/(2(1−D))*(J+1)/J =: T_D.

Consequently, defining B0=1/2+cT_D and A_D(K)=1−B0/(K−1+D), we have

    h/m ≥ A_D(K)−o(1).                                       (4)

The minimum over K is at K=5/3 and exactly A_D(5/3)=39418513/149543488 = .263592307... . This improvement holds for a SINGLE hypothetical bad height, with genuine internally closed witnesses; it does not transfer an almost-all result. The grid size 128 is arbitrary but fixed. Letting J→∞ outside the P limit gives slightly larger density by replacing T_D with D+(1−D)log(1−D); we prefer the rational certificate (4). Taking more than .015 as a terminal range is not used, even if prior exponent tests may admit wider domains.

For each center i∈H choose one pair of distinct high primes q_i<r_i dividing N−i. For q appearing in C let n_q=|{i∈C:q|N−i}| and c_q=n_q−1, so c_q≥R. Define
    
    x_i=(L/P) q_i c_(q_i),   y_i=(L/P) r_i c_(r_i).
    
The exact reciprocal budget from prior cycle counts each incidence of a selected prime at most once, so

    Σ_i(1/x_i+1/y_i) ≤ (P/L)(1+1/R) Σ_(Q<q<P)1/q
                    = (log 2+o(1))m.

Two applications of Cauchy combined with xy(1/x+1/y)²≥4 imply

    Σ_(i∈H) x_i y_i ≥ [4 A_D(K)^3/log²2 −o(1)]m > .1524m    (5)

for all sufficiently large actual BadFamily. The strict numerical margin uses exact A_D(5/3) and log2<.6932, certified by the degree-10 Taylor polynomial for exp(.6932) exceeding 2; rational lower for the constant is .152454790907... . Both owner sets are internal, and no label j≠i can belong to both: qr|(j−i), with |j−i| even, nonzero and ≤P−3<2qr. Accordingly (5) is a necessary **normalized weighted internal ordered-wedge** bound, up from .130085..., and every counted wedge has all labels in C. It is not an upper estimate or closure; §3 below shows a corresponding ordinary-height obstruction to interpreting it as a generic contradiction.

## 2. Explicit new residual-localized exponent .0058

Use precisely the prior audited small-residual bound, no new analytic transfer:

    E_beta(P,N)/m ≤ B_beta(K)+o(1),
    B_beta(K)=8 ∫_{0}^{beta} ∫_{1/2}^{(K−t)/2}
                      [1/(a(1−t−a)²)] da dt.

Here E_beta counts labels with SOME pair of distinct high primes >Q and <P, product dividing N−i, residual b=(N−i)/(qr)≤P^beta. This is uniform at every even height in the sector, proved by the preceding two-root short-integer-interval sieve and singular-factor harmonic cancellation. We do NOT re-invoke the old density A(K) or use an averaged count. Since all centers are in C and E_beta counts full original labels, ≥[A_D(K)−B_beta(K)−o(1)]m centers of C have NO pair with such small residual.

New convexity observation: A_D''(K)=−2B0/(K−1+D)^3<0. Meanwhile B_beta'(K)=4∫ f_t((K−t)/2)dt, f_t(a)=1/[a(1−t−a)^2]; derivative f_t'(a)=f_t(a)*(3a+t−1)/(a(1−t−a))>0 on this compact domain for beta≤.0058. Thus B_beta is convex, A_D−B_beta concave, so its minimum on [5/3,42/25] occurs at an endpoint. This is useful because the earlier derivative comparison A'−B'≥0 fails with the modified density/β. No monotonicity assumption needed.

Apply prior certified 128-bin rational upper quadrature to B_beta at BOTH endpoints. To reproduce: for j=0,...,127, set step=β/128, c_j=1−(j+1)step, b_j=(K−j step)/2, a=1/2. The inner integral on that bin is bounded above by

    G(c_j,b_j)=c_j^(-2) log[b_j(c_j−a)/(a(c_j−b_j))]
                  + c_j^(-1)[1/(c_j−b_j)−1/(c_j−a)].

This follows from monotonicity in t of the integrand and decrease of upper endpoint. For ratio R>1 put z=(R−1)/(R+1), bound log R≤2Σ_{k=0}^{15} z^(2k+1)/(2k+1)+2z^33/[33(1−z²)], round G upward to 10^(-12), then sum and multiply 8 step. Exact resulting upper values and margins:

| β | K | Upper bound for B_β(K) | A_D(K)−upper |
|---|---|---:|---:|
| 23/4000=.00575 | 5/3 | 4175976075660467/16000000000000000 | .002593802279... |
| 23/4000 | 42/25 | 17601222287876753/64000000000000000 | .002700934285... |
| 29/5000=.0058 | 5/3 | 2632944017446571/10000000000000000 | .000297905263... |
| 29/5000 | 42/25 | 22195150612037489/80000000000000000 | .000280649882... |

Therefore for sufficiently large hypothetical BadFamily, h_beta≥.0025m for β=.00575 and ≥.00027m for β=.0058. This is robust because each margin is strict; the o(1) is uniform. Choose any high pair per retained center and use the same reciprocal budget (sum over fewer centers only decreases it). Both witness sets are inside C, disjoint as above. Since qr < N/P^beta,

    c_q c_r = P²/(qr L²) * x_i y_i > P^(2+beta)/(N L²) * x_i y_i.

This proves the genuinely new necessary quantitative lower bounds on ordered distinct-label internal wedges with residual>P^beta:

    W_int,.00575 ≥ 10^(-7) m P^(2.00575)/(N L²),
    W_int,.0058  ≥ 10^(-10) m P^(2.0058)/(N L²).              (6)

All labels are in the near-full internally smooth robust core; constants are rationally smaller than 4(.0025)^3/(.6932)^2 and 4(.00027)^3/(.6932)^2 respectively. Earlier raw wedge obstruction already invalidates trying to bound the unweighted count on general cohorts, and (6) does not resurrect that failed route. A valid contradiction needs an assumption genuinely using near-total BadFamily coverage or a coherent rank/deficit restriction.

## 3. Separate referee refinement of the ordinary-height internal weighted counter-obstruction

This is an averaged result for ordinary N, _not_ actual BadFamily or an earliest-owner/FirstFailure rank assertion. It independently checks the simultaneous transfer-lane construction and tightens its nonsmooth-incidence constant. Fix X=P^(5/3), average over even N∈[X,2X], m as above. For all large P this interval lies in the compact K-sector. Put U=P/L^5 and Q=sqrt(P/2). Let C_N be the actual smooth labels (all prime factors <P) with all prime powers ≤U, subsequently peeled until each nonempty retained power class has >floor(L) owners. In contrast to the actual-BF argument, C_N is not near-total. 

Call full-label owner fibers n_q^I(N)=#{i∈I:q|N−i}, n_q^C restricted to C_N. Set high band Q<q≤U. Prior exact-double mean >.2008376358m remains valid with this upper cutoff: removing q in (U,P] costs only o(m) in average by CRT and reciprocal Mertens; the bound on the q-prime-power repetitions is also o(m). Every double center with high primes q,r≤U and no repeated such factors is already smooth, all powers ≤U: the residual b=(N−i)/(qr)≤4P^(2/3)<U, since qr>P/2 and N≤2X. Peeling loses only o(m) at each height. Hence average number of actual exact-double centers inside C_N is ≥(.2008376358−o(1))m.

For the summed owner loss d_q=n_q^I−n_q^C, all deletions other than nonsmoothness cost o(m) incidences averaged: a row contains at most three high primes since four factors >Q have product >2X eventually. First powers >U and <P cost o(m) in average by CRT, and repeated prime powers >U in otherwise smooth rows cost o(m) uniformly by O(sqrt(N)L(P/U+1)). Peeling costs o(m) pointwise. For nonsmooth rows, count q>P^.5/sqrt(2), s≥P, s prime, qs≤2X, s|N−i and q|N−i. Strict endpoint s=P may be included; its cost is negligible. For each i average over even heights is 1/(qs)+O(1/X) because q,s are distinct odd primes. There are O(X/L) such pairs: by PNT/upper Chebyshev bound, π(2X/q)≪X/(q L) for q≤2X/P, then sum_q1/q=O(1). All O(1/X) corrections total O(m/L). By partial summation/PNT on compact positive exponents the double reciprocal sum has limiting value

    J_ns = ∫_{1/2}^{2/3} log(5/3−a) da/a.

Endpoints Q and 2X/P differ from the limiting exponents by O(1/L); including s=P affects o(1). More explicitly λ_P([u,v])=Σ_{P^u<q≤P^v}1/q converges uniformly on compact fixed u,v>0 to log(v/u), so the inner reciprocal sum (above P and below 2X/q) converges uniformly to log(5/3−a) whenever a=log q/L is between .5 and 2/3; endpoint bands have vanishing measure. A simple rigorous upper bound improves the rectangular estimate log(4/3) log(7/6): with t=2/3−a in [0,1/6], convexity implies 1/(2/3−t)≤3/2+3t (chord between endpoints); and log(1+t)≤t−t²/2+t³/3 by integrating 1/(1+t)≤1−t+t². Therefore

    J_ns ≤ ∫_{0}^{1/6}(3/2+3t)(t−t²/2+t³/3)dt
         = 1877/77760 = .02413837448... < 1/36.             (7)

Thus average Σ_{Q<q≤U} d_q ≤ [1877/77760+o(1)]m. CRT error checked without any movable prime AP theorem.

To control the full-owner normalization simultaneously for almost all incidences, let μ_q=m/q, n_q(a)=#{i∈I:i≡a mod q}, E_q=Σ_{a mod q}(n_q(a)−μ_q)^2. By finite Parseval E_q=(1/q)Σ_{h=1}^{q−1}|Σ_{i∈I}e(hi/q)|². On dyadic q∼Y, all h/q distinct reduced fractions are 1/(4Y²)-separated mod 1, so MV (1.4) with coefficients 1_I over interval [1,P] gives Σ_{q∼Y} E_q ≪ m(P/Y+Y). Summing the dyads from Q to U yields Σ E_q≪m(sqrt P+U)=o(m²). For fixed ε=.01, bad residue |n_q(a)−μ_q|>εμ_q has total owners over all such a at most (1/ε²+1/ε)E_q/μ_q (bound n=μ+(n−μ) and use indicator and |n−μ| bounds by squared deviation). Average bad incidences over even N is Σ_q [1/q+O(1/X)]Σ_bad n_q(a)≤(1+O(U/X))O_ε(Σ E_q/m)=o(m). Remove any exact double center having a bad q or r; mean center count still ≥(.2008376358−o(1))m. Good classes satisfy both upper and lower bounds.

For q in the resulting selected pair at i, define v_q=(q/m)(n_q^C−1). It is nonnegative, and v_q≥1−ε−U/m−(q/m)d_q ≥ a−δ_q, where a=1−2ε=.98 (since U/m→0), δ_q=(q/m)d_q. Consequently v_q v_r≥(a−δ_q)_+(a−δ_r)_+≥a²−a(δ_q+δ_r), the latter immediate if one δ≥a and otherwise from expansion. Sum δ_q over selected centers involving q: there are at most n_q^I≤(1+ε)m/q of them because q was required good. Thus its total loss ≤(1+ε)d_q. Averaging the normalized internal weight and using (7) proves

    E_N Σ_selected [(q/m)(n_q^C−1)] [(r/m)(n_r^C−1)]
      ≥ [a²(.2008376358)−a(1+ε) (1877/77760)−o(1)]m
      > .16899m −o(m).                                   (8)

The project normalization (L/P) rather than 1/m changes this by the factor (mL/P)^2=1+o(1). Good q imply direct upper bound v_q≤1+ε, so the displayed sum is bounded by (1+ε)^2m. For instance by taking P large enough that mean >.168m and normalized weight ≤1.03m everywhere, a fixed positive fraction (> .02) of even heights has corresponding weight >.15m; more pertinently >.16m on a fixed positive fraction (> .009, since (.168−.16)/(1.03−.16)>.009). Thus the generic upper estimate at the strengthened .1524 necessary coefficient from (5) fails even for smooth internally robust cohorts and actual internal owner counts. This verifies robustness of the other lane's obstruction with a sharper nonsmoothness constant, without claiming all global rank hypotheses. Counterexamples do not approximate near-total coverage and do not construct actual BadFamily.

## 4. Remaining analytic lock, bibliographic matrix, limitations

| Input | Exact scope checked | Missing step |
|---|---|---|
| Prior terminal reciprocal sieve (§1), source pinned | Uniform even N, δ fixed ≤3/200, σ=.116; includes all prime terminal incidences | Upper control of globally smooth core with rank; no inference to Ω |
| Prior local low-power mass, ordinary BV/BT | Only LOW mass aggregate, no assumed large-residue equidistribution | Coupling missing with med/high deficits |
| Prior small-residual sieve §§3–4 | Pointwise E_beta for β<4/25, divisor harmonic cancellation | Near-full core upper weighted constraint; NOT an averaged-to-pointwise argument |
| Montgomery–Vaughan 1973 Thm. 1 (1.4) | finite arbitrary coefficients, length P, reduced fractions spacing on each dyad | only average ordinary-height counter-obstruction; no single N uniform estimate |
| PNT/Mertens | compact positive exponent intervals and fixed endpoints | no assumptions on prime pair correlation |

The sharper (5) and (6) are genuine necessary bounds obtained by charging a deficit of single-high log mass which was not charged in prior cycles. The generic weighted upper route is obstructed by (8), so next target is the quantitative interaction between the near-total size of C and its weighted owner coherence under actual all-row smoothness and FirstFailure rank. No raw-wedge or generic isolated-cohort sparsity target is reinstated. All constants eventual, no effective P0 established. Analytic results in the pinned branch were audited paper arguments but are not yet formally verified; finite CI cannot establish them. No paid API, no workflow changes, no main edits.

### Finite diagnostics

Companion checker ran successfully: four exact rational endpoint quadrature certificates; exact density and normalized weight margin; exact nonsmooth incidence upper 1877/77760 and averaged weight margin; 3,389 rational layer-cake test arguments including threshold equalities and adjacent points; 200 finite even heights in the actual balanced sector at P=101,251,503,1009,2003, checking internally peeled genuine smooth cohorts with R=1 and U=P−1 (finite diagnostic scale, not asymptotic prescription), 164 selected centers and 460 owner incidences. All finite layer-cake, transfer, loss charging and disjointness tests passed. No observed height was asserted to be BadFamily.
