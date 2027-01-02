# Mur II — global internal-owner overload on shared high factors, and nonlinear sparse collision

- PI: Idriss Olivier Bado; arithmetic / combinatorics lane, 2 Jan 2027, 12 UTC cycle.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head c1191345d2b4d39374ab131052c15c4fca84fc66.
- Status: exact finite owner-budget and sparse-collision inequalities, with new uniform necessary pointwise consequences of hypothetical actual BadFamily using previous audited PAPER inputs. No new large-residue distribution theorem, no effective starting threshold, no asserted proof of Goldbach/Mur II/Ω. The exceptional-count theorem for the new nonlinear statistic is unconditional and does not require BadFamily.
- Dependencies: wallii-internal-peeling-core-20270102.md §§2,5; wallii-unweighted-reciprocal-terminal-20270102.md §§5–6 (same-cycle-11 input); wallii-full-high-bathtub-20261231.md §§A–C (the strict >.306 multi-high fraction); docs/hooley-large-residue.md §9 (H++ with its stated framework caveats; terminal incidence cap and endpoint tightness as audited in bathtub §B); ordinary BT, BV and PNT/Mertens. Prior sparse-collision method: spectral02-sparse-set-collision-20270101.md §§1–2 used a signed linear statistic on semiprime moduli. Here we extend this to the positive part of prime owner deficits, varying nonlinearly with N, and derive a GLOBAL coupling on actual shared-high rows. The ordinary-height raw wedges/star/rank obstructions of cycle 11 remain valid; no wedge sparsity estimate is used.

## 1. Exact finite global owner budget

Let I be the odd primes ≤P, m=|I| and L=log P. Work with P tending to infinity through primes, even integer N, K=log_P N in [5/3,42/25]. Suppose an actual BadFamily: every N−i, i∈I, is composite with all prime factors strictly below P. Let C⊆I be the preceding near-full internally robust core: |C|=(1−o(1))m, all factors' maximal prime powers ≤U=P/L^(B+2) with any fixed B>0, and each prime power has at least floor(L^B) other internal owners. Take high primes q>sqrt(P) (a smaller threshold than sqrt(P) is unnecessary). Every high prime has exponent one in C, since q²>P≥U. For every active high q≤U write

    n_q=|{i∈C:q|N−i}|,   x_q=q n_q/m,   t_q=log q/L.

Let C_s be the rows of C with exactly one high prime and C_d its rows with ≥2; row classification refers to the complete actual factorization, not a chosen subset. All active x_q>0. For any c>0 define

    T=Σ_(i∈C) Σ_(q high:q|N−i) t_q,
    S=Σ_(i∈C_s) t_(q_i),
    V_s=Σ_(i∈C_s) t_(q_i)/x_(q_i),
    O_c=Σ_(i∈C_d) Σ_(q high:q|N−i) t_q (1−c/x_q)_+.

Every repeated owner incidence is charged, not just one owner per q. The exact total reciprocal budget and resulting deficit are

    V=Σ_(i∈C) Σ_(q high:q|N−i) t_q/x_q
      =m Σ_(q active) t_q/q,                              (1)
    O_c ≥ T−c V−(S−c V_s).                              (2)

Proof of (1): exchange finite sums and use n_q/x_q=m/q. For (2), apply t ≤c t/x+t(1−c/x)_+ to each multi-row incidence and add. Rows without high factors contribute zero. There is no assumption of disjoint prime fibers, uniformity of their sizes, or independence. The singleton debit S−cV_s is essential: merely bounding S would discard an unavoidable share of the same GLOBAL reciprocal budget. The normalized owner load here uses all internal owners (including the center), not c_q=n_q−1 from the raw wedge count. This is a finite Lean-friendly inequality for arbitrary nonnegative high weights and finite owner incidence, independent of arithmetic.

## 2. New uniform overload bound on actual multi-high rows

Low-prime-power mass ≤(.5+o(1))P over all I by preceding ordinary BV/BT proof (sieve11 §6). Unique factorization on C and uniform log(N−i)=(K−o(1))L give

    T/m ≥ K−.5−o(1),       V/m ≤ .5+o(1).                (3)

The latter follows by (1) and weighted Mertens Σ_(sqrt(P)<q<P) log q/q=(.5+o(1))L. Also exactly the same total high mass lower bound holds for all I up to repeated high-power o(1), since C near-full and all its high primes have exponent one. The previously established full-high bathtub bound hence implies |C_s|/m≤.694+o(1): total actual multi-high fraction has liminf >.306; restricting to C does not turn double-high rows into singleton rows.

For each active q, q∤N, as otherwise only prime label i=q could own it, contradicting its internal multiplicity. Apply Montgomery–Vaughan BT to labels ≤P in residue N mod q, giving

    n_q ≤ 2P/[(q−1)log(P/q)],
    1/x_q ≥ (mL/P)(1−1/q)(1−t_q)/2
          ≥ (1−o(1))(1−t_q)/2,                        (4)

uniformly for q≤U. Precisely MV Thm 2 uses interval start x>0; take x=1,y=P−1, and compare y/log(y/q) to P/log(P/q) by monotonicity for y>e q, which holds uniformly since U=o(P). The factor mL/P→1 by PNT; q>sqrt(P). Therefore for fixed c>0,
    S−c V_s ≤ Σ_(i∈C_s) g_c(t_(q_i))+o(m),
    g_c(t)= t−(c/2)t(1−t).
For t∈[.5,1], g'_c(t)=1+c(t−.5)≥1 and g_c nonnegative for c≤2. The singleton reference cap of bathtub §B is the ALL-ROW unweighted incidence density ≤100/11 on [.8,1], with no limiting atom at 1 (the cited uniform two-root terminal bound). That statement is an inherited analytic input, not a Lean result. For fixed a0=.694, choose z=1−11 a0/100=.92366. Then

    limsup (1/m) Σ_(i∈C_s) g_c(t_(q_i))
       ≤ a0 g_c(z)+(100/11)∫_z^1 (g_c(t)−g_c(z)) dt
       = G_c(a0),
    G_c(a)=a−(11/200)(1+c/2)a²+(121 c/60000)a³.          (5)

Indeed the positive hinge is monotone and supported inside the audited terminal band. For rigorous use of limiting measures, pass to any subsequence where K and singleton fraction converge; the reference bound applies to compact subintervals and terminal endpoint tightness handles t→1. The fixed z and all cited errors are uniform on the K-sector, so this gives the displayed uniform limsup. No full actual-row density law asserted.

Combining (2)–(5) yields

    O_c/m ≥ K−.5−c/2−G_c(.694)−o(1).                 (6)

At c=1.01 the smallest constant (K=5/3) is exactly 5139948044017/750000000000000=.006853264058... . At c=1.02 it is exactly 742114928167/375000000000000=.001978973141... . Thus, uniformly for sufficiently large hypothetical actual BadFamily, C has

    O_1.01 ≥ .0068 m;       O_1.02 ≥ .0019 m.           (7)

In particular more than .0011m actual internal multi-high rows contain at least one prime whose internal owner count exceeds 1.02 m/q: any one row's entire log high mass is at most K≤1.68 and overload contributions vanish at x≤c. This is a genuinely joint requirement on the full-row smoothness, low mass, common owner multiplicities and multi-high incidence, unlike raw wedge abundance. It is not a contradiction.

If instead the core with R=floor(P^.0001) and U=P^(1−.0001)/L² is used, its loss fraction ε≤(2/.116)(−log(1−.0001))+o<.001724225+o, as shown in preceding cycle. Singleton upper a0 remains unchanged (the FULL actual BadFamily is near saturation via the polylog core, independently of the smaller chosen core). Replace T/m≥K−.5 in (3) by T/m≥K(1−ε)−.5. Then the loss in (6) is ≤1.68ε, and at c=1.01 one still obtains O_1.01≥.0039 m for sufficiently large P. Thus robustness to polynomial internal deletions and substantial overload are simultaneous.

## 3. Overload localized strictly beyond the BV square-root boundary

For c=1.01, h=.502=251/500 let O_c(>h) denote the same multi-high overload sum restricted to q>P^h. At any height and for any internal C the overload on a q-fiber is at most

    t_q (n_q−c m/q)_+.

This follows because each multi incidence contributes the same t_q(1−c/x_q)_+ and their number is ≤n_q. By (4) and weighted reciprocal Mertens, uniformly for q∈(sqrt(P),P^h],

    (O_c−O_c(>h))/m
       ≤ ∫_.5^h [2/(1−t)−c]_+ dt + o(1)
       = −2log(1−2(h−.5))−c(h−.5)+o(1)
       ≤ .005996065+o(1).

Use −log(1−u)≤u+u²/(2(1−u)) at u=.004 (exact rational). Subtract from (6) BEFORE rounding to get residual .0008571998..., hence

    O_1.01(>.502) ≥ .00084 m.                           (8)

This localization is for the near-full polylog core. It forces at least .0005m multi-high centers and at least .0004 P^.502 distinct high q>P^.502 whose INTERNAL owner count exceeds 1.01 m/q and which actually divide a multi-high row. To verify the support count, per q use t_q n_q ≤ (2h/(1−h)+o(1))P^(1−h)/L from BT: the function t/[q(1−t)] is decreasing on [P^h,U] for large P because its derivative w.r.t. log q has sign of −1+1/log q+1/log(P/q)<0. Here q≤U ensures log(P/q)≥(B+2) log L→∞. Dividing (8) by this maximum and using m~P/L proves the claimed strict margin (.00084/(2h/(1−h))=.00041665...). This is simultaneous at one actual height N and uses no probabilistic owner model.

## 4. Nonlinear sparse-set collision theorem for the overfull owner statistic

This estimate is unconditional: no BadFamily, no core, no H++ nor BV assumed. Define full-label counts for ALL residues and real x≥1 by

    f_q(a)=|{i∈I:i≡a mod q}|,   E_q=Σ_(a mod q)(f_q(a)−m/q)².
    F_c(P,N)=Σ_(Q0<q≤U, q prime) (log q/L)(f_q(N mod q)−c m/q)_+,  c≥1.

Take Q0=sqrt(P) (or P^.502), U=P/L^(B+2) for fixed B>0, or U=P^(1−.0001)/L². Uniformly U/m→0, P/Q0=o(U), U→∞. For any actual subset C whose high factors are ≤U, O_c restricted to q>Q0 is bounded by F_c(P,N) (monotonicity of n_q in C, and the preceding overload identity). This monotone upper statistic depends only on the full-label residue distribution, not on a choice of core or which rows have other high marks.

Let E be any set of e distinct integer heights in [P^(5/3),P^1.68] with F_c(P,N)≥d m for fixed d>0. Evenness is not needed. For each q, set a_q(a)=# of N∈E in residue a. Positivity, c≥1 and t_q≤1 imply

    d m e ≤ Σ_(q,a) (f_q(a)−m/q)_+ a_q(a).
   
Cauchy–Schwarz, replacing positive-part squared by the actual squared deviation, yields the EXACT finite estimate

    d² m² e² ≤ [Σ_q E_q] [Σ_(q,a) a_q(a)²]
             ≤ [Σ_q E_q] [e π(U)+3e(e−1)].              (9)

For the second inequality, expand the integer collision sum as Σ_q Σ_(N,M∈E)1_(q|N−M). Diagonal contributes at most e π(U). Each distinct N,M has |N−M|<P^1.68, so at most 3 distinct primes >sqrt(P) divide it. This works on any adversarial sparse set E and allows independent overfull residue masks for each q; it is NOT the older signed primitive discrepancy with one phase per N.

By additive character orthogonality
    E_q=q^(-1)Σ_(a=1)^(q−1)|Σ_(i∈I)e(ai/q)|².
Montgomery–Vaughan 1973 Thm 1 (1.4) gives for D<q≤2D a bound
    Σ_(q in dyad) E_q ≤ (P+4D²)m/D.
Use reverse dyads D_j=U/2^(j+1) until D_j≤Q0<2D_j, trimming the last. Their sums satisfy ΣD_j<U, Σ1/D_j<4/Q0, giving
    Σ_q E_q ≤ 4m(U+P/Q0) = (4+o(1))m U.
(MV applies to distinct nonzero reduced fractions, circular separation ≥1/(4D²), and the indicator sequence of odd prime labels in [1,P].) Substitute into (9), use U/m→0 to absorb the coefficient of e², and π(U)~U/log U, m~P/L, with log U/L→1 in the polylog case. Then

    e ≤ (4/d²+o(1)) U²/P                               (10)

in the polylog case. In the polynomial-core case log U/L→.9999, replace 4 by 4/.9999. There is NO interval-length factor or hidden exception-set quantifier. In particular for d=.0068, e≤90000 P/L^(2B+4) eventually; for the localized d=.00084, e≤6000000 P/L^(2B+4) eventually. For d=.0039 and polynomial core e=O(P^.9998/L^4).

This extends an existing sparse-collision method to nonlinear overfull owner sums. It does not beat the repository's earlier power bound for the number of actual BadFamily heights (wallii-shaik-transfer-integrated-terminal-20270101.md §1 gives O(X^(.5892+ζ)) over moving radii). Its advance is a specific necessary structure and a quantitative rarity theorem for the structure itself at ordinary heights. It cannot exclude even one exceptional N; that is precisely the remaining lock. It also does not distinguish all overfull anomalies from actual smooth rows; our implication goes only from actual internally robust all-row family to the overload condition, not converse.

## 5. Primary-source audit / finite validation / limitations

- MV, *The large sieve*, Mathematika 20 (1973), pp.119–134, Thm 1 eq.(1.4) (distinct circularly separated reduced fractions; arbitrary coefficient sequence), Thm 2 eq.(1.10) (BT for coprime residue, interval length greater than modulus), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf. Reopened primary PDF this cycle (pp.119,121; exact theorem statements and proof locations §2 and §§3–6), as well as prior branch audits (spectral02 sparse collision and bathtub). Equation (9) is directly proved here; no theorem for reflected moving moduli imported.
- Existing H++ is in repo docs/hooley-large-residue.md §9; its scope and Mellin/Selberg caveats are preserved. The exact singleton incidence cap ≤100/11 on [.8,1] and endpoint tightness derive from wallii-full-high-bathtub-20261231.md §B; full multi fraction >.306 from §C relies also on cofactor switch §A. These were read at the source SHA and treated exactly as prior PAPER inputs, not re-certified from scratch this cycle. Classical BV and Mertens low-mass argument re-used from sieve11 §6. No source preprint or model agreement is used as proof.
- Analytic starting threshold depends on PNT/BV/H++ etc, not computed. No executable Lean/lake available; no source CI run or kernel claim. Finite (1),(2),(9) can be separately formalized without analytic hypotheses, including the nonlinear positive-part Cauchy rather than substituting a signed linear Fourier statistic. Companion diagnostics: 720 actual-label subset tests, 125,732 actual incidences, 120 nonlinear sparse-set checks, 15,960 non-diagonal height differences. All exact-rational inequalities and constants pass; the finite test substitutes rational t_q approximants (valid for abstract finite identities with arbitrary nonnegative weights) and never certifies asymptotics or assumes a finite actual BadFamily.
- First open estimate: deterministic exclusion of overload mass ≥.0068m at a single actual all-row height, by coupling the positive residue deviation to genuine multi-high rows and core coverage (not merely the full owner statistic or generic wedges). Neither (9) nor any ordinary mean-zero AP bound supplies this. No paid API, rerun or main change.

## 6. Moving-radius quantifier (no union over all prime radii)

The rarity of the load anomaly also holds when P moves within a dyadic interval. For fixed B>0, cover [Y,2Y] by O(1) intervals of ratios ≤1+.0004. By PNT choose a fixed prime P' just above each upper endpoint, within relative factor 1+.0004; every prime P in that interval then has P≤P'≤1.001P. For sufficiently large Y, uniformly m'/m≤1.002 and L'/L≤1.002 (m'=π(P')−1, L'=log P'). Define F'_c' as in §4 with P' labels and lower cutoff Q'_0=√(P')/√1.002 and upper U'=U(P'), c'=1.005. We have U(P)≤U(P') for large P, and q>√P implies q>Q'_0. Since f'_q(a)≥f_q(a) and 1.005×1.002<1.01,

    (f'_q(N)−c' m'/q)_+ ≥ (f_q(N)−1.01 m/q)_+.

Also t'_q=(L/L') t_q. Consequently F'_c'(P',N)≥(L/L')F_1.01(P,N); if the latter ≥.0068m then F'_c'≥.0067 m' since .0068/1.002²>.0067. There is no hypothesis about the movement of the core between P and P'; only full label counts are compared. For §4 at P', broaden the height domain to [1,P'^1.68]; its proof only uses |N−M|<P'^1.68, and four primes >Q'_0 still have product >P'^1.68 for large P'. Dyadic energy bound unchanged asymptotically since P'/Q'_0=O(√P'). A finite union over the fixed grid proves

    #{1≤N≤(2Y)^1.68: ∃ prime P∈[Y,2Y], P^(5/3)≤N≤P^1.68,
                       F_1.01(P,N)≥.0068m}
       = O_B(Y/log^(2B+4)Y).

Therefore for the polylog core this overload statistic, and hence actual BadFamily in that balanced sector, is rare even with moving radius: summing dyads up to T^(3/5) yields O_B(T^(3/5)/(log T)^(2B+4)) distinct heights N≤T. The polynomial core analog with threshold .0039 transfers to .0038 using the same grid, giving O(T^.59988/(log T)^4) since (.9998)(3/5)=.59988. Both are weaker than the prior .5892+ζ bound for actual BadFamily, but are valid counting bounds on the distinctly defined overload anomaly of full-label distributions. No new pointwise exclusion is asserted. The positive-part comparison is exact and does not attempt to transfer individual AP errors between unrelated residues.
