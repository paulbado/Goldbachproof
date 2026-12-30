# Wall II: balanced product splitting with one or two additional prime marks

- Author/lane: ChatGPT, sieve specialist for PI Idriss Olivier Bado, 30 Dec 2026 UTC.
- Source: ed1f6c4, ccec1f2, mixed-LS-bands §§2–6 and adaptive-mixed-polygons. BV arbitrary-subset switch 06834b7 and singular harmonic normalization 546c4e6. Main 715bb7a.
- Status: new local theorem/aggregate inequality with classical inputs and exact margins. It controls a marked subset of the previously unbounded-by-MIX balanced sector, not an unrestricted local cap; global closure not obtained. No paid actions or Lean runtime.
- Literature: multiplicative LS (G. Harcos, [Th.2](https://users.renyi.hu/~gharcos/large_sieve.pdf)), hybrid transfer derived in mixed-LS-bands §3; classical second derivative ([Chiche-Lapierre, Th. 2.1.6](https://spectrum.library.concordia.ca/id/eprint/978881/4/ChicheLapierre_MSc_F2014.pdf)), character-preserving differences proved in source §4; BV prime-count, arbitrary reduced residue ([Evertse, Ch.11 Th.11.4.4](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf)) applied in 06834b7. No additional unverified higher-level distribution theorem.

## Statement

P prime tending to infinity, N even, K=log_P N in [5/3,1.68], Q=P^u,R=P^t and s=u+t. Assume u≤t≤.682, 1.291≤s≤1.364. Mark by either one prime p with exponent b∈[.073,.091], or two distinct primes p_i in fixed exponent bands whose total exponent b lies in [.073,.091] and each exponent is bounded away from zero. In fixed-multiple dyads let q,r and the marks range over arbitrary prime subsets, with q<r in the actual count. Uniformly in N and subsets, every fixed A>0,

    J_mark = sum_(q,r,p_i) #{ell prime≤P: qr*prod_i p_i divides N−ell}
           ≤ (10000/799+o(1)) H_mark + O_A(P/log^A P),
    H_mark=(P/log P)(sum_q 1/q)(sum_r 1/r) prod_i(sum_(p_i) 1/p_i).

If the q,r dyads overlap, drop q<r for the upper bound; q=r terms in this larger sum are harmless. In two-mark application use disjoint exponent intervals [.030,.040] and [.043,.051], so no repeated marks.

## New proof

Expose the unrestricted residual n=(N-ell)/(qr*prod p_i), of exponent W=K−s−b ∈[.211666...,.316]. Group q times the marks in one Dirichlet polynomial A, r in B, n in C. Let lambda=.1598, alpha=.0005, eps=.00001, delta=.00005. Selberg weights are supported on squarefree d0<P^(lambda/2), additionally omitting every prime in the mark dyads (at most two fixed-multiple dyads at positive exponents). Then lcm modulus d of two supported weights is prime to every mark. Also q,r>d, and thus all fixed prime factors are units mod d. The optimal sqrt-sieve square in source §6 works on the downward-closed restricted support: its G_excl(D_s) is log D_s+O(1). Indeed loss from removing mark primes is bounded by (log D_s+O(1)) sum_(mark primes) 1/(p−1)=O(1), by PNT in fixed-multiple intervals. The original inversion proof of |lambda_d0|≤1 and divisor bound on lcm coefficients remains valid (all multipliers in that proof are allowed primes). For omitted/below-sieve prime labels no issue: each original label has at most a bounded number of possible tuples of these fixed positive-exponent factors, so all labels≤D_s cost O(D_s). Above D_s the Selberg square equals 1 at prime labels regardless of the omission.

For every allowed squarefree d≤P^lambda the character splitting of source §2 applies with conductor f=P^a and imprimitive factor e*c=P^x, a+x≤lambda. The unrestricted C length exponent z=W−x is strictly positive. All sums have the same multiplicative character and Mellin sign. Product polynomial A has length exponent l1=u+b and divisor-bounded convolution coefficients; B*C has length exponent K−l1−x, same coefficient property. Both obey source hybrid LS because all supports are fixed-multiple intervals and coefficients arbitrary bounded by a fixed divisor power. Normalized Mellin integrals contribute relative to P at most P^(−a−x+o(1))∑χ∫|ABC|, theta=log_P T≤K−1+eps. For a+x≥alpha use mixed LS between A and B*C. The exponent is exactly

    max(−a−x,(theta−l1)/2−x,
        (theta−(K−l1))/2−x/2, theta−K/2+a−x/2).

Since .682≤l1≤.773 the four negative margins are .0005,.000995,.113495,.00019. Handle f=1 continuous principal integral separately as in source: for theta≤.41 A,B LS relative exponent before −x≤0, so saving alpha; at higher theta rapid integral decay. The remaining argument is for a+x<alpha.

The separate A,B LS exponent before −x is max(−a,(theta−t)/2,theta−(s+b)/2+a)=max(−a,(theta−t)/2), since theta+2a≤.68101<l1. Choose g=(theta−t)_+/2+delta. For theta≤.15 the periodic/Euler estimate of source gives pointwise saving W_min−alpha−.15; for .15≤theta≤.41 ordinary second derivative of log n along residue classes saves min(W_min−alpha−.205,.075). In this range AB exponent=−a. For .41≤theta≤.633, g=delta because theta<t_min=.6455; use one difference of source. Margins in order 3z−theta−a−6g, theta+a−z−2g, z−a−2g are bounded below by

    3W_min−.633−3alpha−6delta=.0002;
    .41−W_max−2delta=.0939;
    W_min−alpha−2delta=.211066....

For theta≥.633 use two differences. The first numerator before losses, 4W−theta−14(theta−t)_+/2, is ≥ min(4W_min−.682,8−4K−4u+3t−4b), since theta≤h+eps and separate branches; u≤t gives lower bound min(4W_min−.682,8−4*1.68−.682−4*.091). Retract 4alpha+8eps+14delta. The second and third margins of source are bounded below by min(.633,t_min)−2W_max−2delta and min(W_min,2−K_max−b_max)−alpha−2eps−4delta. Exact values are 24283/150000, 9/10000, 15821/75000, all positive. Thus C ≪ P^(−g+o(1)); all small-conductor bands save delta uniformly. Absorb divisor/dyadic losses and recover summed remainder O(P^(1−.00001)) as in source. Selberg square gives cap 2/lambda=10000/799 with smoothing limits as in source. No need to divide the original arbitrary cofactor into unrestricted independent factors; the mark is explicitly counted.

## Aggregate balanced density gain

Work in s∈[1.295,1.364], m=pi(P)-1 and w=K−s+o(1). Let E(w)=2/(.5−w), the established cofactor-switched BV upper density over the entire u range, valid for any subset of residual cofactors using 06834b7 and 546c4e6. A single I-pair per row holds here since s> K−.5. Marked upper cap just proved, summed over the marked dyads, implies limiting density at fixed s of marked balanced incidences ≤D(s) times the reciprocal-prime mass of the marks, where

    D(s)=(10000/799) ∫_(s−.682)^(s/2) du/[u(s−u)]
       ≤ D0=(10000/799)*.0345/(.613*.6475)=1.08785765....

This follows from the harmonic Riemann sums in all prime variables; overlapping q,r dyads contribute vanishing normalized measure since O(log²P) dyads rather than O(log³P) in the single-mark case, and similarly for two marks. Integrations of an additive O_A(P/log^A P) cost vanish by choosing A sufficiently large for finitely many dyadic variables. The critical diagonal is thus retained without a false factor 2.

For harmonic cofactor measure `mu_N(v)` of 546c4e6, any fixed tuple of distinct primes in positive exponent bands with product exponent below w contributes local weight prod (dt_i/t_i)dw: use mu_N(d e)=mu_N(e)/d*(1+O(P^(−epsilon))) even if e shares mark factors, and cumulative formula sum_(e≤Y)mu_N(e)=log Y+O((1+log log P)^3). Prime divisors of N in fixed positive exponent bands cost o(1) reciprocal mass. The formula is uniform and proves each fixed moment of distinct marked factors, using rectangle approximation and boundaries of zero harmonic mass.

Take three disjoint mark bands I0=(.073,.091], I1=(.030,.040], I2=(.043,.051], of reciprocal masses l0=log(91/73), l1=log(4/3), l2=log(51/43). Let n_i(v) count distinct primes in I_i dividing v. Marked event M = {n0≥1 OR (n1≥1 AND n2≥1)}. On all cofactors in this strip, w≥.302666... exceeds every product exponent used in the following moments. The elementary integer inequalities

    1_(n0≥1) ≥ n0 − binom(n0,2);
    1_(n1≥1,n2≥1) ≥ n1*n2 − binom(n1,2)*n2 − n1*binom(n2,2);
    1_(intersection) ≤ n0*n1*n2

give lower harmonic fraction

    H0 = l0 − l0²/2 + l1*l2*(1−(l1+l2)/2) − l0*l1*l2.

(The second inequality follows since when both positive RHS=n1*n2*(2−(n1+n2)/2)≤1, checking total 2,3 and ≥4.) Actual marked balanced pairs may count with multiplicities; for an upper bound count all single marks I0 and all two marks I1,I2. This gives marked density ≤D0(l0+l1*l2). Actual unmarked balanced pairs are bounded by the BV switch on complement of M, **even without restricting u**, so at a.e. s total balanced pair density satisfies

    f_bal(s) ≤ E(K−s)*(1−H0) + D0*(l0+l1*l2)
             ≤ E(K−s) − 1.9683.

Indeed E(w)≥2/(.5−(5/3−1.364))=10.1351..., and exact rational checks (atanh series with positive geometric remainder) give H0≥.223131116434, marked term <.293163, and difference E_min*H0−marked term >1.96830. The single mark alone gives saving >1.7478. This is an unconditional aggregate cap on the previously unhandled balanced sector, but not a reduction of the total all-u BV coefficient: unbalanced pairs can occupy the freed measure. Nor does this imply relative cap below 26 per u,s cell. The latest donor table has no consistent cofactor labels yet; the balanced aggregate inequalities alone are too weak to reject such diffuse donor fields. The companion Fraction script executes all exact margins and union constants.

## First remaining lock

Obtain actual unmarked balanced box upper constraints or impose these new mark-conditioned densities jointly with cofactor lifts; high asymmetry t>.8 is the larger uncovered capacity in coordinator's shape integration. Factor splitting by marks is a new support instrument but does not immediately treat that high-asymmetry sector (for t>.8, the unrestricted residual becomes shorter, and C differencing margins must be reoptimized). No conjecture closure, API calls or workflow changes.
