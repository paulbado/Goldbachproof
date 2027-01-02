# Addendum — growing-band early-record counterfeit at density order 1/loglog P

- Lane: arithmetic, PI Idriss Olivier Bado; 2027-01-02 09 cycle.
- Source: PR #121 3d68b4a0425594a2633ecbb308a031240159d845, same-cycle `wallii-early-record-deficient-counterfeit-20270102.md` §§2–4 (the baseline proof and verified source locations). This is a stronger quantitative version with an astronomically late threshold.
- Status: unconditional paper deduction with explicit eventual constants; no Lean verification, no claimed numerical threshold or finite extrapolation. No actual BadFamily asserted. No paid calls.

## Theorem

Put L=log P and, for prime P, preceding prime p,

    theta=10^(-12)/(1+log L),    H=P^(17/25)/4,    A=H P^(-theta),
    X=P^(42/25), Q=P/L².

For every sufficiently large prime P there exist at least

    H/51840 = P^(17/25)/207360

distinct even N=3+ph in [P^(5/3),X], with the same single private terminal owner 3 covering every earlier prime rank, and each with at least

    theta P/(1920 L)
       = P / [1.92*10^15 L (1+log L)]                       (6)

genuinely deficient unused labels i with 3<i<p, all their complements composite with prime factors <Q. In the allowed-prime-factor relaxation there is only the record (3,p,h) and its lead p−3>P/2−3. The actual necessary 1−o(1) deficit density remains far greater than the fraction in (6): still no closure. This shows that even an almost-linear count of genuine deficits (losing log P and loglog P) together with every earlier rank cut is insufficient without stronger density or all-row hypotheses.

## Proof

**Uniform construction.** Take h odd in the fixed interval [H,2H] and prime r∈(A,H/8]. As theta L→∞ this interval of r is nonempty for sufficiently large P; r<p, r<Q, and log A≥.6L eventually. Since p>P/2 and P^(17/25−2/3)→∞, every such h gives N=3+ph≥P^(5/3) eventually, while N≤3+2pH≤X and 1<h<P. For each prime i with 3<i<p, the congruence ph≡i−3 mod r gives one odd progression mod 2r; there are ≥H/(2r)−1≥V/4 values of h, where V=H/r≥8. Rosser–Schoenfeld (3.5) plus Bertrand gives at least P/(3L) choices i for large P, thus each r supplies ≥PV/(12L) candidate pairs (h,i).

For these pairs b=(N−i)/r is a positive odd integer >1 with b<2PV. Again remove every b with a prime divisor q≥Q, writing d=b/q≤2VL². Now q≤2PV/d, 3<i<p, i+rdq≡3 mod p. For all d in the range, d<p eventually because V≤P^theta and theta→0. Consequently rd is invertible mod p. Distinct bad (h,i) pairs give distinct (d,q,i) triples after choosing one q: b=dq determines h.

Repeat the determinant-chain proof in baseline §2 with U=ceil(2PV/d)≤3PV/d and D=ceil(sqrt U)<p (as U≤3P^(1+theta)). In D equal bins on [0,p), D+1 residues −rdk mod p give 1≤u≤D, 0<|v|≤p/D, v≡−rdu mod p. Dividing by the gcd (which is <p) preserves congruence and gives a primitive vector. The chain invariant K=ui−vq≡3u mod p is nonzero. Every fixed K defines one consecutive chain in the rectangle; the widths of i and q are ≤p and U, respectively. Thus the number of chains is ≤1+(up+|v|U)/p≤1+D+U/D≤2sqrt U+2. Total lattice size ≤U since the i interval is shorter than p even when q ranges beyond p. Also u,|v|<P, i<P, q≤2PV, hence |Delta|=|uvK|≤3P^(4+theta)≤P^5 eventually. The exact same primitive-slope 4688 two-form Selberg bound from baseline applies with F(Delta)≤100(1+log L), discarding chains of length M<P^(1/8) and using log M≥L/8 on the long chains. Summing over d≤2VL² gives

    B(P,V) ≤ 10 P^(5/8) V L + 4 P^(1/8) V L²
            + 90,009,600 P V (1+log L)(1+log(2VL²))/L².

Indeed U≤3PV/d, sum d^(-1/2)≤2sqrt(2V)L, sum 1/d≤1+log(2VL²); the short chains cost at most 10 P^(5/8)VL+4P^(1/8)VL², and the long-chain total length for each d is ≤3PV/d. These estimates hold uniformly in r and V over the growing band. Divide by PV/L. The first two terms tend to zero, and the limsup of the last is ≤90,009,600*10^(-12)<1/24, since log V≤theta L and (1+log L)(1+log(2L²))/L→0. Thus B(P,V)≤PV/(24L) eventually, leaving ≥PV/(24L) retained smooth pairs for every r. This is the explicit new estimate needed to widen the auxiliary band; a fixed-power broadening without controlling the singular-product factor would NOT give this conclusion.

**Reciprocal-prime sum.** For sufficiently large P,

    theta/10 ≤ sum_{A<r≤H/8,r prime} 1/r ≤ 4theta.          (7)

This follows directly from Rosser–Schoenfeld (3.8),(3.9) (primary Cor.3 p.69, full source and hypothesis audit in baseline §5). There are J=floor(log_2(H/(8A))) complete dyads starting at A, with J≥theta L/(2log2) eventually. Each contributes ≥.3/log x≥.3/L. To upper bound include at most J+1 dyads, each contribution ≤1.4/log x≤7/(3L). Since J+1≤theta L/log2+1 and theta L→∞, (7) follows. No short-interval PNT or progression lower bound is being used. As A³=P^(51/25−3theta)/64>X eventually (51/25−3theta>42/25 by a fixed margin for large P), any three distinct r>A would multiply to >X>N−i; each (h,i) thus occurs for at most two r. Sum of distinct retained pairs ≥PH/(48L)*theta/10=theta PH/(480L).

**Uniform cap.** For each h, the Montgomery–Vaughan Thm 2 (1.10) BT argument in baseline §4 still gives S_h≤(13P/L)*sum 1/r+2≤54theta P/L for large P: indeed r≤H/8≤P^.68/4, (P−1)/r≥P^(8/25), r−1≥r/2, and at most two r can divide N (again A³>X). There are at most H possible odd h in [H,2H]. Fibers with S_h<theta P/(960L) carry ≤theta PH/(960L), leaving ≥theta PH/(960L) pairs in the other fibers. Their uniform cap implies at least H/51840 such fibers. At each, every retained row N−i=rb has all prime bases <Q. The true private-base injection from baseline §4 costs at most pi(Q)≤3P/L³≤theta P/(1920L) eventually (theta L²→∞). Every other retained label satisfies the full actual `Deficient P N i` definition. This proves (6). Meanwhile N−3=ph is composite and P-smooth, and p itself is private by the even nonzero gap bound 2p>P−3. It witnesses all earlier prime ranks. All admissible comparison thresholds depend only on P and the fixed numerical constants above, not on r, b, i, h, or N.

## First unresolved estimate

The growing interval and concrete tiny constant in theta are essential to this transfer: our argument uses a crude worst-case singular product. Removing that factor by determinant-aware averaging, or taking a fixed-power-width r band with a sufficiently strong averaged prime-pair sieve, could potentially give a fixed positive fraction of genuine deficient rows with an extreme terminal owner. Even that would not give all-row BadFamily. Baseline numerical tests verified actual rank, lattice, and deficient structures at moderate P; no finite numerical validation of the astronomical growing-band threshold is claimed, and no analytic result from this addendum has been machine-verified. Neither M2/M3 nor Omega nor Goldbach is proved.

Additional standalone finite lattice diagnostic `wallii-early-record-deficient-growing-band-20270102-check.py` tests the new rectangular vector bounds with V=8 and several d for P=10007, p=9973, r=317, including q intervals longer than p. It verified 253,458 lattice points in 1,054 chains, all nonzero determinant congruences, unit-step chains, explicit chain count, and determinant cap. It does not test the asymptotic theta band or threshold.
