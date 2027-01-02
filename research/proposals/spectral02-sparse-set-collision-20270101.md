# Mur II — sparse-set divisor collision bound removes the interval-length cost

- PI Idriss Olivier Bado, harmonic/polymath lane, 1 Jan 2027 02 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; research #121 head 44fd2cf462fe6263d1836726d7ecbc0e666fcb2a, sprint head 86cdedd9f32c652562981786bc91b06c4fbd649c; issue #1 through 8268868213, #174/#175 audit (predating harmonic01). Mathematical parents harmonic01 db1ed4727cf730967cf488c5ba75da927ed02bed and arith25 28654ee0de74484aa32aa72e8989e1a604e81479. No main edit or paid API.
- Exact status: **new unconditional global exceptional-set cardinal bound**, O(P^.54) instead of O(P^(2/3)log²P) for X≤.04911 on the original K band; independent of interval length, and jointly applies to every polynomially bounded height including arbitrary sparse families. The implication for narrow saturation remains conditional on F and the inherited six-defect hypotheses. No exclusion of individual heights. No finite numerical threshold, due to ordinary BV and asymptotic main term.
- Primary references reopened this cycle: Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973) 119–134, [Theorem 1 equation (1.4), p.119](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) (primal only in new argument); Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, [Thm 9 (3.32), p.71](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf) (uniform θ(x)<1.01624x), plus ordinary BV, BT, Mertens as in harmonic01. This argument uses no high-moment or sparse-moduli theorem, only the classical primal additive large sieve plus an arithmetic collision estimate on the set of bad heights itself.

## 1. New general theorem

Fix B>0, β∈(.5,1), λ>0. Let P be prime tending to infinity, L=log P, m=π(P)−1, ℓ the odd primes ≤P. Write S(x)=m^(-1)Σ_ℓ e(−ℓx), t_p=log_P p, Q=P^β. Let D be any family of distinct semiprime moduli d=pr, p<r odd primes ≤√P and √P<d≤Q. For any real weights |w_d|≤λ t_p t_r (uniform λ) define

    Z(N) = Σ_{d∈D} (w_d/d) Σ_{a mod d, (a,d)=1} S(a/d)e(aN/d).

For any finite set E of distinct integers in [−P^B,P^B] on which |Z(N)|≥δ>0, denote e=|E|. With
    A = Σ_d (|w_d|/d) Σ_{a*}|S(a/d)|²,
    D0 = Σ_d |w_d|,
    C_B = λ(B+1)²/2,
one has the finite inequality

    δ² e² ≤ A [ e D0 + e(e−1) C_B ].                     (1)

More precisely C_B can be replaced by λ/2 · max_{N≠M∈E}(log_P |N−M|)². Empty/singleton exceptional sets satisfy (1) directly. For sufficiently large P in terms of the fixed parameters, A C_B≤δ²/2 and therefore

    e ≤ 2A D0/δ² ≤ 20 λ² δ^(-2) Q²/P.                    (2)

Here the last finite numerical constant is valid once L≥2 and m≥P/(2L) (from PNT); the separate explicit absorption test A C_B≤δ²/2 is essential. More directly A≤5λQ/(2m), D0≤2λQ/L, so it suffices that (5λ² (B+1)²Q)/(4m)≤δ²/2. Eq. (2) does not use interval length or contiguous spacing of E. No hypothesis on prime distribution in large moving APs; δ is fixed independently of P in the asymptotic conclusion.

## 2. Proof of finite sparse-set inequality (new step)

Each Z is real for real weights by conjugate pairing a,−a. Choose σ_N∈{−1,1} with σ_N Z(N)=|Z(N)| (complex phase works too). Write T_E(a/d)=Σ_{N∈E}σ_N e(aN/d). Cauchy–Schwarz with nonnegative weights |w_d|/d gives

    (δ e)² ≤ |Σ_N σ_N Z(N)|²
           ≤ A · Σ_d (|w_d|/d) Σ_{a*}|T_E(a/d)|².

The second factor is bounded by summing over ALL a mod d and character orthogonality:
    Σ_{a mod d}|T_E(a/d)|²
       = d Σ_{N,M∈E:N≡M mod d} σ_N overline(σ_M)
       ≤ d Σ_{N,M∈E:N≡M mod d}1.

Summing d gives a diagonal e D0 and an off-diagonal sum over differences Δ=N−M≠0 of Σ_{d∈D:d|Δ}|w_d|. Bound the latter directly by unique prime factorization:

    Σ_{d|Δ}|w_d|
       ≤ λ Σ_{p<r : p,r|Δ} t_p t_r
       ≤ λ/2 (Σ_{p|Δ}log_P p)²
       ≤ λ/2 (log_P|Δ|)² ≤ C_B.

The sum may include primes not eligible for D; this only increases it. The final inequality uses |Δ|≤2P^B and P≥2. A difference ±1 contributes 0. This is the critical arithmetic gain over applying the dual large sieve to an entire height interval: the sparse set cannot create more than constant total weighted divisor collisions **per distinct pair**, even if it is an adversarial progression with common divisors.

Energy A: partition d into dyads D_j≤d<2D_j, D_j=2^j√P; reduced fractions distinct by unique denominator, separated modulo 1 by ≥1/(4D_j²). Primal MV with sequence m^(-1)1_(n odd prime) on 1≤n≤P gives Σ_{d,a* in dyad}|S|² ≤ (P+4D_j²)/m ≤ 5D_j²/m. Since |w_d|/d ≤ λ/(4D_j), A_dyad≤5λD_j/(4m); sum D_j≤2Q, hence A≤5λQ/(2m). This is the first use of the large sieve. No second interval-length factor occurs.

Diagonal D0: dropping restrictions and using θ(x)=Σ_{p≤x}log p yields

    D0 ≤ (λ/L²) Σ_{p≤√P} log p · θ(Q/p)
       ≤ (λ · 1.01624 · Q/L²) Σ_{p≤√P}(log p)/p
       ≤ (λ · (1.01624)² · Q/L²) (1+L/2).

The last inequality follows by partial summation with θ bound on all x>0. For L≥2 this is <2λQ/L. This calculation avoids an extra logarithm in the cardinal count. Since β<1 and m~P/L, A→0; absorb A C_B against δ² exactly as asserted. This proves (1)–(2). Source of gain is arithmetic collision, not assumed pair independence.

## 3. Application to actual X and new arithmetic target

Define the actual whole X(N) of arith24 for even N≠0. Truncate to D above, w_d=t_p t_r, λ=1. Nonnegative truncation is ≤X; write X_tr=C+E_low+Z via CRT, where C=Σ_d w_d/d and E_low=Σ_p B_p(A_p−1/p), B_p=Σ_{r eligible}w_pr/r. For full truncation √P<pr≤Q, weighted Mertens yields C→1/16−(1−β)²/4. The uniform E_low=o(1) for nonzero polynomial heights uses ordinary maximal-residue BV on p≤P^(.5−η), BT and weighted Mertens on remaining primes p≤√P, and Σ_{p|N}t_p/p=o(1) uniformly |N|≤P^B. Those lower-mode proofs are detailed in harmonic01 §§2–3 and need no alteration. Thus for any fixed c<1/16, β>max(.5,1−sqrt(1/4−4c)) with β<1, the set of all even nonzero integer heights |N|≤P^B with X(N)≤c is contained, at sufficiently large P, in |Z(N)|≥δ for any fixed δ<1/16−(1−β)²/4−c. Eq. (2) proves

    #{N even, 1≤|N|≤P^B, X(N)≤c} ≪_(B,β,c) P^(2β−1).  (3)

At c=.04911 and β=.77 the baseline .049275 leaves margin .000165, take δ=.00008 as in harmonic01: **global O(P^.54)**, with no logarithmic factor, no H term or progression restriction. The power improves to any >.5371393298... by β approaching its strict threshold. In particular near K=5/3 this improves the previous O(P^(2/3)L²) on H~P^K, and the old .54 term is now the entire bound. For all fixed progressions, or any union of arbitrarily chosen residues, simply intersect with the global exceptional set; this cannot exclude a single bad N.

Second application: arith25 Z(.749,.809), to distinguish it from primitive Fourier Z here denote it F_st. For d=pr in the fixed strip .749<log_P d≤.809 use w_d=log_P d−a0 with a0=56/75. Both t_p,t_r> .249; since sum>.749 and both ≤.5, t_p t_r≥.5(.749−.5)=.1245, whereas w_d≤.809−56/75<.063<.1245. Thus λ=1 sufficient; same diagonal and off-diagonal controls as for X. Uniform lower prime modes again follow from BV+BT because |w_d|≤t_p t_r. Its baseline C tends to the reciprocal-prime weighted integral in arith25 §4, certified >.00136068 (rational enclosures in arithmetic checker). On F_st≤.00133214 the discrepancy >.00002854 permits δ=.000014 for large P. Eq. (2) gives global O(P^.618) exceptions independent of H. No independence claimed between X and F_st: their intersection has cardinal ≤min(P^.54,P^.618)=O(P^.54). The two *necessary* conditions on narrow saturation are still conditional on F and the six-defect localization; the two counting results for actual prime-label statistics are unconditional. The method covers arbitrary subsets of allowed semiprime moduli with weights dominated by log products provided an actual positive baseline margin is available, including simultaneous weighted combinations if justified by separate arithmetic constraints.

## 4. Scope, audit and first lock

Only new ingredient is (1). Its sparse-set argument is robust even under highly concentrated sets (gcd structure included exactly). The off-diagonal upper bound may be wasteful; it is adequate because A≪Q/m=o(1) when β<1, so no refined large sieve, H-based density, assumptions of independence, or AP distribution beyond BV are needed. It does not by itself yield o(1) exceptional heights: with Q>√P the diagonal Q²/P grows. The first missing pointwise mechanism is a proof that the arithmetic six-defect saturation cannot produce an isolated large primitive defect, or a stronger bound exploiting genuine prime labels to beat the surviving diagonal. The broad-b branch is untouched. Goldbach/Mur II not closed. No Lean/lake executable found; companion exact rational diagnostics check primitive Ramanujan energies, signed weighted Cauchy, collision identity/upper bound on actual labels and adversarial height sets, dyadic primal bound. They check finite algebra only; asymptotics are proved above.

Executed companion `spectral02-sparse-set-collision-20270101.py` on P=101,257,1009,2003,4001,10007. All exact rational/integer tests passed: 19 primal dyads, 18 weighted primal totals, 126 signed Cauchy and collision identities, 102510 difference-kernel tests, and 108 finite cardinal inequalities. Both synthetic concentrated progressions and mixed signed weights were included. The asymptotic absorption test is not triggered at these small diagnostic scales; no numerical check of the asymptotic threshold is claimed.

## 5. Quantifier transfer: the prime radius may move with N

Write X_P with the radius subscript to make explicit both label length and pair eligibility. A fixed-radius exception estimate alone does not immediately count heights for which **there exists** an offending radius P. The following transfer uses the nonnegative pair weights and the old BV frontier only.

Let ε>0 be fixed and P',P primes with P'≤P≤(1+ε)P'. Decompose X_(P')(N) into pairs satisfying pr>√P and those in the narrow shell √P'<pr≤√P. For the first group, all pairs are present at radius P, all odd prime labels ≤P' are also present at P, and the weights differ by exactly (log P/log P')². Therefore, writing m(q)=π(q)−1,

    X_(P')(N) ≤ [m(P)/m(P')] (log P/log P')² X_P(N)
                 + Shell_(P',P)(N).                          (4)

The shell is o_ε(1) uniformly in N and the radii, as P'→∞. Indeed d=pr in that strip satisfies d≤√((1+ε)P'). For gcd(N,d)=1, BT gives π(P';d,N)/m(P')≪1/φ(d), with uniform absolute constant for large P' (log(P'/d)≥(.5−o(1))logP'). The resulting sum of t_p(P')t_r(P')/φ(pr) tends to zero by weighted Mertens: the exponent strip lies in .5<t+u≤.5+log(1+ε)/(2logP'), so bound it by the fixed strip .5<t+u≤.5+η for arbitrary fixed η>0, use product measure convergence as in harmonic01, then let η↓0. If gcd(N,d)>1, any prime label in that residue must divide d; at most two labels contribute. There are ≤π(√P')²=O(P'/log²P') possible pairs and weights ≤1/4, so all nonreduced contributions are O(1/logP'). The proof of (4) and this shell estimate needs neither BV at the exact endpoint nor a large-residue AP theorem. It also works if N is negative; application remains to nonzero even heights.

PNT now yields the uniform comparison

    X_(P')(N) ≤ (1+ε+o(1)) X_P(N)+o(1).                    (5)

The o(1) multiplying X_P causes no issue for X_P≤c. Fix c<1/16, c≥0 and β<1 above the strict threshold from §3. Choose c' with c<c'<1/16−(1−β)²/4 and sufficiently small ε>0 so (1+ε)c<c'. For every large dyadic interval [Y,2Y] cover it by O_ε(1) consecutive intervals [y_j,y_(j+1)] of ratio ≤1+ε/4. PNT supplies a fixed prime P_j∈[(1−ε/4)y_j,y_j] for each j and all sufficiently large Y. Then P_j≤P≤(1+ε)P_j for every P in that piece (take ε<1). By (5), if X_P(N)≤c, then X_(P_j)(N)≤c' at one of this finite family of radii, independent of N. If 1≤|N|≤P^B, then |N|≤P_j^(B+1) for all sufficiently large Y. Apply (3) with c',B+1 and the same β, and take a finite union. This proves the stronger fully moving quantifier:

    #{N even: ∃ prime P∈[Y,2Y], 1≤|N|≤P^B, X_P(N)≤c}
        ≪_(B,β,c) Y^(2β−1).                                (6)

No union loss proportional to π(Y). For concrete c=.04911, β=.77, ε=.001, c'=.04920 we have (1+ε)c=.04915911<c'<.049275. Thus O(Y^.54) distinct exceptional heights even allowing radius P to vary freely in its dyadic band. For any fixed B≥5/3, count N≤T for which **some** prime radius P has P^(5/3)≤N≤P^B and X_P(N)≤.04911. Every such P≤T^(3/5), so summing (6) over dyadic Y by a geometric series gives

    #{even N≤T: ∃ such P} ≪_B T^(.324).                      (7)

The finitely many small radii not covered by asymptotic comparison contribute only a bounded number of heights since N≤P^B. Any exponent strictly above (3/5)·.5371393298...=.3222835978... can replace .324 by taking β closer to its infimum and the radius grid correspondingly finer (but with a fixed number of intervals per dyadic scale). Eq. (7) avoids the logical gap of assuming the prime radius is fixed as N varies. It is still an exceptional-count theorem, NOT a deterministic elimination. If F and the remaining narrow saturation assumptions hold in a sequence, the inherited cap eventually forces those heights into this family. No finite threshold for the inherited assumptions asserted.

Additional moving-radius check: 230 exact versions of (4) with common rational approximations to logarithms, preserving normalization factor exactly; 7 nonreduced-shell checks with actual prime labels. All passed on five radius pairs. The comparisons (5)–(7) follow analytically, not from these finite samples.
