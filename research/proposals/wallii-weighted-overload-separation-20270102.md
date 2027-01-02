# Wall II — separating weighted rank-cover examples from actual all-row owner overload
- PI / lane: Idriss Olivier Bado / ChatGPT coordinator, 2027-01-02 12 UTC.
- Source: PR #121 c1191345d2b4d39374ab131052c15c4fca84fc66; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- Status: unconditional finite quadratic majorant; asymptotic sparse-height transfer of an owner-overload upper on ordinary arithmetic heights, uniform over all selected cohorts. Not a pointwise estimate at every N or a Goldbach/Williamson closure. Lean M23OwnerOverload is the finite scalar part (CI checked separately). No paid calls.
- Task: distinguish the necessary weighted lower bound of actual BF, the weighted ordinary rank-cover obstruction, and the separate global owner budget.
- Novelty: weighted rank-cover examples can be selected on the SAME genuine earliest-owner progression with o(m) positive relative overfull debit (at fixed excess threshold). Unlike their large normalized joint weight, this debit is necessarily bounded below at actual BF by the independent all-row mass/reciprocal-budget derivation. This isolates a candidate discriminator. The exceptional-height estimate is weaker than the prior global-moving BadFamily bound; not a numerical improvement to that theorem.

## 1. Optimal finite inequality
For n>=k>=0, u>0, c>1, write z_+=max(z,0).
    (k-cu)_+ <= (n-u)^2/[4(c-1)u].                         (1)
Proof: let d=n-u, a=(c-1)u>0. If n<=cu the left is zero. Otherwise (d-2a)^2>=0 gives 4a(d-a)<=d². Use k<=n. Equality at k=n=(2c-1)u proves 1/4 is optimal.

For q prime with n_q internal owners and u=m/q, the sum of t_q(1-c/(q n_q/m))_+ over any selected subset of owner incidences is bounded by t_q(n_q-cu)_+, since n_q max(1-cu/n_q,0)=max(n_q-cu,0) for n_q>0. Empty owner classes contribute zero without division. No independence is required; multiple prime factors at a center are covered. Restrict t_q=log q/log P in [0,1].

The class deletion loss for normalized multiplicities x,y, decrements d,e>=0, is exactly xy-(x-d)(y-e)=xe+yd-de<=xe+yd, supporting the independent weighted rank-cover proof.

## 2. Global fixed-label variance transfer
Y tends to infinity, L=log Y, I* all odd primes <=1.002Y, m*=|I*|. Use J=[1.25Y^(5/3),1.5Y^(5/3)], H=Y^(5/3)/4, p prime in [Y,1.001Y], P next prime. PNT gives P<=1.002Y eventually and m*/m<=1.003 for m=π(P)-1. Put Q*={q prime: sqrt(Y/2)<q<=2Y/L^5}, n_q(a)=#{i in I*: i=a mod q}, E_q=Σ_a(n_q(a)-m*/q)^2. For fixed c0>1 define
    D(N)=Σ_{q in Q*} (n_q(N mod q)-c0*m*/q)_+.

Primary source: Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), 119–134, Thm 1 (1.4) p.119, §§1–2 pp.122–123, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (primary text audited cycle 11, arbitrary coefficients, consecutive support, circular δ-separation). On each dyad Q<=q<2Q, Parseval and separation>=1/(4Q²) yield
    Σ E_q = Σ (1/q)Σ_{a=1}^{q-1}|Σ_{i in I*}e(ai/q)|²
          <= (1.002Y+1+4Q²)m*/Q.
Summing dyads in Q* gives Σ E_q=O(m*(sqrt Y+Y/L^5)). For even N in J, q odd, a residue occurs at most H/(2q)+2 times. Average nonnegative residue function at most (1+O(q/H))/q times its sum over residues. By (1),
    avg_{even N in J} D(N)
       <= (1+o(1))/(4(c0-1)m*) Σ E_q = O_{c0}(Y/L^5).
Hence F={even N in J: D(N)>m*/L} has size O_{c0}(H/L^3) since m*~1.002Y/L. Choose c0=1.015: 1.02*m>=1.015*m* eventually. For every N outside F and ANY cohort C⊆{odd primes <=P}, any selection of multi-row high incidences sqrt(P/2)<q<=P/(log P)^5 satisfies
    O_1.02(C,N):=Σ_{selected incidences} t_q (1-1.02/(q n_q(C)/m))_+
                  <= D(N) <= m*/L = o(m).              (2)
Comparison uses q in Q*, n_q(C)<=n_q(N mod q), t_q<=1. F is independent of P, selection, and cohort; no random model.

## 3. Fixed earliest-owner residue, simultaneously with high weighted mass
B_p={even N in J: N=3 mod p} are disjoint for distinct p in [Y,1.001Y]: otherwise pp' divides positive N-3<Y². Also |B_p|=H/(2p)+O(1). Except for O_{c0}(Y/L²) primes p, |B_p∩F|<=|B_p|/L, since blocks are disjoint. This is o(Y/L) primes, not just a density over residues.

By the independent weighted rank-cover construction of this cycle, for all but o(Y/L) p, at least |B_p|/200 heights have genuinely smooth internally robust C, selected exact-double G_N and internal normalized joint weight V_P(N)>.16m. Intersect with B_p outside F: eventually at least |B_p|/400 heights retain V_P>.16m and also satisfy (2) for every possible cohort and selection within the cutoff. Full rank cover unchanged (private earliest owner 3, largest prime of N-3 is p); not asserted actual BF.

Thus normalized weight, smoothness on a positive-size cohort and all-rank cover do not force positive owner overload demanded by the actual BF argument. Conversely (2) cannot hold for actual BF in this interval once P sufficiently large, because all-row mass + global reciprocal budget require O_1.02>.0019m for the near-full actual internally peeled core (subject to the separate arithmetic lane paper derivation). A pointwise bound O_1.02<=.0019m uniformly on that actual domain would give a contradiction. No such uniform bound was obtained. Prior stronger global exceptional bound not superseded. No mean-to-pointwise inference.

## 4. Verification and dependency boundary
Only the finite inequalities are formalized here. PNT (D. Zagier, Newman's Short Proof of the Prime Number Theorem, AMM 104 (1997) 705–708) and large sieve remain analytic inputs. Companion finite proof tests use exact rationals, including equality and prime-label slices; they do not extrapolate to infinite heights. No changes to main or paid workflows; no rerun. First analytic lock: pointwise control of positive owner overload on actual near-full core, beyond mean control of ordinary ranks.
