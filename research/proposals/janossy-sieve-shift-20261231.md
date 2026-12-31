# Mur II — arithmetic transfer of the unrestricted count-event certificate and a larger uniform K band

- **Lane/author:** ChatGPT sieve/distribution, independent from paid specialist lanes, PI Idriss Olivier Bado. Date 2026-12-31 UTC.
- **Task:** issue #1 / PR #121, arithmetic transfer of the strict cutoff in 8b6e24c93e750a103aab13004b6c569dc5771ff7.
- **Base main:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Sources: 06834b7f5d9f3311852b97f2cd101d49e1653a98 (whole-product BV switch), 546c4e6da441d5abd3f2254544c60acfcf23e1c7 (uniform harmonic normalization), research/proposals/chatgpt-2026-12-29-wall-II-BV-short-cofactor-tail.md §§1–3 (individual level), research/proposals/chatgpt-2026-12-30-wall-II-largest-prime-dickman.md §1 (arbitrary cofactor subsets); 8b6e24c and exact polynomial c24e6668e3f37f3316b85169e20052a0ef091a15.
- **Status:** unconditional uniform asymptotic exclusion of the old *count* saturation in the I-band, including arbitrary cofactor shape; new exact stronger rational cutoff and a nonzero band of K. Does not imply weighted high-log mass <7/6 for general w profiles, nor close Mur II, Lemma Ω or Goldbach. No effective P0.
- **Assumptions:** classical PNT/Mertens, classical BV (max reduced residue), BT, elementary finite Selberg square. No EH, GRH, shifted-prime PD convergence, Mellin/bilinear conjecture, or paid API.

## Statement

Let P→∞ be prime, N even, K=log_P N, L=log P, m=pi(P)-1. Define I=[1.295,1.414], S an odd prime label ell<=P having a pair of distinct primes sqrt(P)<q<r<=P with s=log_P(qr) in I and qr|N-ell. Such a pair is unique, because s+.5>=1.795>K in the range of this note. Let v=(N-ell)/(qr), w=log_P v.

(1) Uniformly along sequences K→5/3,
   #S/m <= .857388+o(1) < 1000/1161.
(2) Uniformly for K ∈ [5/3, 5/3+39/40000],
   #S/m <= .861290+o(1) < 1000/1161.
The finite certificate compares with the OLD count A=1000/1161 only. It does not assert that this is the critical count for any moving-W profile. The margin in (2) exceeds .0000364. For the wider-margin band K≤5/3+21/40000=.000525+5/3, the upper coefficient is .859492.

## A. The arbitrary-subset weighted switched sieve is already at ordinary BV level

The crucial point is to distinguish a shape-dependent *restriction on the cofactor v* from a restriction on q or r. After fixing v we retain the original prime ell in its single reduced residue class modulo v. There is no need whatsoever to prove a PD law for shifted primes.

Let F(v) be any function of (N,P,v) with 0<=F<=M, supported on v<=P^(1/2-kappa), kappa>0 fixed. For weights counted on unordered high pairs, one has uniformly in N and every such F:
   
   (1/m) Σ_{ell,q<r: qr|N-ell} F((N-ell)/(qr))
   <= (1/L) Σ_v F(v) H(log_P v) R_N(v) + O_kappa(M (1+log L)^3/L),      (A)
   
where q,r are distinct primes >sqrt(P), <=P, H(w)=2/(1/2-w), and
   R_N(v)= 0 if gcd(v,N)>1;
   R_N(v)= S_N /v * prod_{p>2,p|v}(p-1)/(p-2) otherwise,
   S_N=2 C_2 prod_{p>2,p|N}(p-1)/(p-2),
   C_2=prod_{p>2}(1-1/(p-1)^2).
This includes indicator of an *exact* count pattern, i.e. no extra bin factors, and any bounded nonnegative deficit weight. It does not rely on arbitrary signed weights in a sieve.

Proof. Remove ell|N: O(L) prime labels, at most three unordered high pairs per label since N<P^2; each weight <=M. For a remaining tuple gcd(N,v)=1. Fixed v and ell determine n'=(N-ell)/v=qr and hence at most one unordered distinct pair. Drop compositeness and individual q,r restrictions; n' is free of primes <=z_v, where
   
   z_v=floor((sqrt(P)/(v L^B))^(1/2)), B a fixed sufficiently large number.

For all such v, log z_v=(1/2)(.5-w)L+O_B(log L). In particular z_v<sqrt(P). For every squarefree d with (d,N)=1, d|n' is equivalent to ell=N mod vd, even if (d,v)>1. This is the exact congruence, not modulo lcm(v,d). Use f_v(d)=phi(v)/phi(vd) on squarefree d, so f_v(p)=1/p for p|v, otherwise 1/(p-1). Exclude p|N (already irrelevant), including 2. The finite Selberg square
   [Σ_{d<=z_v,d|n'} λ_d]^2, λ_1=1,
is ≥1 on every sifted tuple. Its full prime-count sum has main li(P)/phi(v) times Q=Σ λ_aλ_b f_v([a,b]). Put g(p)=f(p)/(1-f(p)), h(d)=1/g(d), y_d=Σ_{a:d|a} f(a)λ_a. Since 1/f((a,b))=Σ_{d|(a,b)} h(d), Q=Σ h(d)y_d². By finite Möbius inversion λ_1=Σ μ(d)y_d. Cauchy gives minimum Q=1/G_v(z_v), G_v(z)=Σ_{d<=z,(d,N)=1} μ²(d)g(d), attained by y_d=μ(d)g(d)/G. Inverting gives
   f(a)λ_a=μ(a)g(a)/G * Σ_{j<=z/a,(a j,N)=1,(a,j)=1} μ²(j)g(j),
so |λ_a|<=g(a)/f(a)<=2^ω(a). LCM coefficients in the square are bounded by a fixed divisor power independently of N,v and F. All modulus products vd<=v z_v²<=sqrt(P)/L^B. Every modulus k can be produced by at most τ(k) choices of v. Thus the **same absolute summed remainder** for every subset or weight is bounded by M Σ_{k<=sqrt(P)/L^B} τ(k)^C E(P,k), where E(P,k)=max_{(a,k)=1}|pi(P;k,a)-li(P)/phi(k)|. The prime-count BV estimate applies here (not a reflected moving-target variant). Use Cauchy–Schwarz, sum E≪_A P/L^A, sum τ(k)^{2C}E≪P L^c via E≪Pτ(k)/k and the divisor-power harmonic sum. Choose A and B once, so the weighted error is O(MP/L^4). This proof also covers overlapping supports because errors are summed ABSOLUTELY. There is no extrapolation from mass bounds to an arbitrary subset.

For completeness, the Selberg denominator has local g(p)=1/(p-1) for p|v, 1/(p-2) for p∤vN, and 0 for p|N. Write C_v=∏_p(1+g(p))(1-1/p). Convolve μ²g with 1/n: the residual local polynomial is 1+(g(p)-1/p)X−g(p)X²/p. Good local absolute correction is O(1/p²); p|N contributes 1/p. Split these bad primes at L²: small-prime product O(1+log L), logarithmic moment O((1+log L)²), tail log-weighted contribution ≤log N/L². Consequently G_v(z)=C_v log z+O((1+log L)²), uniformly for z≥1 and v,N; C_v≳1/(1+log L). The exact local identity 1/[phi(v) C_v]=R_N(v) for gcd(v,N)=1 follows prime by prime. Also
   Σ_{v<=Y} R_N(v)=log Y+O((1+log L)^3) (Y≥1),                  (B)
uniformly, by the same convolution: factor R_N(v)=S_N/v * Σ_{d|v} h_N(d), h_N squarefree with h_N(p)=-1 if p|N, 1/(p-2) otherwise. The product Σ h_N(d)/d is exactly 1/S_N, the absolute and log moment bounds are as above, and S_N≪1+log L. Extend omitted harmonic main tails with the log moment. Since log z_v ≫_kappa L the denominator reciprocal is H(w)R_N(v)/L times 1+O_kappa((1+log L)^3/L) after including 1/phi(v). The normalization li(P)/m=1+O(L^-2) follows BV at modulus 1. The entire main sum in (A) is O_kappa(M) by (B); hence (A) follows.

## B. Finite harmonic count inversion and the ordinary arithmetic BV/BT moments

Use the exact same positive bins, endpoints (.05,.10,.15,.20,.25,.30,.374,.40,.45,.49,.50), as c24e666. Let B(v) be the vector of counts of DISTINCT primes dividing v in these bins; similarly define n(ell) using N-ell. On S, w≤b+delta<.5, so the high pair has no bin factors, and n(ell)=B(v) exactly. Multiplicities of v's factors enter w, but distinct primes enter all bin counts and their factorial moments.

For fixed multi-index k and interval J in the cofactor w-band, let M_k^P(J)=L^-1 Σ_{v: w∈J} R_N(v) prod_j binom(B_j(v),k_j). Expand each binomial via unordered distinct prime subsets; for their product d, coprime to N, R_N(dt)=R_N(t)/d * (1+O_k(P^-.05)), uniformly in t because every inserted prime exceeds P^.05. Excluding primes dividing N costs o(1) reciprocal mass. Formula (B) gives the joint w-integral [length of J∩(log_P d,∞)] plus uniform O((1+log L)^3/L); if Y<1 there are no terms. Sum over distinct tuples by reciprocal Mertens. Repeated tuple entries have reciprocal-square sum o(1); powers in t are not excluded. The weak convergence to product dt_i/t_i is restricted to positive compact bins, with every endpoint or sum boundary a continuity boundary. For fixed J:
   
   M_k^P(J) → (prod k_j!)^-1 ∫_J ∫_{B_k, s<w} prod dx_i/x_i dw.       (C)

Convergence is uniform over N; for varying interval endpoints it also follows by grid bracketing, since the limiting CDF is continuous. Identity (C) is the exact PD(w) factorial count moment (Bharadwaj–Rodgers Eq. (7), scaled by w); it is a LIMIT OF THE SINGULAR HARMONIC REFERENCE, not a claim of PD convergence on shifted primes. For v<=P^.385 the finite count space is downward closed with 45 patterns (44 in w<=b). Invert the generating polynomial exactly before applying (A), not by subtracting upper bounds for arithmetic row counts. We thus obtain convergence of each harmonic exact count-event measure to Pr_PD(w)(pattern)d w, and can integrate any bounded nonnegative function constant on count events and finitely many w-intervals. H(w) is continuous bounded there. This also gives the entire finite weighted score cap needed below. The independent combinatorial lane gives additional details of this signed inversion.

For unweighted common rows, factorial F_k(n)=prod (n_j)_{k_j} counts ordered distinct tuple marks. After discarding ell|N, tuple product d has gcd(d,N)=1. On any fixed strict region s=sum x_i <=.5-eps, BV with max residue error gives the reciprocal measure prod dx_i/x_i (each d occurs at most |k|! times). For any fixed s<=1-eps, BT gives upper measure 2/(1-s) prod dx_i/x_i. Indeed φ(d)/d→1 uniformly for fixed k and p_i≥P^.05; exceptions p_i|N have reciprocal mass o(1). Partition into fixed boxes and truncate the boundary strip of s=.5 before taking limits; BT dominates the boundary mass and the width tends to zero. This proves the 21 ordinary BV equalities, nine partial BV lower counts, and 53 refined BT upper counts in c24e666. These are *common rows*, not selected only. No exact total-low-log mean assumption is used by this polynomial.

## C. New strengthened rational dual: exact weighted Newton sum before enclosures

Keep the old 83-term polynomial P(n) and coefficients as in c24e666, clipping two negative numerical BT multipliers to zero exactly. Exact enumeration checks all common count patterns having sum n_j lower_j≤42/25, not merely K=5/3: 35,373 patterns, the same downward correction eta=max(0,-min P)=3.826666e-10. Thus P(n)+eta≥0 uniformly at all K≤1.68. Its common expectation E P≤.62200370372555+o(1) by the BV/BT moments of §B and the old interval convolution certificate. Define d(n)=(1-P(n)-eta)_+∈[0,1]. On S, 1≤P(n)+eta+d(n), giving
   #S/m ≤ E P+eta+(1/m)Σ_{S}d(n(ell)).
Apply (A),(C) to bound the last term by ∫_J H(w) E_PD(w)d(B) dw+o(1), for J enclosing actual w. This is precisely the previously missing transfer: it is unconditional, and applies to unrestricted cofactor shapes, not only one-mark-invariant selections.

The old code upper-enclosed all Janossy probabilities independently, then summed positive deficits. To reduce its rounding loss, combine the entire *signed* inversion on the reference first. On the finite downward-closed pattern set, define
   c_k=Σ_{n≤k} (-1)^(|k|-|n|) prod_j binom(k_j,n_j) d(n).
Then d(n)=Σ_{k≤n} c_k prod binom(n_j,k_j), so E_PD(w)d = Σ c_k m_k(w), where m_k(w) are the factorial integrals in (C). This is a finite algebraic identity and is checked for all 45 selected patterns by exact rational arithmetic. There are 38 nonzero terms after combining. For each w-cell, enclose a *single signed sum*: positive coefficients times upper m_k and negative coefficients times lower m_k. This yields sharper interval bounds, not a new LP or a fitted heuristic.

The companion uses the old integer reciprocal cell mesh D=20000 and scale 10^9. Its interval convolution and sum stencils have the same outward errors as c24e666, checked on all k. For W use dW=1/40000, starting at a=379/1500. Compute each cell's expectation upper via exact arbitrary-size integer coefficients and moment upper/lower bounds; multiply by increasing H at the cell's right endpoint and cell width, rounded up at scale 10^18. Clip only using 0≤d≤1. The normalized sums are below signed int64 limit; exact comparison assertions use Python Fraction. The reference loss on [a,b], b=223/600, is ≤.23538390112420 instead of .23819755852911. Total mass upper <.857388, an improvement >.00281.

For moving K=5/3+u, W=K-s+log_P(1-ell/N), so W lies in [a+u-o(1), b+u]. The missing left interval of length o(1) has uniformly o(1) cap by (A),(B). The width b-a=.119 equals 4760 W cells. For any u∈[0,J/40000], [a+u,b+u] is contained in one of the J consecutive windows [a+i/40000,b+(i+1)/40000], i=0,...,J-1, including endpoints of measure zero. Positive upper cell integrals let us compute the largest such window sum exactly. For J=21,38,39, resulting certified count upper bounds are respectively .859492, .861189, .861290. The final inequality is strict against 1000/1161. This extension is stronger than the rough addition of an entire tail with d≤1 and uses no extra distribution result.

## Primary references and precise gap

- Vaughan, *The Bombieri–Vinogradov theorem*, §1, equations (1)–(4) https://personal.science.psu.edu/rcv4/Bombieri.pdf (prime-count form explicitly discussed and partial summation); apply max residue to k=vd, not to arbitrary moving affine primes. Evertse Ch. 11 theorem 11.4.4 explicit π-version was cited in 06834b7; its PDF was inaccessible on today's web retrieval; Vaughan and the inherited audit suffice.
- Montgomery–Vaughan, *The large sieve* (1973), Thm 2 Eq. (1.10), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf : reduced progression interval ≤P and k<P, length P>k. The standard 2P/(phi(k)log(P/k)) bound applies with strict s<1, no long-interval assumption at k=P.
- Bharadwaj–Rodgers arXiv:2402.11884v4 Eq.(7), https://arxiv.org/html/2402.11884v4 : use only exact reference factorial density, derived from PD, not theorem for varying N.
- The earlier PD saturation construction concerns whole Wall II, not merely the critical I-profile; it survives unless a further weighted/global argument is obtained.

**First remaining lock:** control arbitrary weighted I mass and other bands together; count improvement alone excludes the old flat I-saturation profile with count 1000/1161 but cannot establish weighted total <7/6 (since s≤1.414, count .857388 only gives crude 1.21235). Parent lane investigates direct weighted dual. No effective threshold or Lean executable; no paid API calls, workflow re-runs, or changes to main.

**Companion verified:** `research/proposals/janossy-sieve-shift-20261231.py`, commit `35cb68629ab583d45bb00cd6cb6e7678a9fc7963`. Executed Python 3 exact rational assertions; returned count upper 0.8573876052324152 at base, 0.8594914495836589 (21 cells), 0.8611888705800906 (38 cells), 0.8612896082828644 (39 cells). These decimal displays are not the comparison arithmetic.
