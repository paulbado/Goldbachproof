# Mur II — logarithmic gain at the critical high-product cutoff, simultaneous moving coarse bands

- **Author (lane):** ChatGPT harmonic / polymath transfer; PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source 94618112561936b4662fad04e4d80754df4493e7.
- **Task ID:** issue #1 / M2 high-product dispersion, critical cutoff 4/3.
- **Status:** unconditional paper theorem, not yet a Lean proof, not pointwise, not an M2/M3 or Omega closure. The full-power improvement above 4/3 remains open; the logarithmic enlargement here is new relative to the preceding cycle.
- **Assumptions / primary sources:** Baier, *On the large sieve with sparse sets of moduli*, arXiv:math/0512228v1, Thm 1 p.2 and Lemmas 1–4 pp.6–10, https://arxiv.org/pdf/math/0512228 (determinant approach on p.7–10, specialized and reproved below). Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Theorem 1 equation (1.4), p.119, and duality Lemma 1 p.122, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf. Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, Corollary 1 (3.5) p.69, Theorem 9 (3.32) p.71, Theorem 16 (3.42) p.72, https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf. All primary loci opened and read. Selberg quadratic bound is proved directly, including the weights, error and effective denominator. No imported conjectural estimates, no EH, BV, SW or Hughes transfer.
- **Dependencies in branch:** wallii-high-product-coarse-dispersion-20270102.md (notation, decomposition and prior full TV obstruction); wallii-adaptive-tv-20270102.md (proved single-mode global sparse exceptional bound). No result from Lemma Omega is used.

## Statement

P is prime, P >= 2^64 for the explicit spectral estimates below. Write L=log P, g=(1+log log P)/L. Let I be the odd primes at most P, m=|I|=pi(P)-1, and t_q=log q/L. Fix a family D of unordered pairs sqrt(P)<q<r<=P, q,r prime, with d=qr<=Q_*, where P<=Q_*<=P^(27/20). The family and its partition D=D_1 disjoint union ... disjoint union D_J may be arbitrarily chosen as functions of P, but not of the height N. Use the true row incidence C_N(d)=#{ell in I: d divides N-ell}, weight w_d=t_q t_r, and define

    x_j(N)=sum_{d in D_j} w_d C_N(d)/m,
    b_j=sum_{d in D_j} w_d/d,
    W(N)=sum_j |x_j(N)-b_j|.

For any interval of H consecutive integer heights contained in [1,P^B], fixed B>=2, with P^(5/3)/2 <= H <= 2P^(5/3), and any tau >= 4 P^(-.02), sufficiently large P (depending on B, only for the single-mode step), we prove

    #{N:W(N)>=tau}
      <= 20480 P^(.74) + 19,660,800 J g Q_*^2/(P tau^2).       (1)

In particular let eta=g Q_*^2/P^(8/3). If J eta=o(1), (1) implies W=o(1) outside o(H) heights, with a quantitative threshold for all masks constant on the same fixed cells, including masks selected after observing the true incidences. This includes the critical Q_*=P^(4/3); more generally it allows Q_*=P^(4/3) g^(-c) for every fixed 0<=c<1/2, with J growing subject to Jg^(1-2c)=o(1). The previous classical-LS estimate for J=1 had bound O(Q_*^2 log P/(P H)), and hence gave no o(1) at Q_*=P^(4/3).

There is also simultaneous control over every moving rectangular window in the three coordinates (t_q,t_r,t_q+t_r), and over products of monotone [0,1]-valued masks in those coordinates, with endpoints/functions allowed to depend on N. See section 4.

## 1. Explicit sieve for rough denominators in a short progression

For every integer k>=1, invertible residue a mod k, real interval of length u, and integer R>=2, let A count the integers n in the interval with n=a mod k and no prime divisor <=R. Put D_R={squarefree d<=R : gcd(d,k)=1}, G=sum_{d in D_R} 1/phi(d). Then

    A <= (u/k)/G + R^4,
    G >= (phi(k)/k) log R.                                    (2)

Proof: choose weights lambda_d supported on D_R with lambda_1=1. The rough n are majorized by (sum_{d|n} lambda_d)^2. Each lcm[d,e] is coprime to k, and the simultaneous divisibility count differs from (u/k)/lcm[d,e] by at most 1, even for closed intervals. Thus A <= (u/k) Qlambda + (sum |lambda_d|)^2. Since gcd(d,e)=sum_{l|gcd(d,e)} phi(l),

    Qlambda=sum_{d,e}lambda_d lambda_e/[d,e]
           =sum_l phi(l) y_l^2,
    y_l=sum_{d in D_R,l|d} lambda_d/d.

Set y_l=mu(l)/(G phi(l)), l in D_R (zero otherwise); invert by lambda_d/d=sum_{l in D_R,d|l} mu(l/d)y_l. This gives lambda_1=1, Qlambda=1/G, and
    |lambda_d|=d/(G phi(d)) sum_{b<=R/d, squarefree, gcd(b,dk)=1} 1/phi(b) <= d/phi(d) <= d.
So (sum|lambda|)^2<=R^4. For the second part, every n<=R factors uniquely as n=ab with primes of a dividing k and gcd(b,k)=1. Summing 1/n and then extending the a-sum to infinity gives
    log R <= sum_{n<=R} 1/n <= (k/phi(k)) sum_{b<=R,(b,k)=1} 1/b.
Group the last sum by rad(b)=d in D_R and extend each group over all positive b with the same radical. Its full sum is 1/phi(d), proving (2).

Take R=floor(P^(1/32)), P>=2^64. If u/k>=sqrt(2) P^(1/6), then R^4<=P^(1/8)<=(u/k)/log R: the ratio is bounded by (log P)/(32 sqrt(2) P^(1/24)) <=24/(32 e sqrt(2))<1, since max_{y>=0} y exp(-y/24)=24/e. Also log R>=L/64. For k<=P, Rosser–Schoenfeld (3.42) yields k/phi(k)<=5(1+log log P): for k>=16 use e^gamma<1.8 and log log k>=1; for k<16 check the ratio <=3. Thus

    A <= 128 (u/k)*(k/phi(k))/L <= 640 g (u/k).              (3)

This bound is effective and requires no equidistribution of primes in the progression. The cutoff R is deliberately much smaller than the minimum prime factor sqrt(P).

## 2. Sparse fractions for a dyadic high-product shell

Fix any P<=Q<=Q_* and any subset S of the semiprimes d=qr>P in (Q/2,Q] with the same prime-factor restrictions. Let F_S be their distinct reduced fractions a/d modulo 1. Denote by K(Delta) the maximum number of these fractions at circular distance <=Delta from any real center. We prove
    K(1/H) <= 20480 g Q^2/H.                                 (4)

For completeness, here is the exact transfer of Baier's sparse-LS geometry; this also makes its constant effective in our restricted range. Set Delta=1/H. Dirichlet approximation gives alpha=b/rho+z, gcd(b,rho)=1, 1<=rho<=floor(sqrt(H)), |z|<=1/(rho sqrt(H)). One can see the last bound by using denominator <=floor(sqrt(H)) and the pigeonhole bound 1/(floor(sqrt(H))+1) for ||rho alpha||. By symmetry take z>=0; when |z|<Delta, the interval of radius Delta is contained in the two intervals of radius Delta centered at b/rho +/- Delta. Since rho<=sqrt(H), these new offsets are still admissible. It is enough to prove half the RHS of (4) for Delta<=z<=1/(rho sqrt(H)).

Lift each fraction into the real interval [alpha-Delta,alpha+Delta] (one at most, since 2Delta<1), and let
    h=a rho-bd.
Then h!=0 because a/d=b/rho reduced would require d=rho<P<d (rho<=sqrt(2)P^(5/6)<P). Also |h|<=rho Q(z+Delta)<=2rho zQ. Set t=gcd(d,rho), d'=d/t, k=rho/t, h'=h/t. We have gcd(d',k)=1 and gcd(h',k)=1 since
    h' = ak-bd', hence d' = -b^(-1)h' mod k.
The inequality |h-rho z d|<=rho Q Delta confines d' to the interval centered at h/(rho z t) of length u=2 Q Delta/(t z). Indeed u/k=2Q/(rho z H)>=2Q/sqrt(H)>=sqrt(2)P^(1/6). Every d' is R-rough. For each t and h', (3) bounds the number of d' by 640 g *2Q/(rho z H); there is at most one a per d',h'. There are at most 4rho zQ/t nonzero integers h' in the range (floor removed harmlessly). As d is squarefree and both prime factors are >sqrt(P), t=1 or a single such prime dividing rho<P. At most one such prime can divide rho, so sum over eligible t of 1/t<=2. The resulting count is at most
    sum_t (4rho zQ/t)(1280 g Q/(rho z H)) <=10240 g Q^2/H.
The two-center reduction proves (4). No averaging over N or choice of S enters here. Empty shell trivial.

For an explicit L2 operator bound, partition the circle into H equal half-open bins. Each bin has <=K(1/H) frequencies. Color the bins using <=3 colors so adjacent bins on the cycle never share a color; rank the frequencies inside each bin. Frequencies of a fixed color and rank have circular distance >=1/H. Applying Montgomery–Vaughan Theorem 1 in each color/rank gives primal operator norm squared <=2H, and summing over <=3K groups gives <=6HK. By finite-dimensional operator duality, for arbitrary coefficients c_f and any interval of H integers,

    sum_{N in interval} |sum_{f in F_S} c_f e(Nf)|^2
       <= 122880 g Q^2 sum_{f in F_S}|c_f|^2.                 (5)

The saving over classical Q^2 is logarithmic. Crucially we did not assume the much stronger condition of Baier Theorem 2 on all reduced-residue short segments; its N^epsilon loss alone cannot give this critical logarithmic gain. The proof above uses only roughness in a range of length u/k large enough to absorb the small sieve remainder.

## 3. Exact Fourier coefficients and dyadic summation

Put S(y)=m^(-1)sum_{ell in I} e(-ell y), Z_d(N)=d^(-1)sum_{a mod d, gcd(a,d)=1} S(a/d)e(Na/d), and for cell j and shell s put Z_{j,s}=sum_{d in cell j, shell s} w_d Z_d. For high d>P, the actual labels are pairwise distinct mod d, so additive orthogonality yields sum_{a mod d}|S(a/d)|^2=d/m. Consequently the coefficient square sum for Z_{j,s} is <=B2_{j,s}/m with B2_{j,s}=sum_{d in cell j, shell s}w_d^2/d.

We now use a gain not present in the preceding whole-band bound: in each dyadic shell,
    B2_s=sum_j B2_{j,s} <=5/L.                               (6)
Indeed, theta(x)<1.01624 x gives by partial summation sum_{q<=P} t_q^2/q <= sum_{q<=P} log q/(Lq) <=1.01624(1+L)/L <2.033. For each q, r in (Q/(2q),Q/q] and <=P, hence
    sum_r t_r^2/r <= (2q/(QL)) theta(Q/q) <=2.03248/L.
Removing the other restrictions and multiplying proves (6) (unordered pairs counted once originally). Rosser–Schoenfeld (3.5) gives m>=P/(2L). Thus B2_s/m<=10/P. From (5), each dyadic shell has
    sum_N (sum_j |Z_{j,s}(N)|)^2
       <=J sum_j sum_N |Z_{j,s}(N)|^2 <=1,228,800 Jg Q_s^2/P.

Let Q_s=Q_*/2^s and stop at the last Q_s>=P. The shells (Q_s/2,Q_s] cover all high d>P, their upper edges sum <=2Q_*. Minkowski in L2 over the interval gives
    sum_N (sum_j |sum_s Z_{j,s}(N)|)^2
       <=4,915,200 Jg Q_*^2/P.                               (7)
The summation is geometrically weighted, not by an avoidable factor log P.

For the lower frequencies use the exact CRT identity already proved in the parent note:
    C_N(qr)/m -1/(qr)=Z_(qr)(N)+(C_N(q)/m-1/q)/r+(C_N(r)/m-1/r)/q.
Every q here <=Q_*/sqrt(P)<=P^(17/20). Accordingly W(N)<=sum_j|sum_s Z_{j,s}(N)|+H1 T_single(N), where H1=sum_{sqrtP<q<=P} t_q/q<2 and T_single=sum_{sqrtP<q<=P^(17/20)}t_q |C_N(q)/m-1/q|. Parent adaptive-TV theorem, gamma0=1/2, beta=17/20, a=.02, gives at most 20480 P^(2beta-1+2a)=20480 P^.74 exceptional N in [1,P^B] with T_single>=P^(-.02). Its strict hypotheses beta<1, gamma0+beta>=1, a<(1-beta)/2 hold. Off those heights, H1 T_single<2P^(-.02)<=tau/2. Chebyshev applied to (7) at tau/2 gives (1). This last input has its previously recorded sufficiently-large-P qualifier; (2)–(7) are effective at P>=2^64.

## 4. Naturally ordered adaptive masks, including product-window motion

A fixed coarse partition yields simultaneous moving cutoffs without a union over all possible endpoints. Let M>=2 an integer. Partition by a mesh of side 1/M in t_q,t_r (range [0,1]) and u=t_q+t_r (range [0,2]), using a fixed terminal closed-bin convention. There are J<=2M^3 cells. For a band t_q in any interval of length <=1/M its reference mass satisfies
    sum_{pairs in band}w_d/d <= H1 * 1.01624(1/M+1/L)<2.033(1/M+1/L).
This follows from partial summation of theta on a multiplicative interval. The same bound holds for t_r and for u, in the latter case by fixing q and summing r in the corresponding exponent interval of length <=1/M. Boundary conventions may take both adjacent bins at an exact mesh endpoint.

Let B be any box given by three arbitrary intervals in the coordinates (t_q,t_r,u), chosen after observing N. Its full cells and partial cells are disjoint; the partial cells lie in <=12 strips of mesh width 1/M (two endpoints per coordinate, up to two adjacent bins per endpoint). Their combined baseline is <=25(1/M+1/L). For any partial cell A, because actual and reference masses are nonnegative, absolute error on A intersect B is bounded by x_A+b_A<=|x_A-b_A|+2b_A. Therefore
    |sum_{d in B} w_d(C_N(d)/m-1/d)| <= W(N)+50(1/M+1/L).    (8)
This simultaneously handles all boxes, including arbitrary moving product upper and lower thresholds. Layer-cake integration gives the same bound for every separable mask f_N(t_q)g_N(t_r)h_N(u) whose three factors are monotone [0,1]-valued functions (any direction chosen at N), since their superlevel sets are intervals. It also covers arbitrary signed coefficients of magnitude <=1 on the fixed cells without boundary error by (1). Neither claim allows arbitrary unrestricted per-prime or per-modulus masks.

If eta=g Q_*^2/P^(8/3)->0, choose M=ceil(eta^(-1/6)), tau=eta^(1/6). Since Q_*>=P, tau>=P^(-1/9)*g^(1/6) need not dominate 4P^(-.02) for very small Q_*, so generally replace tau by max(eta^(1/6),4P^(-.02)). For the critical and logarithmically enlarged Q_* this replacement is eventually unnecessary. At these latter cutoffs, (1), H>=P^(5/3)/2 and J<=2M^3 give exceptional proportion O(eta^(1/6)+P^(-.9266...)); outside it, (8) bounds all the moving windows by O(eta^(1/6)+1/L). The same holds for even heights in the block (multiplying the fraction bound by at most 3). For any class of such tested windows with reference mass uniformly >=c>0, this is also a relative o(1) error. In particular one may take fixed positive-width exponent windows reaching the critical product cutoff. It is NOT a relative o(1) error for a single dyadic shell, whose mass itself can be O(1/L).

## 5. Numerical verification and first remaining lock

Companion goldbach_spectral0607_check.py uses exact rationals, checks the Selberg weight inversion, lambda_1, pointwise majorant and complete lcm-energy quadratic on 120 random small progression cases, then checks the determinant mapping and independently enumerates hits at 412 rational Dirichlet centers, 1376 primitive fractions, for P up to 251. All checks passed. These tests check the algebra, not the asymptotic density assertions or the extremely conservative large-P threshold. No local lean/lake executable, no Claim Lean verification. No paid API calls, no rerun, no edits to main/workflows.

**First unsupported estimate:** (i) eliminate the exceptional heights, not merely make their proportion vanish; (ii) for beta>4/3 by a fixed positive amount the factor Q_*^2/P^(8/3) still overwhelms g, and the positive proof stops (an improvement in prime-label spectral correlations, beyond rough-modulus density, is required); (iii) pointwise joint M2/M3 and masks varying arbitrarily at each prime remain unproved. Previous full high-product adaptive-TV obstruction is unaffected: it concerns fine masks, whereas here all boxes are coarse in at most three numerical order coordinates. No inference to Lemma Omega or to Goldbach is made.

### Additional sharpness audit: why only a logarithmic saving is available from a uniform sparse large sieve

For fixed distinct 1/2<a<b<1 (so 2P^a<P^b and 2P^b<P eventually), consider all q in (P^a,2P^a], r in (P^b,2P^b], and set beta=a+b, Q=4P^beta. These are actual allowed high semiprime denominators in (Q/4,Q]. Rosser–Schoenfeld (3.5)–(3.6), primary locus p.69, give pi(2x)-pi(x)>=x/(2 log x) for x>=e^5: indeed 2/(1+log 2/log x)-1.25506>.5. Thus there are at least P^beta/(4L^2) distinct products, each contributing phi(qr)=(q-1)(r-1)>=P^beta/4 reduced fractions. The total number F is >=P^(2beta)/(16L^2). For any integer H>=1, divide the circle into 8H equal bins. Some bin contains at least F/(8H) such frequencies. Let alpha be its center and a_n=e(-n alpha), 1<=n<=H. For every frequency f in that bin, each real part Re(e(n(f-alpha))) is >=cos(pi/8)>1/sqrt(2), so |sum_n a_n e(nf)|^2 >=H^2/2. The squared operator norm of the primal large sieve on this family is therefore at least F/16>=P^(2beta)/(256L^2)=Q^2/(4096L^2). Duality gives the same lower bound for arbitrary spectral coefficients.

Hence no sparse large sieve bound valid for arbitrary coefficients on all these high semiprime fractions can beat Q^2 by a fixed power of P (even if H is a Wall-II block length). In particular a power-saving continuation past beta=4/3 cannot come only from uniformly sharpening this LS operator norm. It would have to exploit the special arithmetic coefficient S(a/d), or a finer geometric/weighted partition with genuinely smaller mass. This is a lower bound on the unrestricted operator, NOT on the actual prime-label discrepancy and not a counterexample to a stronger actual M2 estimate.
