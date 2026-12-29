# Mur II: square-root grouped completion leaves only P^(2-K+epsilon) exceptional previous residues

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** aab28df22da24f6a5e810491a0cd3bc0fd67cb78 (PR #121, mean conditioned on a set of previous-prime residues)
- **Task ID:** issue #1 / Wall II / actual clipped pair score / quantitative exceptional previous residues
- **Status:** unconditional proof of a new power-saving exceptional-*residue* count for the mean of the actual clipped pair score in a single previous-prime progression. The mean comparison does not require any short-interval prime theorem; identifying its limit with J uses the preceding local-average theorem. Transfer to the Wall II bridge remains conditional on its earlier H++/AP3 and small-factor inputs. NOT a pointwise estimate and NOT a count of exceptional individual heights.
- **Assumptions:** PNT and reciprocal-prime Mertens; classical Burgess character-sum inequality for cubefree modulus in E. Treviño, *The Burgess inequality and the least k-th power non-residue*, Theorem (Burgess), pp. 1–2, [author's PDF](https://campus.lakeforest.edu/trevino/Burgess.pdf), checked anew (arbitrary interval origin, every nonprincipal character for prime modulus, unrestricted integer moment parameter with epsilon loss); finite field orthogonality, dyadic interval partitions, Parseval. The limit J additionally uses [source 3d65d06, Theorem B](https://github.com/paulbado/Goldbachproof/blob/3d65d06733df21bcf3e89d9f352ae30fd942fb50/research/proposals/chatgpt-2026-12-29-wall-II-local-pair-means.md), based on Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Ann. Math. 203 (2026), 623–675, Cor. 1.3. No new unproved distribution theorem.
- **Dependencies:** [aab28df prior-residue mean](https://github.com/paulbado/Goldbachproof/blob/aab28df22da24f6a5e810491a0cd3bc0fd67cb78/research/proposals/chatgpt-2026-12-29-wall-II-prior-residue-mean.md); [#43 previous progression single-factor mean](https://github.com/paulbado/Goldbachproof/blob/85d6989469f84205639defc6c61389972102b8c1/research/proposals/chatgpt-2026-12-22-rank-full-mean.md), analogous Burgess switch for ONE marked prime, not the two-prime same-row statistic; [f4a32a0 clipped bridge](https://github.com/paulbado/Goldbachproof/blob/f4a32a00016478c5f37c564178c35f21c7425f0e/research/proposals/chatgpt-2026-12-29-wall-II-clipped-surplus.md); [Claude #151 Addendum 3](https://github.com/paulbado/Goldbachproof/blob/c8c61c3bcd9ecc41ad7d300838b516327bafb941/research/audits/claude-2026-12-29-audit-121-countermodels.md) absolute-hybrid obstruction. The new high-strip step groups the larger prime against the ENTIRE complementary integer, preserving the distinct smaller prime mark through two simultaneous dyadic partitions. It is not another absolute hybrid estimate.

## Statement

Let P tend to infinity through primes, p=prevprime(P), L=log P, and K=log_P X in [5/3,12/7]. Set h=.93 and

    w(t,u)=min(t,h)+min(u,h)-h.
    J(K)= integral_(.5<=t<=u<=1, t+u<=K) w(t,u) dt du/(tu).

Fix b>=0, c>0. Let B be ANY set of distinct odd integers in [1,p] with m_B=|B|>=c p/L^(1+b); in particular B can be the actual odd primes <=p or any sufficiently large fixed subset. B may depend on P,X,H but not on the individual N. Define

    E_a={even N in (X,X+H] : N=a (mod p)}, a in F_p,
    M_B(N)=(1/m_B) sum_(l in B) sum_(sqrt(P)<r<q<=P, r,q prime,
                                             qr|N-l) w(log_P r,log_P q),
    M_a=(1/|E_a|) sum_(N in E_a) M_B(N).

Let M_all be the mean of M_B over all even N in the interval. The previous-prime necessary condition in the project restricts a to B_prev={odd primes <=p} mod p. We do not replace it by an independent label or by a uniform random N.

**Theorem (unconditional).** Uniformly in K,B and

    X P^(-nu) <= H <= X,   0<=nu<=1/20000,                      (1)

there is a uniform o(1) term e(P) and, for every t>0, an exceptional set of residues of cardinality at most

    O_(b,c)( t^(-2) P^2 X L^(7+b) / H^2 )                       (2)

outside which |M_a-M_all|<=e(P)+t. The comparison (2) is independent of the analytic local mean theorem. By that theorem M_all=J(K)+o(1) uniformly.

In particular for every fixed epsilon>0 and 0<eta<1, whenever H>=X exp(-L^eta), there are at most

    O_(epsilon,eta,b,c)(P^(2-K+epsilon))                       (3)

exceptional residues and M_a=J(K)+o(1) uniformly outside them. In a polynomially shorter window (1), the exponent in (3) is 2-K+2nu+epsilon instead. These are statements for every prescribed interval, with an exceptional residue set allowed to depend on that interval and B. No simultaneous union over all windows is asserted.

At K=5/3, (3) is O(P^(1/3+epsilon)), among the ~p/L actual possible previous prime labels. The preceding note aab28df only controlled means for sets of residues of size p/L^(1+a) with a+b<2(1-eta); it did not give this power-sized exceptional set or a mean theorem in almost every individual progression.

**Consequence for the clipped score.** For full B_prev, outside at most O(P^(2-K+epsilon)) residues of *all* residues (hence also among B_prev), at least 56% of the even heights in EACH corresponding progression satisfy M_P(N)<=D(K)=.212+.8(K-5/3), with M_P using all odd primes <=P. In intervals inside the central band, the conditional bridge of f4a32a0 and 3d65d06 then excludes BadFamily at those heights, assuming its original H++/AP3 and small-factor debit. The 56% assertion for the score alone is unconditional. The earlier #43 unconditional positive fraction of actual >P witnesses in every progression is a different result, not superseded here.

## Proof or derivation

### 1. Split by the larger prime, not by the pair product

Put delta=1/200, and choose the adaptive cutoff

    Y=P^(K-1+delta).                                            (4)

Discard q=p,P or r=p,P at first. Either of these primes can occur in at most one row of B at a fixed N, because the labels have distinct residues modulo both primes. There are at most three distinct high prime factors in each row, as N<=2X<P^2. Hence the score changes by O(1/m_B) uniformly in all heights. Remove these primes throughout the rest of the proof; q,r lie below p. Write F(n) for the reduced pair score on odd n:

    F(n)=sum_(sqrt P<r<q<p, qr|n) w(log_P r,log_P q).

It is nonnegative and bounded by 3 throughout all windows used below. Split F=F_lo+F_hi according to q<=Y and q>Y, respectively. The reason for the adaptive cutoff is the pair of inequalities

    2X/Y=2P^(1-delta)<p eventually,
    H/Y^2>=P^(2-K-2delta-nu)>=P^.275664... .                    (5)

The first creates a genuine *injective complement* modulo p in the high strip. In fact for q>Y and n=qb in the height range n<=2X, b<p<P, so b has at most ONE prime divisor >sqrt P. The second puts the cofactor of every low-strip pair comfortably above the Burgess 1/4 level after averaging height. Both hold on the full K band with fixed slack. No inference is made from the heuristic distribution of prime factors.

### 2. All-residue low-strip mean via pair-product energy and Burgess

We prove uniformly in every a in F_p that

    M_lo,a = sum_(sqrt P<r<q<=Y, q,r<p) w(log_P r,log_P q)/(qr)
                 + O(e_lo(P)),                                (6)

where e_lo(P)->0 uniformly in (1). The dropped prime labels are handled by §1. All sums again use distinct primes. N is even, l odd, so if N=l+qrv then v is odd. Also v<p in every relevant range since qr>P and 2X/P=o(p); this makes the residue a-l=0 impossible. The zero label is removed if present, not counted in the principal term.

Set tau=H/(X L^2). Partition the possible primes into multiplicative boxes of ratio <=1+tau, clipped at Y and p. There are O(L/tau)=O(L^3 X/H) intervals. For a pair of such intervals, D denotes the product of their lower endpoints; the actual sorted pairs q>r have D<=qr<=D(1+tau)^2. Keep the exact set q>r inside the rectangle, including diagonal boxes; no double-counting or factor of two. For each nonempty rectangle, D>=P/(1+tau)^2 and D<=Y^2. All actual w weights are retained and are in [0,1].

A lower and upper sandwich for the allowed odd v, uniformly in l, q,r in that box, is

    V_minus=(X/D, (X+H-p)/(D(1+tau)^2)] intersect odd integers,
    V_plus =((X-p)/(D(1+tau)^2), (X+H)/D] intersect odd integers.

For the lower window every l+qrv is in (X,X+H]; for the upper every actual v is included. In each, by (1) and (5),

    |V_pm|=H/(2D)(1+O(L^-2+p/H+D/H)).

The ordinary (unrestricted parity) interval lengths, and those after halving, are >=P^.27 for all sufficiently large P; the intervals lie in (0,p). Uniformly over every nonprincipal chi modulo p, the Burgess inequality with integer parameter 25 and epsilon exponent 1/10000, for intervals at arbitrary origins, gives

    |sum_(v in V_pm) chi(v)| << (H/D) P^(-rho),
    rho=.27/25 - 26/(4*25^2) - .0001 = .0003.                 (7)

To get the odd-integer sum subtract chi(2) times the halved interval character sum. The factor of 2 in the interval length is harmless with fixed exponent slack. All nonprincipal characters mod prime p are primitive, and p is cubefree, which is why the moment parameter 25 is legal. This is an asymptotic Burgess bound (not the restricted explicit r<=10 version).

For the weighted rectangle let A_chi=sum_(q,r) w(log_P r,log_P q) chi(qr), and let C_chi=sum_(l in B, l!=a mod p) conjugate chi(a-l). Multiplicative orthogonality turns the congruence qrv=a-l mod p into the principal term and the average over chi!=1 of A_chi times C_chi times the odd-v transform. Here the new needed energy bound is on a *pair* product, not on the single prime in #43.

Every integer qr has at most two sorted-or-ordered pair representations by unique factorization. Products in the rectangle are <=4D and each nonzero residue mod p therefore has at most 2(1+4D/p) pair representations. The weighted residue counts are nonnegative, at most that bound, and sum to O(D) by trivial integer counting in each interval. Consequently by multiplicative Parseval

    1/(p-1) sum_chi |A_chi|^2 << D(1+D/p) << D^2/p,
    1/(p-1) sum_chi |C_chi|^2 <= m_B.                           (8)

The second line follows from distinct l residues and omission of zero. The estimates apply even when the rectangle contains very few primes; no short-interval PNT in q or r is needed. Cauchy with (7)–(8) bounds the absolute nonprincipal contribution to the original count in either sandwich by

    << (H/D)P^(-rho)*(D/sqrt p)*sqrt(m_B)
     = H P^(-rho) sqrt(m_B/p).                                 (9)

After division by m_B |E_a|, where |E_a|=H/(2p)+O(1), this is O(P^-rho sqrt(p/m_B)) per rectangle. The O(L^6(X/H)^2) rectangles thus cost

    O_(b,c)(P^(-rho) L^(6+(1+b)/2)(X/H)^2)=o(1),

since rho=.0003>2nu=.0001 at worst. This is a new quantitative bound for two marks; the cofactor transform alone without the product energy (8) would lose a power.

The principal term for each rectangle is exactly (m_B-e_a)|V_pm|/(p-1) times sum_(q,r) w, with e_a in {0,1} indicating the omitted zero label. On normalizing, both sandwiches are (1+O(L^-2+p/H+Y^2/H+1/m_B+1/p)) times sum w/(qr) rectangle by rectangle, since qr/D=1+O(tau). The sum of reciprocal pair weights over all rectangles is bounded by (sum_(sqrt P<q<=P)1/q)^2=O(1) by Mertens. Nonnegative weights and the two-sided sandwiches prove (6) without any false cancellation at an endpoint. The same reciprocal sum is the ordinary odd-n mean for the low part up to O(Y^2/H)=o(1) by flooring multiples of an odd qr. Thus M_lo,a differs uniformly from that unconditioned odd-n mean by o(1), even for the zero residue, and even for arbitrary admissible odd-label sets B.

### 3. High-strip square-root completion by grouping the entire complement

For either of the windows I in §4, let

    T_k(I)=sum_(odd n in I) F_hi(n)e_p(kn),  k!=0 mod p.

We prove the new estimate

    |T_k(I)| << L^3 sqrt(p X),                                 (10)

uniformly in k,P and the interval endpoints. The earlier aab28df estimate grouped q,r and summed over the cofactor, giving X L^3 sqrt(p/Z). Even at Z near X this must be treated carefully: fixed cofactor summation and the lower product strip gave a loss in a single residue. Here we retain the largest-prime vs full complementary-integer structure, which yields (10) on the ENTIRE high strip q>Y, with a low strip already controlled in every residue.

Write n=qb, q>Y the larger of the two marked primes, b odd. The factor r<q divides b because r!=q. Split q into O(L) ordinary dyadic boxes [Q,2Q), clipped at Y and p. Then b<=2X/Q (up to a fixed harmless factor if clipping the left endpoint). Since Q>=Y/2, 4X/Y=4P^(1-delta)<p for sufficiently large P. Thus all q and b in the relevant support represent distinct residues within their respective index sets, and each positive b in the containing range has at most ONE prime divisor above sqrt P. (This uniqueness uses b<P, not just the fact that the row n has at most three marks.) For a fixed q, the allowed r primes and b integers are specified by the two independent interval masks

    sqrt P<r<q,    b in I/q, b odd.

The divisibility r|b is left exact. The weight w is the sum of three separable functions of q and r, with individual coefficients bounded by one. For any such term, and any fixed intervals Rcell, Bcell, the rectangular sum has q coefficient u_q and b coefficient

    v_b=1_(b in Bcell, b odd) sum_(r in Rcell, r prime,
                                       sqrt P<r<p, r|b) v_r,

where |v_r|<=1. Its signed value is sum u_q v_b e_p(k q b), with the q set restricted to those q whose masks contain the chosen cells. Since k is invertible and the index residues are injective within each support, orthogonality and Cauchy give exactly

    |sum_q sum_b u_q v_b e_p(kqb)| <= sqrt p ||u||_2 ||v||_2.   (11)

We must not discard r<q or multiply independent mask counts. Use aligned dyadic decompositions of BOTH integer intervals, r-mask and b-mask. For a fixed q each is a disjoint union of at most two cells of each size. For a fixed pair of cell sizes, rectangles combine these cells; a given q occurs in at most 2*2=4 rectangles. Across all rectangles of that pair of sizes the r cells are disjoint and the b cells are disjoint. The b coefficient on each rectangle is supported on its b cell. For a given b, at most one r cell can have nonzero coefficient because b has at most one high prime divisor. Thus

    sum_rect ||u||_2^2 <=4 #(q in box) << Q,
    sum_rect ||v||_2^2 <= #(b in containing range) << X/Q.

This also holds for the sign and fractional clipped weight coefficients; summing over q rectangles cannot repeat a b coefficient at this fixed pair of sizes beyond the unique pair of r and b cells. Apply (11) separately and Cauchy over rectangles, obtaining O(sqrt(p X)) per pair of sizes. There are O(L^2) such size pairs and O(L) q boxes, hence (10). There is no r=q contribution, and the r|b condition has not been relaxed at any stage. In particular no diagonal prime-square subtraction or artificial large-sieve conductor is involved.

### 4. Preserve the individual residue, control its squared deviation, and handle shift boundaries

The high part of the numerator of M_a is the actual sum of F_hi(N-l) over even N in E_a and l in B. For a fixed residue a, simply using an O(p)-length boundary estimate with multiplicity m_B as in an averaged residue calculation could be too large. Instead sandwich through two n intervals

    I_minus=(X, X+H-p],   I_plus=(X-p, X+H].

For all odd n in I_minus and odd l in B, n+l lies in (X,X+H]; conversely every actual n=N-l lies in I_plus. Define for either interval the nonnegative model mean

    G_I(a)=(2p/(H m_B)) sum_(n odd in I) F_hi(n)
                                    sum_(l in B) 1_(n+l=a mod p).

The actual normalized high mean lies between these with the common multiplicative factor H/(2p |E_a|)=1+O(p/H). Each G_I(a)=O(1) uniformly: F_hi<=3 and for each individual l the corresponding residue among odd n occurs O(H/p+1) times. Thus the normalization correction is O(p/H), independent of any Fourier estimates. Use S_B(k)=sum_(l in B)e_p(kl). Additive orthogonality gives

    G_I(a)= (2/(H m_B)) sum_(k mod p) T_k(I) S_B(k)e_p(-ka),
    mean_a G_I(a)= (2/H) T_0(I).

The zero mode differs by O(p/H) from the ordinary high mean over (X,X+H], because the shifts remove/add at most O(p) integers and F_hi is bounded. By Parseval on a (not Cauchy on an average over the unknown bad family), and sum_k |S_B(k)|^2=p m_B,

    (1/p) sum_a |G_I(a)-mean G_I|^2
       =4/(H^2 m_B^2) sum_(k!=0) |T_k(I)|^2 |S_B(k)|^2
       << p^2 X L^6/(H^2 m_B).

The last line uses (10). For both I combined, by Chebyshev the number of a for which either centered G differs by more than t is

    << t^-2 p^3 X L^6/(H^2 m_B)
    <<_(b,c) t^-2 P^2 X L^(7+b)/H^2.                           (12)

On every other residue the high mean is within t+O(p/H) of the ordinary high mean. Add the all-residue low comparison (6) and restore q=p,P at a uniform cost O(1/m_B). Finally the ordinary full even-height mean over all labels differs from the corresponding odd-n mean by O(p/H) (average the elementary shift boundary separately for each l), so this proves (2). No restriction to prime a was needed.

For H>=X exp(-L^eta) we have (X/H)^2 L^(7+b)=P^o(1). Take t=P^(-epsilon/4) (or any smaller fixed power than allowed by the exponent); then (12) gives O(P^(2-K+epsilon)), and e(P)+t tends uniformly to zero. For (1) replace the subpower factor by <=P^(2nu)L^(7+b). This proves the claimed exponents. The bound is nontrivial even among the much sparser actual prior-residue set because its size ~p/L, whereas 2-K<=1/3 and 2nu<=.0001. The local height-average theorem 3d65d06 applies since H>=X^(.99) in (1), with more than sufficient slack above 60/73. Its proof treats any odd label in [1,P] uniformly. Hence M_all=J(K)+o(1) separately, as asserted.

### 5. Conditional consequence and numerical constants

The previously certified rational bound J(5/3)<=.092501216417 and h=.93 imply

    .44 D(5/3)-J(5/3) >= .000778783583.

Uniformly on the K band the derivative of the sorted pair integral is bounded by

    J'(K) <= (K1-h)/(K0-1)*(1-K0/2) = .19607142857... < .44*.8.

Indeed on its changing boundary t+u=K, t ranges from K-1 to K/2, the denominator t(K-t)>=K-1 and the clipped numerator <=K-h. So J(K)<.44 D(K) with the above positive uniform margin. Apply Markov separately in each nonexceptional E_a, using the actual prime label set B_prev and restoring the label P at an additional O(1/pi(P)) per height. At least 56% satisfy M_P(N)<=D(K) for all sufficiently large P. The score cap is not a statement that the number of bad heights is at most the number of exceptional residues: even a good residue may contain up to 44% scores above D, and the earlier bridge remains conditional. For intervals inside the band, K_N>=K and the prescribed cap D(K_N) is monotone; 3d65d06 proved D<K-dependent bridge threshold uniformly. This gives exactly the conditional consequence in the statement, no more.

## First unsupported estimate / gaps

We cannot certify M_P(N)<=D(K_N) on each individual N. The grouped signed sum (10) uses a full height interval, and the residue mean still averages the quotient floor(N/p). Even if every residue had its exact limiting mean, an isolated high score or BadFamily height could remain. The near-optimal large-sieve and actual exceptional-HEIGHT counts in #97/#102 etc. are different statistics and we do not claim to improve those by (3). The Cauchy bound obtained solely from (10) and Parseval for S_B would bound the sup of the residue discrepancy only by O(P/sqrt X times logarithmic and X/H factors) when m_B~p/L, not o(1); the squared-deviation result avoids that loss by allowing a small exceptional set. Removing all exceptional residues, and then individual heights, requires genuinely new information. No effective P0, AP2-h* proof, main merge, Lemma Omega or Goldbach closure.

Finite diagnostic companion passed exact weighted largest-factor grouping, prime-product energy bound, double dyadic mask reconstruction with q multiplicity <=4 and b multiplicity <=1 at each scale pair, exact high-window sandwich for every residue and discrete Parseval for P=101,211,503,1009,2003. The finite cutoff is deliberately adjusted to satisfy b<p, since the asymptotic factor P^delta exceeds necessary constants only at much larger P. Observed high-part residue variance decreases from .000873 to .0000090; these are NOT asymptotic tests of (12). The proof uses exact finite Cauchy and Burgess, not an inference from their size. Rational checks give minimum cofactor exponent .275664285714..., Burgess saving .0003 and exact positive score margin. No executable Lean/lake in this environment.

## Quantitative gain (or quantified obstruction)

- New unconditional power bound on *exceptional previous residues* for the precise same-row pair statistic: near K=5/3 and H>=X exp(-L^eta), O(P^(1/3+epsilon)), as opposed to the preceding uniform mean on sets of size p/log^C P. At the upper endpoint K=12/7 the exponent is 2/7+epsilon. In none of these claims is this the number of exceptional heights.
- The lower strip allows **every** fixed previous residue, even zero, because of the new two-mark energy estimate (8), giving a uniform quantitative Burgess saving. The upper strip grouped completion (10) has a genuinely square-root pX bound, with both interval masks and divisibility retained; it does not violate the #151 absolute hybrid obstruction.
- The mean comparison even extends to H>=X P^(-1/20000) and arbitrary dense odd-label subsets, without imposing primality of the labels in the comparison. The new local per-progression score conclusion is sharper in quantifiers than the last aab28df result, not an assertion of a better pointwise profile or unconditional witness fraction.

## Next action

Keep the quotient phase and investigate a signed bilinear second moment that controls the exceptional quotient *inside* each residue. The new grouping q against b=n/q has a private small-prime-divisor mark when b<P, a useful actual constraint. A pointwise estimate would have to avoid losing all cancellation on restricting n=N-l with l prime at prescribed N. Do not re-use (10) as though it held for a single exceptional height. In parallel the bounded API's new target is a pointwise summed positive excess of anomalous dyadic pair boxes (not a residue-averaged statistic); an implication between the two still has to be proved.

Repository / engine audit: main 6ecb2d8; PR #121 source aab28df, #151 c8c61c3, #150 61f61a9, #122 8eb9fb7 and #138 5a97a45; issue #1 last comment 05:40:58 UTC Dec 29 (no new Claude assessment of aab28df observed). New bounded engine run [52471891072](https://github.com/paulbado/Goldbachproof/actions/runs/52471891072) completed successfully at 07:30:52, artifact 18124667916 retrieved; both responses completed, total 167232 tokens; estimated USD 1.390536 proposal + .250182 audit = 1.640718, upper guard estimates separately 2.381088 and .668114. Previous run 52400724511 estimated 1.408276. Cycle 16 proposal's fixed-height positive-area anomaly result received a favorable internal audit; balanced-box smoothing truncation has a gap and a proposed repair, still unverified independently. It reports no closure and candidate constant about 12 against target 2.01. This note does not assume its Mellin estimates. Latest Build & verify 52472373008 succeeded at 07:30:27. No external paid call, rerun or change to main initiated by this work.
