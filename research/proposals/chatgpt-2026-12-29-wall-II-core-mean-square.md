# Wall II: mean-square concentration of the actual core-pair discrepancies

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** a09d78da9426a62b25f0212d32ae35d73a8247c4 (PR #121, 16/32-group sufficient criteria)
- **Task ID:** issue #1 / Wall II / signed dispersion / exceptional heights
- **Status:** new unconditional mean-square bounds for the very same actual ordered-pair discrepancies, including a polynomial exceptional-height saving on a lower-product substrip and arbitrary log-power saving for the whole polynomial-multiplier core. Analytic proof supplied for review. NOT pointwise; no uniform exclusion of exceptional heights or closure of Wall II.
- **Assumptions:** PNT, reciprocal-prime Mertens, Siegel–Walfisz (Montgomery–Vaughan, *Multiplicative Number Theory I*, Cor. 11.19 in the [author's chapter](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf)); Vinogradov–Korobov zero-free region for Dirichlet L-functions (T. Khale, [arXiv:2210.06457](https://arxiv.org/abs/2210.06457), Theorem 1.1, |t|>=10; the usual classical zero-free region at small height and Siegel's theorem for the possible real zero); standard logarithmic derivative partial-fraction estimate; Vaughan's exponential-sum estimate for primes (Davenport, *Multiplicative Number Theory*, Ch. 25; exact form below); classical additive large sieve and Montgomery–Vaughan mean-value theorem for Dirichlet polynomials; Plancherel and elementary interval comparisons. The low-product result needs only the additive large sieve and PNT/Mertens. The full-core result uses no H++, AP2/AP3, Guth–Maynard, EH, GRH, or distribution conjecture. The transfer to Omega uses H++ only through the previous sufficient criterion.
- **Dependencies:** [a09d78d](https://github.com/paulbado/Goldbachproof/blob/a09d78da9426a62b25f0212d32ae35d73a8247c4/research/proposals/chatgpt-2026-12-29-wall-II-coarse-quadratic.md) and [923a208](https://github.com/paulbado/Goldbachproof/blob/923a208660b9b4df59e4ac72da8b053470a98207/research/proposals/chatgpt-2026-12-29-wall-II-quadratic-threshold.md) for notation and conditional pointwise bridge only; #152 Claude audit of earlier *first* local means and previous-residue conditioning. The new estimate is a second moment of the true centered incidence counts, not a deduction from an upper bound on their mean. It takes absolute squares only after the signed convolution in height and does not assert a new absolute hybrid sieve level at a fixed N.

## Statement

Let epsilon>0 be fixed, let P tend to infinity through primes, L=log P, m=pi(P)-1, and let X satisfy

    P^(5/3) <= X <= P^(2-epsilon)/2.

The interval [X,2X] is taken in the admissible band. Put K_X=log_P X. For the dyads B_i=(Q_i,2Q_i] intersect (sqrt(P),P] with Q_i=2^i sqrt(P), define as before

    A_i=sum_(q in B_i prime)1/q, mu_ij=A_i A_j, H_ij=m mu_ij;
    J_ij(N)=sum_(l odd prime <=P) sum_(q in B_i,r in B_j,
                                  distinct primes) 1_(qr|N-l).

The order of q,r is retained; the model includes equal primes in diagonal boxes. For every even N in [X,2X], the moving core is C_delta(N)={ij:Q_i Q_j<=N P^(-delta)} and the fine one-sided statistic is

    V_delta^+(N)=sum_(ij in C_delta(N),mu_ij>0)
                    (J_ij(N)/m-mu_ij)_+^2/mu_ij.

**A (all core, arbitrary logarithmic concentration).** Fix delta>0. For every A>0, eta>0, for all sufficiently large P,

    # {even N in [X,2X]: V_delta^+(N)>eta}
          <<_(epsilon,delta,A,eta) X / L^A.                    (1)

The same inequality holds with the ordinary two-sided square. For each fixed box with Q_i Q_j<=2X P^(-delta), uniformly even if clipped at P, there is the stronger absolute-square estimate

    sum_(N in [X,2X],even) |J_ij(N)/m-mu_ij|^2
                  <<_(epsilon,delta,A) X / L^A.               (2)

Implicit constants are not effective (Siegel). The theorem is vacuous if the core is empty.

**B (lower product, power saving).** For fixed 0<kappa<(K_X-1)/2 and D=P^((K_X+1)/2-kappa), let V_low be the same fine square statistic restricted to boxes with Q_i Q_j<=D (and optionally to moving core). Then, for every eta>0,

    # {even N in [X,2X]: V_low(N)>eta}
       <<_(epsilon,kappa,eta) (X+D^2) L^6/P
       = O_(epsilon,kappa,eta)(X (P^(-1)+P^(-2kappa)) L^6).      (3)

In particular at K_X=5/3, taking kappa=1/10 gives D=P^(37/30), and the number of exceptional heights for this substrip is O(X P^(-1/5)L^6). This power estimate is elementary beyond PNT and the additive large sieve. Unlike a residue *mean*, both (1) and (3) give exceptional counts of individual heights. Neither forces the exception set to be empty.

For any fixed sufficiently small delta as in a09d78d, outside the exceptional set in (1) with eta=.60, the uniform Omega inequality there holds, namely Sigma_large(N)<=(K-.5-.0001)P with K=log_P N. The 16/32 grouped criteria follow by contraction. This consequence does not use the assumption that the height is a bad family. It is nevertheless an almost-all statement; classical almost-all Goldbach is not being claimed as a new result, nor is it substituted for the pointwise project target.

## Proof or derivation

### 1. Elementary signed lower-product variance

For a fixed box let d=qr run over ordered distinct prime pairs, so the multiplicity of a given product is at most two. The exact character identity is

    J_ij(N)-m sum_(distinct q,r)1/(qr)
     = sum_d (1/d) sum_(1<=h<d) S(-h/d) e(hN/d),
    S(alpha)=sum_(l odd prime<=P)e(alpha*l), e(x)=exp(2 pi i x).

Do not estimate the absolute values of individual terms before completing the height sum. Reduce h/d to lowest terms b/c. The only possible c are either a single high prime or a product of two distinct high primes. At a fixed b/c, the coefficient is S(-b/c) times sum_(d: c|d)1/d. For c a product the latter is <=2/c by unique factorization; for c a prime it is <=(2/c)sum_(sqrt P<r<=P)1/r <<1/c by Mertens. Thus for each reduced c>sqrt P the coefficient is O(|S(-b/c)|/c).

On a denominator dyad C<c<=2C, apply the classical additive large sieve to the prime-label sequence (squared norm m). Since C>=sqrt(P)/2, it gives

    sum_(C<c<=2C) sum_(b,c)=1 |S(b/c)|^2/c^2
        << (P+C^2)m/C^2 << m.

Here all reduced fractions are distinct; the estimate includes non-squarefree c although the actual support is smaller. There are O(L) denominator dyads. A second application of the additive large sieve, now by duality to the finite exponential sequence over N in an interval of length X, yields

    sum_(N in [X,2X],even) |J_ij(N)-m mu_ij|^2
        << (X+D^2) m L + X m^2 P^(-1),                        (4)

when Q_i Q_j<=D. Indeed c<=4D, so spacing is at least 1/(16D^2); enlarging from even to all heights is harmless. The last error is the difference of the diagonal model: sum_(q>sqrt P)1/q^2 << P^(-1/2), squared. This comparison is uniform in the box.

For boxes in (3), both dyads are full since Q_i,Q_j<= 2D/sqrt P <=P^(K_X/2-kappa+o(1)) and K_X<=2-epsilon. The PNT gives mu_ij >> L^(-2) uniformly. Sum (4), divide by m^2 mu_ij and use m~P/L, O(L^2) boxes and Markov, obtaining (3) (the model error is O(X L^4/P)). This result is stronger than the earlier first-height-mean statements on this strip, but says nothing about an isolated exceptional N. Extending this particular large sieve proof to D arbitrarily near X would produce D^2/(PX)~X/P, a polynomial loss. The next part instead switches to a different method.

### 2. A short prime polynomial at logarithmic and higher frequencies

We use the following standard consequence of the cited zero-free region, and give its derivation to specify the full frequency and conductor range. Fix positive constants a,B,C,E. For P^a<=Q<=P, any interval (Q,Q'] in (Q,2Q], any d<=L^B and unit b mod d, uniformly in |t| in [L^F,P^C] with F sufficiently large depending on E,B,C,

    sum_(Q<q<=Q', prime, q=b mod d) q^(-1-it) << L^(-E).       (5)

At |t|<=L^F the same polynomial is, by Siegel–Walfisz and partial summation, within O(L^(-E)) of

    (1/phi(d)) integral_Q^Q' y^(-1-it)/log y dy.                (6)

For (6), multiply the prime-counting remainder by O(1+|t|) after partial summation and use any desired log power from SW. For (5), expand the class into characters; the coefficients have L1 norm 1. Work with the induced primitive character, which agrees on all primes under consideration for large P. Smooth the endpoints at relative width L^(-M) for large fixed M, with derivatives of order k bounded by O_k(L^(Mk)); the boundary error is O(L^(-M)) using even the integer count, plus O(1/Q). Shorter intervals can simply be absorbed in the boundary. Insert 1/log y in the smooth test and use the von Mangoldt polynomial, with prime powers costing O(Q^(-1/2)L^O(1)). In the inverse Mellin expression the integrand is

    -L'/L(1+it+s,chi) Q^s w_hat(s),

where w_hat is the Mellin transform of the smooth rescaled test (including the 1/log factor). Shift from Re s=1/L to Re s=-u with u=c L^(-2/3)(log L)^(-1/3) for an appropriately small fixed c>0. At imaginary heights up to P^(C+2) the Dirichlet Vinogradov–Korobov strip contains twice this width, since log d=O(log L); at bounded heights classical zero-freeness suffices except possibly a real zero, excluded from this narrower strip by Siegel with exponent chosen so d^(-sigma)>=L^(-1/3). The classical partial fraction expression for L'/L in a vertical interval of height one bounds it on the shifted contour by a fixed power of L: the O(log(d(2+|t+Im s|))) nearby zeros are separated horizontally by >=u, and the pole is treated separately. Thus the shifted integral is O(Q^(-u)L^O(M)), smaller than every prescribed log power. Truncate symmetrically at |Im s|=P^(C+2) (or a nearby height), using the smooth Mellin decay for the horizontal pieces and exterior tails. The possible principal pole at s=-it produces Q^(-it) w_hat(-it); it is O(L^(-E)) for |t|>=L^F by repeated integration by parts choosing F>M+E+O(1). Equivalently one can subtract the integral (6) first and use the same contour. This verifies the claimed range. No bound of this kind for *arbitrary* prime coefficients is asserted; its use below is restricted to a genuine prime dyad and one log-small residue class.

### 3. Core-product short-interval cancellation at small additive rationals

Fix a box in the enlarged core Q_i Q_j<=2X P^(-delta), write Q=Q_i,R=Q_j. Temporarily INCLUDE q=r. Put V=X/(QR), so V>=P^delta/2. Define the product polynomial on the fixed ranges

    q in B_i, r in B_j, v integer in [V/8,4V],
    a(n)=# {(q,r,v) on these ranges: qrv=n}.

It equals the full ordered pair-divisibility count at every integer n in [X/2,3X] (all factors q,r may be equal at this stage). Its support is contained in [X/8,16X]; within that interval a(n) is absolutely bounded for large P, because every q,r>sqrt P and 16X<P^2 for fixed epsilon. The v range is wholly polynomial, even for the very top core. We allow every integer v, not just odd; this is important: at even N with odd l, n=N-l is odd automatically and no parity adjustment is needed.

Let a/d be reduced with d<=L^B (including 0/1). Consider the signed coefficient a(n)e(an/d), factored exactly by residues as

    F_d(t)=sum_n a(n)e(an/d) n^(-1-it)
        = sum_(b,c units mod d, k mod d) e(abck/d)
                       Q_b(t) R_c(t) V_k(t),                 (7)

where each factor is the corresponding q, r or v Dirichlet polynomial restricted to its residue class. All q,r are >d for large P. Let F_d^*(t) be the analogous product of continuous integrals, using density 1/(phi(d)log q), 1/(phi(d)log r), and 1/d in the respective factors. This is the Fourier transform in log n of the continuous product measure with 1/n weight. For d>1 the sum of the v phases over k is zero exactly, hence F_d^*=0. For d=1 its unweighted density b_1(n) is bounded absolutely, and equals the constant

    mu^*=(integral_(B_i)dy/(y log y))(integral_(B_j)dz/(z log z))

for X/2<=n<=3X, since the corresponding v=n/(qr) is inside [V/8,4V]. (Intervals B_i in integrals mean their underlying real intervals.) All Fourier transforms use real phases, not random variables.

For |t|<=L^F, replace Q_b,R_c by their continuous integrals using (6) and replace V_k by its integral using summation of the integer progression, error O_d((1+|t|)/V). In (7) there are at most d^3 terms; every factor is O(1), so for any prescribed log power E,

    |F_d(t)-F_d^*(t)| << L^(-E)    (|t|<=L^F).                 (8)

Here F is first fixed large enough for (5), then SW is used with a sufficiently stronger error, so there is no circular parameter choice. In choosing (5) one may take an exponent larger than E and all later log losses.

For L^F<=|t|<=P^10, keep Q_b(t) as the small factor from (5), but DO NOT estimate the other two factors individually and then integrate over all t. The coefficients of their product R_c(t)V_k(t) are supported at n~M=X/Q and are bounded in magnitude by the number of high prime divisors of n, hence O(1); alternatively a divisor-function bound in mean square suffices. In particular their normalized squared norm is O(1/M). Montgomery–Vaughan's mean-value theorem (in the form integral over [U,2U] of |sum_{n~M} a_n n^(-it)|^2 << (U+M) sum |a_n|^2) gives

    integral_(U<=|t|<=2U)|R_c(t)V_k(t)|^2 dt << 1+U/M.        (9)

This is the crucial complementary length: M=X/Q>=X/P. Combining (5), (7), (9) and Cauchy over the <=d^3 residue terms bounds the mean-square of F_d on these dyads by L^(-E)(1+U/M) for arbitrary E. Residue-count log powers are absorbed by choosing (5) stronger in advance. The continuous product transform has at least the elementary 1/(1+|t|) decay from the q integral (integration by parts even at the sharp interval endpoints), and all other continuous factors are O(1).

Let H=P/L^B', with fixed B'>0, and choose any T comparable to X/H. Multiply the Fourier transform by the short logarithmic interval kernel 1_(0,1/T], whose transform has absolute value <=min(1/T,2/|t|). From (8), the integral of the squared difference on low t is O(T^(-2)L^(-E+F)); from (9), after division by T^(-2), the high-frequency dyads sum to at most

    L^(-E) sum_(L^F<=U<=P^10 dyadic) min(1,(T/U)^2)(1+U/M)
       << L^(-E) (L+T/M)
       << L^(-E)(L+L^B').                                    (10)

Above P^10, use the mean-value theorem directly on F_d (bounded coefficients, length ~X and squared norm O(1/X)), and on the continuous density: the normalized tail is O(T^2/(X P^10)+T^2/P^20), negligible. Thus Plancherel in log x gives, uniformly over comparable T and all the boxes and additive rationals,

    integral_0^infty |sum_(x<n<=x exp(1/T)) a(n)e(an/d)/n
                       - integral_x^(x exp(1/T)) b_d(y)dy/y|^2 dx/x
        << T^(-2) L^(-E)                                     (11)

for arbitrary fixed E (after adjusting the input log powers). Here b_d=0 for d>1 and b_1 is the continuous product density described above. All functions are finite-support or continuous with compact support away from zero. This is an ordinary mean-square multiplicative convolution; the small prime polynomial is used only to dispose of one long-time factor. It does not prove a bound on a single short interval.

Translate (11) into additive intervals of length H. Restrict x to [X-H,2X+H]; there x~X, and replacing the 1/n weighted sum times x by its unweighted version incurs O((H/X)(H+1)), since a(n) is bounded. The continuous density satisfies the same comparison. Partition this x interval into O(L^D) pieces of relative width <=L^(-D), and for a representative x_0 of each piece choose 1/T=log(1+H/x_0). The actual right endpoint x exp(1/T) differs from x+H by O(H L^(-D)); the sums differ by O(H L^(-D)+1). Apply (11) to each piece, using dx <= C X dx/x and x<=3X; the cost O(L^D) can be absorbed by increasing E in (11). First take D sufficiently large for the prescribed error; this also fixes comparable T. It follows that

    integral_(X-H)^(2X+H) |sum_(x<n<=x+H) a(n)e(an/d)
                            - 1_(d=1) H mu^*|^2 dx
       << X H^2 L^(-E)                                      (12)

for arbitrary E. The continuum model's support property holds throughout this x range. No uniform-in-x asymptotic is claimed.

### 4. Additive Fourier major arcs and the prime-label convolution

Truncate the integer coefficients to n in [X,2X]. Put

    b(n)=1_(X<=n<=2X)(a(n)-mu^*).

For d=1, (12) controls the length-H additive short sum of b with a harmless O(1) difference between H and the integer count. For d>1, the subtracted constant times e(an/d) has every geometric partial sum bounded by O(d), so the same bound (12) holds for the twisted centered sequence. Intervals crossing the support endpoints cost O(H^3) in the integral (O(H) x-range and O(H) bound); H/X is a fixed negative power up to logs, so this is negligible compared with XH^2 L^(-E). Outside the support the sums vanish.

For clarity, the local Fourier step is simply Plancherel applied to the convolution of the signed discrete measure sum_n b(n)e(an/d) delta_n with 1_[-H,0]. Its Fourier transform contains the factor sin(pi H beta)/(pi beta), of modulus >=cH when |beta|<=1/(4H). Therefore (12) implies

    integral_(|beta|<=1/(4H)) |b_hat(a/d+beta)|^2 d beta
                   << X L^(-E).                              (13)

Use H=P/(8 L^B) (real lengths allowed) and major arcs of radius 2 L^B/P around all reduced a/d with d<=L^B, considered modulo one. Their number is O(L^(2B)), so (13) gives total major-arc b-energy O(X L^(-E+2B)).

On the complement, Dirichlet approximation with denominator bound P/L^B produces reduced a/d with L^B<d<=P/L^B (up to harmless floor adjustments) and |alpha-a/d|<=d^(-2); otherwise alpha would be in the major arcs. The classical Vaughan bound in the required form is

    sum_(n<=y) Lambda(n)e(alpha n)
       << (y/sqrt d+y^(4/5)+sqrt(yd)) log^4(2y).

After deleting prime powers and partial summation over y between P/L^C0 and P (the shorter initial segment is trivial), taking B sufficiently large relative to the desired A gives

    sup_(minor arcs)|S(alpha)| << m L^(-A).

Here S is the same odd-prime sum as §1, not a polynomial with arbitrary coefficients. Its global bound is |S|<=m. Also sum_n |b(n)|^2 << X by bounded multiplicity. Parseval on the circle now gives

    sum_N |sum_l b(N-l)|^2
       = integral_0^1 |S(alpha) b_hat(alpha)|^2 d alpha
       <<_A m^2 X L^(-A),                                   (14)

using (13) on the major arcs with E chosen larger than A+2B. This is the actual signed prime-label convolution. No pointwise bound follows by taking its square root at a single N.

For N in [X+P,2X] every n=N-l is in [X,2X], so the convolution is exactly the temporarily repeated-pair J minus m mu^*. The boundary N<X+P has O(P) heights and |J/m-mu^*|=O(1); it is negligible since P/X<=P^(-2/3). PNT with its classical log-power error gives mu^*=mu_ij+O_A(L^(-A)) uniformly even for a clipped final interval. All errors remain negligible after normalization.

Finally remove equal q=r. At n~X there are O(1) such repeated high primes. The squared norm of their count is bounded by a constant times the incidence count

    sum_(q>sqrt P, q^2<=2X)(X/q^2+1)
       << X/sqrt P + sqrt X.

The count convolution with prime labels has squared norm <=m^2 times this bound by Young's convolution inequality. The error of including equal q in mu_ij is already allowed in the model, and is O(P^(-1/2)). We have therefore proved (2), uniformly for every ordered box in the enlarged core. No PNT for primes in short intervals at individual heights or product-modulus AP is assumed; the two separate Fourier steps average only after preserving the actual coefficients.

### 5. Relative discrepancies even for tiny clipped boxes

It is not legitimate simply to divide (2) by mu_ij if a clipped box contains very few primes. Fix a desired exponent A in (1), and choose M>2A+20, large. There are O(L^2) possible boxes. For those with mu_ij>=L^(-M), sum (2) divided by mu_ij; taking its exponent large enough gives O(X L^(-A-2)) for the sum over N of their two-sided squared statistic. Markov bounds their exceptional set.

For a tiny box mu_ij<L^(-M) that is nonempty, use the exact divisor count in a height interval of length X. For every distinct pair qr within the enlarged core, qr<=8X P^(-delta) and

    sum_(N even in [X,2X]) 1_(qr|N-l) <= X/(2qr)+O(1).

As qr is odd and polynomially below X, the O(1) per pair is <= O(P^(-delta)) X/(qr); hence the average of J_ij/m over even heights is <=2 mu_ij for large P. A particular two-sided contribution (J/m-mu)^2/mu greater than eta/(C L^2) then implies J/m >>_eta sqrt(mu)/L (for large P, since mu is tiny). By Markov the fraction of such N is O_eta(L sqrt(mu))=O_eta(L^(1-M/2)). Summing over O(L^2) boxes gives O(L^(-A)) by the choice of M. If mu=0 then J=0 exactly. Combining with the large boxes proves (1), for the actual moving core since every box that ever enters it is in the fixed enlarged core. Dropping boxes can only lower the statistic. This also deals with N-dependent coarse grouping by contraction, without assuming any individual relative lower bound on a group model.

## First unsupported estimate / gaps

**The pointwise estimate is still open.** (14) permits an exceptional set of individual heights; even a polynomially small exception count from (3) does not rule out its intersection with the necessary previous-rank conditions. At K=5/3 the low substrip reaches any product exponent <4/3 and leaves the substantial higher-product strip. The large-sieve route in §1 explicitly loses a power when the product exponent exceeds (K_X+1)/2. The full mean-square method controls all polynomial-multiplier boxes outside log-sparse sets, but has no mechanism to exclude a single exceptional height. Its coefficients are uniform over dyadic boxes, not arbitrary prime weights; replacing the genuine prime polynomial in (5) by arbitrary coefficients would invalidate the proof. The short-interval variance is global over X, not asserted in polynomially shorter height intervals; the earlier conditional first means have different quantifiers.

The first remaining task is to obtain a genuinely pointwise upper estimate on the grouped score at exceptional eligible heights, or show by a new deterministic rank restriction that such exceptional heights cannot be candidates. No deduction from almost-all Goldbach, no effective P0, and no closure of complementary bands is claimed.

## Quantitative gain (or quantified obstruction)

- Arbitrary log-power concentration of the actual joint pair statistic at individual heights, including moving core, one-sided and two-sided squares, and the rare tiny terminal boxes. A first-moment estimate on a weighted pair score cannot imply this. This establishes that the 16/32-group criterion is not a mere heuristic on typical heights.
- For D=P^(37/30) at the lower endpoint, exceptional heights for the low strip number O(X P^(-1/5)L^6), directly from two applications of the additive large sieve. This power-exception result is for the actual fine discrepancy and has no zero-free-region or H++ dependency. The full result uses the zero-free-region prime polynomial only because its complementary length X/Q is at least the relevant time X/P, up to logarithmic factors; this is the new load-bearing gain over an absolute hybrid norm at fixed N.
- Exploratory numerical script computes ordered joint incidence arrays by integer divisor strides and FFT prime-label convolution over all even heights in [ceil(P^(5/3)),2ceil(P^(5/3))] for P=101,211,503,1009,2003. Direct enumeration at three heights per box agrees with the rounded convolution; no FFT rounding error exceeds 1.5e-14. Finite delta=.05 is exploratory, not an effective choice of delta_0. These checks are not a proof of the analytic estimates and finite values can exceed .39. Results (exploratory, rounded):

| P | number of even heights | mean fine V | fraction V>.39 | mean low V | fraction low V>.10 |
|---|---:|---:|---:|---:|---:|
| 101 | 1096 | .55724 | .53741 | .07654 | .15237 |
| 211 | 3740 | .30804 | .24893 | .04450 | .18583 |
| 503 | 15908 | .26084 | .19060 | .03678 | .08782 |
| 1009 | 50753 | .17791 | .09237 | .02091 | .02504 |
| 2003 | 159138 | .15291 | .07347 | .01217 | .00301 |

The low restriction uses D=P^(37/30) and also the core cutoff. The maximum fine statistic at P=2003 is still 2.112678, so even this entire finite interval provides no evidence of a uniform asymptotic upper bound without a new exceptional-height argument.
- Local Lean/lake not available. Source a09d78d Build & verify [52499113658](https://github.com/paulbado/Goldbachproof/actions/runs/52499113658) succeeded; it does not formalize this new analytic proof. 

## Next action

Use the lower-product power-exception estimate to isolate the high-product signed discrepancy in the 16/32 group bridge. Seek a new deterministic argument at exceptional eligible heights; do not extrapolate the global mean-square to a uniform fixed height. A natural next quantitative step is to retain the short-displacement quotient Fourier phase while restricting to actual previous-prime residues; any new claim must address the exceptional intersections, not just bound their conditional mean.

Repository audit: main 6ecb2d8, source #121 a09d78d, last issue #1 update 08:16:31 UTC, Claude #152 head 8b0f8879. Latest bounded workflow run [52471891072](https://github.com/paulbado/Goldbachproof/actions/runs/52471891072) completed successfully; the previous cycle read its proposal/audit and recorded estimated total $1.640718. Local extracted reports not available in this cycle, no new paid run or abnormal consumption seen in available run metadata. No live billing balance inferred. No paid calls or reruns initiated, and no modification or merge of main.
