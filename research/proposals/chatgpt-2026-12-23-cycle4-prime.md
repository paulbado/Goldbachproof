# Mur II. A fixed-height rectangle containing the Cycle 4 test box

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, Cycle 4 (40), fixed-height pair excess
- **Status:** proposed proof for independent audit. A local upper bound at each height, no solution of SP4, Lemma Omega or Goldbach.
- **Assumptions:** ordinary PNT, Poisson and Fourier inversion, primitive Gauss sum identity, [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493) with k=6. All smooth cutoffs are fixed before the limit.
- **Dependencies:** [#74 §§1–4](https://github.com/paulbado/Goldbachproof/blob/e76243624003544c71351c1d486347bd685ab0c0/research/proposals/chatgpt-2026-12-23-mixed-schur.md), in particular (A) and the proof of (F). [Cycle 4](https://github.com/paulbado/Goldbachproof/actions/runs/51263405798) artifact 17633098059, proposal (5)–(12), (33)–(40) and audit. We give the conductor and sieve steps below. Neither the API's MP4 conclusion nor a stronger arbitrary-coefficient Gram bound is an input.

## Statement

Let P tend to infinity through primes, L=log P, N any even integer, K=log N/L in [5/3,1.67]. Count all triples (l,q,r) with odd prime l<=P, primes sqrt(P)<q<r<=P, qr dividing N-l. Place mass L/P at (log q/L,log r/L) for each triple, giving the measure nu. On

    S = [.500,.545] x [.860,.920]

the following bounds are proposed uniformly in N:

    nu(S)                                 <= .07045 + o(1),
    integral_S (t+u-1) d nu(t,u)           <= .02902 + o(1).            (1)

In particular the box t=.51,u=.90 lies in the interior. The API rectangle starts at .545. The estimates concern the actual primes, and give no improvement to the Gram operator for arbitrary coefficients. The proof extends #74 to lower u, variable K, an additional four-factor case, all conductors and the sieve transfer.

## Proof or derivation

### 1. Positive majorization

Use dyads Q=P^t, R=P^u with exponents in S up to O(1/L). Put B=N/(QR), beta=K-t-u, so .20166...<=beta<=.31 up to O(1/L). Use a nonnegative smooth majorant w of the unit interval indicator with integral arbitrarily near 1, and W supported in [1/8,2], equal to 1 on [1/5,1.1]. Use sharp prime q in (Q,2Q]. For r take primes with weight

    c_r=(log r/log R) V(r/R),

where V is a nonnegative smooth majorant of the indicator of [1,2], supported in [1-eps,2+eps] for 0<eps<.01 and bounded by 1. Both prime sets exclude divisors of N. This is a positive majorization on the dyad. In particular no sharp truncation of the long prime polynomial has to be represented by a smooth identity. Rows l|N may be discarded globally at cost o(1) since each row has at most three large prime factors. After that deletion the cofactor b is coprime to N.

For fixed 0<zeta<=.005 put D=P^(1-K/2-zeta). For squarefree d<=D coprime to N (hence odd), put

    A_d = sum_(q,r,b>=1; (b,N)=1; qrb=N mod d)
                  c_r W(b/B) w((N-qrb)/P),
    X = (phi(N)/N) P integral(w) sum_q (1/q) sum_r (c_r/r).

The cutoff w may include negative arguments. The main integral is exact since (QR/(qr))(1-Px/N) belongs to the plateau of W throughout the support of w, for large P. The aim is

    sum_d tau_3(d) |A_d-X/d| << P^(1-delta),                         (2)

for some delta>0 depending on zeta, where tau_3 counts ordered triple divisors.

### 2. Reduction to polynomials

Take T=P^v with v=K-1+xi, fixed 0<xi<=min(.0001,zeta/4). For a primitive character chi of conductor f|d, use normalized character polynomials Q0,R0 at frequency y, with summands chi(q)(q/Q)^(iy)/Q and c_r chi(r)(r/R)^(iy)/R. Put

    C = B^(-1) sum_((b,dN)=1) W(b/B) chi(b)(b/B)^(iy)
        - 1_(f=1) phi(dN)/(dN) integral W(x)x^(iy) dx.

Fourier inversion of w((N-N exp(s))/P) in s gives a transform bounded by O_A((P/N)(1+P|y|/N)^(-A)) by scaled differentiation. We can truncate at T with an arbitrarily large power saving. Character orthogonality, d<q,r, and QRB=N therefore bound the left side of (2), up to O(P^(-100)), by

    O(P) sum_d tau_3(d)/phi(d) sum_(f|d) sum_(chi primitive mod f)
                       integral_(-T)^T |Q0 R0 C| dy.                   (3)

Indeed the subtracted principal integral yields X/d by changing the cofactor variable to (N-qrb)/P, using the plateau and phi(dN)/(dN phi(d))=phi(N)/(Nd). Expand C by Möbius over e|rad(dN), (e,f)=1, with e|b. The principal subtraction decomposes by the same sum with coefficient 1/e. For small f this yields a sum of the centered weights in #74 with divisibility parameter e. There are P^o(1) terms.

### 3. A new range for the small-conductor integral

Suppose f<=P^.0001. We claim that each centered term b0 satisfies

    integral_(-T)^T |Q0 R0 b0| dy <= P^(-.0015+o(1)).                 (4)

We record precisely the version of #74 (A) used here. For a shorter polynomial of exponent x (possibly >=v), another of exponent >v, and a centered smooth factor of exponent a in [.189,.32] up to O(1/L), the exponent for the integral is at most half the maximum of

    -.003,  (v-x)_+ - 2s,  v/2-x+(v-m a)_+ +(2m-2)s,                 (5)

for integer m>=2 and s>0. The other polynomials need only divisor-bounded coefficients before normalization. In brief, split at absolute value P^(-s) of the centered factor. Its 2m-th moment is at most P^((v-ma)_++o(1)) by squaring the m-fold polynomial. On the larger values the measure weighted by its square has mass at most P^((v-ma)_++(2m-2)s+o(1)). The normalized smooth sampling kernel of the x polynomial is bounded by O((1+|y-z|)^(-2)+sqrt(T)/P^x) by Poisson and the second derivative test as in #74 (D). Schur's test against this measure gives the first and third exponents using the squared supremum for the integrable term. The ordinary mean square on the smaller values gives the middle exponent. Cauchy against the longer polynomial gives the half.

The centered supremum remains <=P^(-.0015+o(1)) down to a=.189. For e>P^.01 use O(1/e+P^(-a)). Otherwise the progression length scale Y is at least a constant times P^.1789. Up to |y|=P^.15 use the progression integral approximation with relative normalization error O((1+|y|)/(eY)). Above this use the sixth derivative of the logarithmic phase on a fixed compact positive support after scaling. Its magnitude is comparable to |y|/Y^6 with fixed sign. Heath-Brown's three savings are at least (6*.1789-.6701)/30, .1789/30 and .15/90, each greater than .0015. Partial sums of shorter length use the same derivative scale with the positive powers of the length bounded by the full length. The argument allows any fixed compact support inside the positive axis, smooth logarithmic weights and frequency shifts <=P^.01 in the high range. A smooth factor on that range can be centered since its principal integral there decays faster than any power.

For |y|<=P^.15 the original cofactor supremum and two ordinary mean squares give (4). At higher frequency replace the long prime weight by the von Mangoldt weight. Restoring primes dividing N is harmless by the trivial O(L/R) bound up to logs. The prime powers cost at most

    P^(-.43 + v/2 + (v-.50)/2 + o(1)) <= P^(-.0099+o(1))

by Cauchy on Q0 and the trivial cofactor bound. Split the von Mangoldt polynomial as in #74 §3 by the order-five identity, truncating Möbius at (3R)^(1/5) to include the enlarged support. Indeed the fifth convolution power of the difference between the convolution identity and truncated Möbius convolved with 1 vanishes through 3R. Multiplying the resulting binomial identity by convolution with von Mangoldt gives products of Möbius, 1 and log. After smooth dyadic partition and separation of V by Fourier inversion in log scale, the exponents sum to u+O(1/L), each truncated Möbius exponent is <=u/5+O(1/L), and all other factors are smooth. The shifts are <=P^.01 up to a negligible tail by rapid decay, and the absolute Fourier norm costs O(1). Grouped products have divisor-bounded coefficients. Ignore O(1/L) in the following strict margins.

* If some subset sums to an exponent in [.09,u-.671], group it with Q0. In (5) use x>=.59, longer exponent >=.671, a=beta>=.20, m=3, s=.045. The variable entries are at most -.0099 and -.00485.
* Otherwise all factors below .09 together have exponent <.09 since the first crossing would be below .18<u-.671. The remaining factors all have exponent >u-.671>=.189 and are smooth since u/5<u-.671. Their total exceeds u-.09>=.77. At most four remain since 5(u-.671)>u.
* With one such factor its length dominates fT by a fixed power, so Poisson on progressions gives rapid decay at the high frequencies. With two use the smooth fourth moment (F) proved by Poisson in #74 §4. On |y+shift| comparable to Y it costs P^o(1) f² Y/H² for a normalized smooth factor of length H. Group Q0 with the original cofactor after discarding its rapidly decaying continuous term. Its length exponent K-u>=5/3-.92>v gives bounded mean square up to P^o(1). Discard small factors by suprema. Hölder on each such dyad now costs at most P^(.0001+(.6701-.77)/2+o(1)).
* With three or four use the smallest remaining smooth factor with exponent a as the weight, Q0 times the original cofactor as the longer polynomial, and **all** other R factors as the x polynomial, x=u-a. For three take m=3,s=.052. Here u-.671<=a<=u/3. The second entry of (5) is at most .6701-2(.86)/3-.104<-.0072. The third is convex in a. At a=u-.671 it is at most .33505-.671+.1031+.208=-.02485, and at a=u/3 it is at most .33505-2(.86)/3+.208<-.0302. With four, x>=.645 and a>=.189, so m=4,s=.020 gives at most -.0149 and -.18995. These cases include the extra possibility of four long smooth factors below the earlier u=.90 cutoff.

This proves (4), including the O(L^C) possible dyadic products. The small conductors in (3) now cost at most P^(1-.0014+o(1)) by summing over d divisible by f with weight P^o(1)/d and at most f primitive characters.

### 4. Remaining conductors

We recall a proof of the hybrid bound used here. For coefficients supported on n comparable to H>=1, summing the integrated squared polynomial over primitive characters with f in [F,2F] costs O((H+F² T) sum |a_n|²). In fact replace each coefficient by a box of width 1/T centered at log n with integral a_n. Its Fourier multiplier relative to the original polynomial is bounded away from zero on [-T,T]. Parseval reduces the estimate to the ordinary character large sieve on intervals of length O(1+H/T). The latter follows by the primitive Gauss sum formula, Bessel over the characters modulo f, and additive sampling of fractions with spacing at least 1/(4F²), costing O(1+H/T+F²) after modulation of the interval to start at zero. For additive sampling, average the squared polynomial in an arc of length inverse to its frequency bound and integrate its absolute derivative there. Parseval and Cauchy give the claimed cost by bounded overlap with multiplicity O(1+F²/(1+H/T)). Each coefficient box contributes T times its squared coefficient to the integral.

For F>=P^.0001 up to constant factors, expand e=e1 e2 with e1|d, e2|rad(N). Since (e1,f)=1 we have f e1|d. The sum over d therefore costs P^o(1)/(F e1). For each fixed e the cofactor contributes 1/e and the length after grouping with Q is comparable to QB/e, since nonzero discrete terms require e<=2B. Cauchy and the hybrid bound against the R polynomial give, before the leading P in (3),

    P^o(1)/(F e1 e) sqrt(1+F²Te/(QB)) sqrt(1+F²T/R).

Expand and sum over e1,e2. The e1 weights are bounded by e1^(-3/2), and e2 has only P^o(1) choices. This gives

    P^o(1) [1/F + sqrt(T/(QB)) + sqrt(T/R) + FT/sqrt(N)].

The exponents are at most -.0001, -.03995, -.09495 and -zeta+xi, respectively. This proves (2), for instance with delta=min(.00004,zeta/2).

### 5. From smooth counts to (1)

Apply the elementary Selberg square on squarefree divisors coprime to N through z=sqrt(D) to the integer label N-qrb. In the main quadratic form write y_j=sum_(j|a) lambda_a/a and take y_j=mu(j)/(phi(j)G), with G the sum of 1/phi(j) on this support. Inversion gives lambda_1=1, |lambda_a|<=a/phi(a), and the main form is sum phi(j)y_j²=1/G. The number of pairs of divisors with lcm d is at most tau_3(d) so (2) absorbs the errors. Grouping the harmonic sum by radicals and then separating factors of N gives G>=(phi(N)/N) log z. This cancels the principal density. Exceptional prime labels <=z cost O(z) per box since there are at most three pairs per row.

On each dyad the reciprocal prime sums have leading factors log(2)/log Q and (integral V(x) dx/x)/log R by PNT. Cover S with full boxes, allowing an O(1/L) enlargement. Sum the resulting upper bounds against either 1 or the maximum of t+u-1 on each box. After the limit let eps,zeta and integral(w)-1 tend to zero. The resulting density majorant for these integrals is 4/(2-K) times dt du/(tu). Thus with A=log(109/100), H=log(46/43), upper bounds for the two limiting masses are

    (400/33) A H < .07045,
    (400/33) (.045 H + .06 A - A H) < .02902.

In S the weight equals the pair excess used in PE4 since t+u>K-1/2. No height averaging occurred.

## First unsupported estimate / gaps

The weighted integral elsewhere in the triangle remains uncontrolled at the required precision. Even using this rectangle alone leaves the need for an upper bound below K-1.5-.02902 on the complement with a positive uniform margin. No effective starting threshold is derived.

## Quantitative gain (or quantified obstruction)

The localized fourth-moment budget in Cycle 4 (40) with its indicated frequency blocks still has loss .055 at (.51,.90). The present route uses the long prime polynomial and proves a proposed bound for actual pair mass on a rectangle of positive area containing that point. It does not supply the requested .060 operator improvement for arbitrary coefficients. The result uses a new grouping range and the four-factor estimate in §3.

## Next action

Stress-test the reallocation of smooth factors in §3, especially (F) and the cofactor normalization, then compare the upper profile outside S with the residual SP4 budget. The companion checks the scalar inequalities by rational arithmetic and compares two exact incidence counts at 257 finite heights across seven P. Finite ratios need not satisfy an asymptotic upper bound. No Lean verification of this analytic argument is claimed.
