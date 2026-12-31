# Wall II: a joint parity-sensitive level .45 target and unconditional local control of its signed part

- Author/lane: ChatGPT independent analytic/sieve specialist, for PI Idriss Olivier Bado.
- Date: 31 December 2026 UTC.
- Task: issue #1; actual simultaneous location of both large prime factors in complementary groups 10--12.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint branch at audit 4c7ae1cdb3b2259cb9b5560a34715423011b2f34. New independent derivation, not a repetition of the two full-EH singleton envelopes.
- Status: exact finite positive parity-sensitive sieve transfer, a new quantitative **sufficient conditional estimate** for the high-group mass, plus an unconditional mean-square theorem for the signed component on arbitrary local height intervals. Neither the uniform combined remainder nor the full high-group bound is established. No proof of Ω/Mur II or Goldbach.
- Dependencies: 322c6ec5c9194fb41b247755e3b1e6ad006cc4bd (high groups, .149 target); 98ceeb3868e94b5988e49426bf4cef0e1f1eac16 (PD(A) survives both individual-location EH envelopes); 546c4e6da441d5abd3f2254544c60acfcf23e1c7 (finite Selberg quadratic form); a09d78da9426a62b25f0212d32ae35d73a8247c4 (clipping convention). The direct unsigned two-root progression method of the 29 Dec reciprocal-pair-strip and asymmetric-one-root notes only supplied a low-product strip. Here the signed part is controlled by a different unconditional argument, not an extension by assertion of their floor-remainder estimates.
- Assumptions: usual PNT and reciprocal-prime Mertens, Davenport's uniform additive exponential sum estimate for Möbius (ineffective), elementary harmonic sums, Selberg-square minimization and Fourier Plancherel. All transfers and level arithmetic below are proved; no EH, GRH, unproved Chowla correlation or uniform reflected Hughes input is used for the unconditional statement.

## Statement

Let P be a prime tending to infinity, N even, P^(5/3) <= N <= P^(42/25), K=log_P N, L=log P, and m=pi(P)-1. Set h=.93, delta=1/3000. For distinct primes sqrt(P)<q<r<=P write u=log_P q, t=log_P r, s=u+t. The score in the current complementary core is

    W=min(u,h)+min(t,h)-h + (2h/3-s/2)_+ * 1_(s<=K-.5).
    g=ceil(16W).

Let H(P,N) be the set of all pairs (q,r) in groups 10--12 with s<=K-delta. Equivalently,

    u>9/16, u<t<=1, 597/400<s<=K-delta.                 (H)

The normalized genuine count J(P,N)=J10+J11+J12 is 1/m times the number of these pairs with a positive integer v and ell=N-qrv an odd prime <=P. For the larger integer-label collection (before imposing primality of ell), let

    A_d(P,N)=# {(q,r,v): (q,r) in H(P,N), v>=1, 1<=ell=N-qrv<=P, d|ell},
    B_d(P,N)=sum_{same triples} lambda(ell),
    M(P,N)=sum_{(q,r) in H(P,N)} 1/(qr).

Here lambda(n)=(-1)^Omega(n) is the Liouville function on the **row label ell**, not the cofactor v. Thus these are joint two-location sums: both prime roots, and their actual product divisibility at one fixed height, are retained before the row-prime test. No model independence of q,r or ell is assumed.

Choose theta=9/20=.45 and z=floor(P^(theta/2)). Let a_e be the finite optimal dimension-one Selberg coefficients with a_1=1, squarefree e<=z, local density 1/p. Define

    c_d=sum_{[e,f]=d} a_e a_f   (hence d<=z^2<=P^.45),
    G(z)=sum_{n<=z} mu(n)^2/phi(n),
    T(P,N)=sum_{d<=z^2} c_d (A_d(P,N)-P M(P,N)/d),
    S(P,N)=sum_{d<=z^2} c_d B_d(P,N).

**Theorem 1 (exact bridge).** Uniformly throughout the band,

    m J(P,N) <= z + (P M(P,N)/G(z)+T(P,N)-S(P,N))/2.    (1)

Moreover limsup_{P->infty} sup_N M(P,N) <= .05960333320523 < 3/50. Consequently the following sufficient hypothesis, at these same fixed heights, would prove the desired strict high-group cap:

    T(P,N)-S(P,N) <= (3/100)m   for all sufficiently large P and all eligible N.   (JP45)

Under (JP45), limsup sup_N J(P,N) <= 89/600 = .148333... < .149, with slack 1/1500. Equivalently one may separately bound T<=.02m and S>=-.01m. This is a joint signed divisor remainder, not a statement about distributions of primes on each singleton progression. It makes no claim that (JP45) follows from EH or is already proved.

**Theorem 2 (unconditional local signed estimate).** For every fixed A>0, every interval I of H>=1 consecutive integer heights (arbitrary location), uniformly in P and I,

    sum_{N in I, P^(5/3)<=N<=P^1.68, N even} |S(P,N)|^2
             <<_A (H+P) P^2/(log P)^A.                  (2)

Hence for any fixed eta>0 and B>0 the number of eligible N in I with |S(P,N)|>eta m is O_(eta,B)((H+P)/(log P)^B). In particular, for every fixed C>0 this gives a density tending to one *in each interval of length at least P/(log P)^C*, in the sense that the absolute exception bound is o(H). This last statement is relative to H, not to the possibly tiny intersection with the band. It does NOT eliminate the exceptional heights; nor does it control the unsigned T.

This moves the missing parity term to a quantitative, local exceptional-height problem, while leaving the genuinely fixed-height combined estimate (JP45) open.

## Proof or derivation

### 1. Exact high domain and normalization

If s<=K-.5<=1.18, then u,t<.93, and W=s/2-.31<=.28 (the positive insurance term applies because s/2<=.59<.62). Outside that insurance branch W<=s-h, so g>=10 implies s>h+9/16=597/400=1.4925. On that domain u<=s/2<.93, and W=u+min(t,.93)-.93. The inequality W>9/16 is equivalent to both u>9/16 and s>597/400. Also W<=s-h<=K-delta-h<.75, even at K=1.68. This proves (H) with exact lower/upper endpoint conventions.

For any positive integer n<=P^1.68, there is at most one distinct prime pair satisfying u>9/16,s>597/400 and q<r<=P with qr|n. Indeed a second distinct pair would add at least one new prime >sqrt(P); the product would exceed P^(597/400+1/2)=P^1.9925, impossible. Thus each integer row ell in [1,P], not merely each prime row, contributes to at most one pair and at most one v. The large labelled primes q,r remain retained; we do not replace their locations with a total exponent.

The union over all eligible heights is contained in the planar region

    9/16<u<t<=1, 597/400<u+t<=5039/3000.

Reciprocal-prime Mertens for any fixed exponent interval [a,b] with 0<a<b<=1 yields limiting mass log(b/a). Use grid mesh 1/D, D=2400. Include every cell whose indices i,j with lower corner (i/D,j/D) satisfy

    i>=floor(9D/16), j>=i, i,j<D,
    16(i+1)>9D,
    400(i+j+2)>597D,
    3000(i+j)<=5039D.

Each intersecting cell is included, and each limiting reciprocal mass is at most log((i+1)/i)log((j+1)/j)<=1/(ij). Upper-round each by ceil(10^15/(ij))/10^15. The integer certificate in the companion checks that the sum over 209838 cells is 5960333320523/10^14=.05960333320523. The actual M(P,N) is at most the whole fixed mesh sum at every N; reciprocal Mertens and the finite number of cells therefore give the claimed uniform limsup (including the negligible endpoints). This is a rational upper certificate, not trusting a sampled quadrature.

### 2. Selberg square and exact parity factor

For clarity write rho(d)=1/d for squarefree d and k(d)=prod_{p|d} rho(p)/(1-rho(p))=1/phi(d). The quadratic form Q(a)=sum_{e,f} a_e a_f rho([e,f]) diagonalizes as sum_r y_r^2/k(r), where y_r=sum_{e:r|e} a_e rho(e): expand 1/rho(gcd(e,f))=sum_{r|gcd(e,f)}1/k(r). Since sum_r mu(r)y_r=a_1=1, Cauchy gives its minimum 1/G. Equality has y_r=mu(r)k(r)/G. Inverting gives

    a_e=mu(e) prod_{p|e}(1-1/p)^(-1) G_e(z/e)/G(z),

where G_e(x) restricts the harmonic sum G(x) to (n,e)=1. As in the finite square audit 546c4e6, |a_e|<=1: prod_{p|e}(1-1/p)^(-1)=sum_{b|e} k(b), and all b n with b|e, n<=z/e, (n,e)=1 are distinct allowed integers <=z. Hence |c_d|<=3^omega(d) by allocating each prime of d to e only, f only or both, and sum_d c_d/d=1/G(z).

The factorization of g(n)=mu(n)^2/phi(n) as (1/n)*k_0(n) by convolution gives k_0(p)=1/[p(p-1)], k_0(p^2)=-1/[p(p-1)], and k_0(p^j)=0 for j>=3. The Euler product sum k_0(n) is exactly 1, and sum |k_0(n)|(1+log n)<infinity follows from sum_p (1+log p)/p^2<infinity. Using the harmonic sum log x+O(1) in the convolution shows G(z)=log z+O(1), with absolute constant (bound the tail of log z * sum_{n>z}|k_0(n)| by the convergent log moment).

Now put

    w(ell)=(sum_{e<=z:e|ell} a_e)^2 >=0.
    w_-(ell)=w(ell)(1-lambda(ell))/2 >=0.

Every prime ell>z has w(ell)=1 and lambda(ell)=-1, hence w_-(ell)=1. The total number of possible ell<=z is at most z because of the uniqueness in §1. Summing pointwise proves (1): exactly

    sum_{integer triples} w(ell)      = P M/G + T,
    sum_{integer triples} lambda(ell) w(ell) = S.

These equalities do not need a distribution assumption, regardless of signs of c_d. The ideal main term PM/d is the precise floor main term for each pair: since d<=P^.45<sqrt(P), both q,r are coprime to d, and v=N*(qr)^(-1) mod d has one residue even when d and N share factors. The lattice step dqr gives length P/(dqr). Summing the endpoint discrepancies defines T; their cumulative signed cancellation is NOT automatic.

Since z=o(m), G(z)~theta L/2 and m~P/L, dividing (1) by m gives J<=M/theta + (T-S)/(2m)+o(1) uniformly in the height. Under (JP45) and the rational area cap,

    3/50 / (9/20) + 3/200 = 89/600 < 149/1000.

The same ideal unassisted square without the exact Liouville parity factor would have leading coefficient 2/theta on M, not 1/theta; the above area cap alone gives only .26666... at level .45 (not a sharp lower bound on the possible classical sieve performance). We do not infer that parity-weighted distribution is an available theorem at this level.

### 3. Fourier control of the weighted Liouville sequence (unconditional)

Write e(x)=exp(2 pi i x). Davenport's theorem says, for every fixed A>0,

    sup_alpha |sum_{n<=X} mu(n) e(alpha n)| <<_A X/(log X)^A

uniformly in real alpha, with possible ineffectivity. Applicability to Liouville follows directly, since lambda(n)=sum_{a^2|n} mu(n/a^2). Indeed verify on prime powers and use multiplicativity. In the resulting sum over a<=sqrt(X), apply Davenport for a<=X^(1/4), where X/a^2>=sqrt(X); for larger a use absolute values with sum X/a^2=O(X^(3/4)). This yields the same uniform estimate for lambda for each A.

Set b_P(ell)=lambda(ell) w(ell) for 1<=ell<=P, zero elsewhere. Expansion of the actual finite square and complete multiplicativity of lambda give

    bhat_P(alpha)=sum_{d<=z^2} c_d lambda(d) sum_{n<=P/d} lambda(n)e(alpha d n).

For all those d we have P/d>=P^.55. Thus the uniform estimate applies to each inner sum with arbitrary log savings. Since

    sum_{d<=z^2}|c_d|/d <= sum_{d<=z^2} 3^omega(d)/d <= (1+log(z^2))^3,

by majorizing with the ternary divisor function and its three harmonic variables, we obtain

    sup_alpha |bhat_P(alpha)| <<_A P/L^A                      (3)

for every fixed A>0. No scale of a growing shift is inserted into Davenport's theorem; the frequency alpha*d is arbitrary and permitted. This proves a uniform Fourier norm of the labelled parity weights, not a fixed-target convolution bound.

### 4. Local moving-threshold maximal estimate (unconditional)

Write I=[N0,N0+H-1] intersect integers. Given P, list all q r in increasing order with u>9/16, u<t<=1, s>597/400 (no moving core ceiling). Products are distinct and the list has at most P^2 entries. For each product a let f_a(n) be the indicator of positive multiples of a within the fixed n-window [N0-P,N0+H-2] intersect [1,floor(P^1.68)]. This latter truncation is essential for disjoint supports by §1. For any eligible height N in I, all integer triples associated with a are counted by convolution f_a*b_P at N, provided a<=N/P^delta. The moving cutoff is a prefix of the fixed sorted list. Consequently

    S(P,N)=sum_{a<=N/P^delta}(f_a*b_P)(N).                  (4)

Pad the sorted list to a power of two using empty terms. In the nested binary decomposition into contiguous blocks, every prefix is a disjoint union of at most R=1+ceil(log_2(max(1,#list))) blocks. Each block B has f_B=sum_{a in B} f_a. By Cauchy and then summing all blocks (including blocks not in any chosen prefix),

    sum_{eligible N in I}|S(P,N)|^2
        <= R sum_{B} sum_{N in Z}|(f_B*b_P)(N)|^2
        <= R * sup_alpha |bhat_P(alpha)|^2 * sum_B ||f_B||_2^2.

In each fixed binary level the blocks partition the list. Their integer supports are disjoint (the high pair uniqueness in §1), so sum over that level of ||f_B||_2^2 equals the count of n in the truncated window divisible by a product in the list, at most H+P. There are R levels, and R<<1+L because #list<=P^2. Inserting (3) proves (2), with arbitrary adjusted log exponent. Chebyshev and m~P/L prove the stated local exceptional-height estimate. For an interval of length H>=P/L^C choose B>C+1. This proof accommodates all moving prefix boundaries exactly, and is valid with even heights selected or not.

### 5. Primary-source and transfer audit

Davenport, *On some infinite series involving arithmetical functions (II)*, QJM 8 (1937), 313--320, DOI https://doi.org/10.1093/qmath/os-8.1.313. The original PDF was paywalled in the session; the exact uniform bound above and its Plancherel use were checked in the proof of Thm 1.3, Appendix B p.61, T. Tao and J. Teräväinen, *Quantitative bounds for Gowers uniformity of the Möbius and von Mangoldt functions*, https://ora.ox.ac.uk/objects/uuid%3Af6f633c2-9478-4d3d-8aa3-ada09f8f22e1/files/r6682x6790#page=61, where source [7] is the 1937 Davenport article. Ben Green's ICM 2006 article, *Generalising the Hardy--Littlewood method for primes*, Proposition 4.1 and its discussion pp.380--381, confirms the alpha-uniform quantifier and contrasts the major/minor-arc proof with fixed shift assumptions (https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2006.2/ICM2006.2.ocr.pdf#page=390). The transfer from mu to lambda, from lambda to the actual weighted row sequence, and the moving-prefix Plancherel estimate were derived above rather than assumed from those sources.

The usual short-interval results do not certify (JP45). For example Matomäki--Radziwiłł, arXiv:1502.02374, concerns cancellation on almost all short intervals for the unweighted Liouville sequence, not the actual moving reflected product-labeled subset. Matomäki's arXiv:2012.11565 counts a product of at most two primes in almost all very short intervals via a weighted sieve, not the simultaneous prime q,r at these fixed locations with row label N-qrv. These search leads were screened at statement level, not invoked as transferred theorems. Hughes arXiv:2612.15815, Theorem 12, is also not used: its fixed shift and almost-all h quantifiers do not yield the uniform pointwise reflected target. The present proof instead isolates the exact signed target with unweighted classical Davenport input.

## First unsupported estimate / gaps

(JP45) remains unproved. In particular, the unsigned floor discrepancy T(P,N) at level P^.45 in the high region needs new genuine joint dispersion, and (2) cannot replace the required lower bound S>=-.01m at **every** height. Even if the unsigned T is proved uniformly <=.02m, the argument presently gives the cap only outside the small local exceptional set; no Goldbach implication by an almost-all result is allowed. The Davenport constant is ineffective, and no finite threshold for the conditional implication is claimed. The known singleton and cofactor EH envelopes 98ceeb3 and ee3a0c8 neither prove nor refute (JP45).

## Quantitative gain / tests

The sufficient joint level is .45 with an explicit combined discrepancy allowance .03m (the integer-weight parity factor halves the ideal coefficient). The local signed mean-square bound is unconditional for every fixed log saving, including the changing core threshold. It does not assume independent root or residual marks. Companion committed at [38345e75](https://github.com/paulbado/Goldbachproof/commit/38345e75dda7bc5140d411315f31839d1eae3444). The finite tests use exact rational arithmetic: 209838 grid cells, and 96 even heights over P=101,503,1009,2003, checking the coefficient bound, finite quadratic sum, convolution label uniqueness, both signed/unsigned identities, the prime upper inequality, and exact binary-prefix partitions. Output: rational area cap .05960333320523; conditional limit 89/600 and positive slack 1/1500; all checks pass. These finite tests are not a substitute for the analytical proof. Lean/lake were not executable in the session, so no Lean certification.

## Next action

Seek a genuine high-root joint large-modulus remainder estimate for T (not another positive singleton envelope), and a pointwise anti-concentration/dispersion transfer for the signed convolution at the exceptional heights in (2), or a precise obstruction to that transfer. The first unsupported global bound V_(16,rest)^+<=.296 is unchanged, along with Lemma Ω and Mur II. Main untouched; no API pay calls, reruns, workflow or cap changes; no cost claim beyond the coordinator's separate campaign audit.
