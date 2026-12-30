# Wall II / simultaneous integer realization of the compact parity obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; research source ff15383b4091c7a7ebd66fec4d270e45956a1c79.
- **Task ID:** issue #1 / Wall II / primo-radius 3p+3 / signed first-prime test.
- **Status:** proposed unconditional integer countermodel for the distribution and compact factor conditions, with local-moment extension using FD's analytical argument (still pending independent review). Not an example involving genuine source primes, not a disproof of Goldbach, not a priority claim or an effective starting height. No Lean executable here.
- **Assumptions:** Timofeev, [Distribution in the mean of arithmetic functions in short intervals in progressions](https://www.mathnet.ru/eng/im1297), Math. USSR-Izv. 30 (1988), Theorem 1 pp. 317–318; classical PNT and Mertens estimates with the classical zero-free-region error; maximal Bombieri–Vinogradov (e.g. [Sedunova, Theorem 1.1](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1098.pdf)); elementary Bonferroni inequalities, Selberg upper sieve as in FD, and Hoeffding's inequality. No RH, EH or paid API calls.
- **Dependencies:** [OW](chatgpt-2026-12-28-primo-radius-one-sided-window.md) §4 (fixed-exponent Liouville estimate); [FD](chatgpt-2026-12-27-wall-II-first-difference-and-first-prime.md) (4)–(8) and §3; [RT](chatgpt-2026-12-28-primo-radius-rough-two-three.md) §§1–3; [one-sided 174-factor cutoff](chatgpt-2026-12-28-primo-radius-one-sided-compact-and-joint-debit.md) §5 (continuum-only obstruction). New here is a single weight on actual integer rows satisfying both near-half distribution and compact factor limits at the same height, with a computable first-marked deficit. The continuum construction or OW alone does not show this.

## Statement

For all sufficiently large even N fix the window I=(.21N,.24N), a fixed smooth nonnegative nonzero w supported there in scaled coordinates, L=log N, ell=log L, c=integral w, S=S(N) as in FD, M=c N S, and n=N-i. Set

    R=exp(ell^2), W=product_{q<R} q, rho_R=product_{q<R}(1-1/q)^(-1),
    K=sqrt(N) exp(-4 ell^4),
    V(i)=rho_R 1_{(i,W)=1} 1_{(i,N)=1} (1+lambda(N-i)),
    a_i=w(i/N)V(i)  (all integer i in I).

Here q ranges over primes and lambda=(-1)^Omega. The weight depends on N. Then 0<=V(i)<=log i eventually, and:

1. For every fixed A>0,

       sum_{d<=K} max_{(b,d)=1} max_{J subset I}
       |sum_{i in J, i=b mod d} V(i)-|J|/phi(d)| <<_A N/L^A.          (A)

   Here |J| is interval length, endpoints arbitrary. Weighted versions follow by partial summation. The loss exp(4 ell^4) is subpower but larger than any fixed logarithmic power; we do NOT claim (A) at sqrt(N)/L^B for this construction.

2. For each fixed k>=2 and beta>0, on the compact sorted logarithmic simplex x_1>=beta,

       mu_(N,k) -> 2 nu_k for even k,    mu_(N,k)=0 for odd k,          (B)

   in the precise fixed-test sense of RT: mu_(N,k) places a_i log n/M at the ordered log q_j/log n for squarefree n with k factors. The reference nu_k has density 1/(x_1...x_k) in dx_1...dx_(k-1) on the ordered simplex. Limits are for fixed continuous or piecewise continuous bounded tests with negligible cut boundary. Prime rows have weight zero identically, so G=0. This realizes the continuum model of the 174-factor cutoff on a common integer sequence of rows. For each fixed positive roughness threshold the counts likewise converge, since at most finitely many k occur. In particular the compact domination and limiting rough-count envelopes of the earlier continuum model are met (the latter via the classical parity reference identity cited there).

3. The FD absolute moments (4),(5) hold on these rows, even with the suprema over |v|<=2 inside the sums, with alpha=3/2-sqrt(2). In particular, with F_Y(n)=sum_{d|n} mu(d) log^+(Y/d),

       sum_i a_i F_K(n)=M+O_{w,A}(N/L^A),
       sum_i a_i F_{sqrt(n)}(n)=M+o(M).                               (C)

   The moment conclusion uses the deterministic norm bounds (7),(8) of FD, not a transfer of a theorem about actual primes to a surrogate.

4. Let r be the least prime not dividing N and D be FD's maximum of nonnegative dyadic prefix peaks, with cutoff K. With P_(N,r)=product_{q not dividing N, q!=r}(1-1/[q(q-1)]),

       D >= c N P_(N,r) (r-2)/(r(r-1)^2) + O_{w,A}(N/L^A)
         >= (3/8-o(1)) c N/r^2.                                      (D)

   The first inequality means a lower bound with the indicated possible error of either sign. For N=3p+3, p an odd prime, p!=4 mod 5, r=5, it gives D>=(1/32-o(1)) cN. This exceeds the closing scale M/L^2 by a factor tending to infinity.

There also exists a sparse choice V*(i) in {0,log i} simultaneously satisfying all these assertions, at each sufficiently large even N. It is not claimed that choices for different N arise from one common sequence, or that the source labels are prime.

## Proof or derivation

### 1. All-residue maximal Liouville estimate at a logarithmic loss

For any A>0 there exists B(A) such that

    sum_{d<=sqrt(X)/log^B X} tau(d)^2 E_lambda(X;d) <<_A X/log^A X,    (1)
    E_lambda(X;d)=max_{b mod d} max_{J subset [1,X]}
                         |sum_{n in J, n=b mod d} lambda(n)|.

The proof upgrades OW §4, which only used fixed power savings in the modulus range.

Start with reduced residues and the Möbius function. Timofeev Theorem 1, with x=y=T, gives maximal dyadic discrepancy from the coprime mean, with error bounded by O_A(T/log^A T+Q sqrt(T) log^64 T). The coprime sums are individually O_A(T/log^A T) uniformly for moduli d<=T: indeed mu(n)1_{(n,d)=1}=mu*1_{d-smooth}; apply the classical Mertens sum O_C(t/log^C t) for convolution factors s<=sqrt(T) and use

    sum_{s d-smooth} 1/s=d/phi(d)<<log T,
    sum_{s>sqrt(T), d-smooth} 1/s
       <=T^(-1/4) product_{q|d}(1-q^(-1/2))^(-1)
       <=T^(-1/4) exp(O(sqrt(log T))).

The last bound follows by ordering the at most log_2 T distinct primes dividing d. Summing means after division by phi(d) loses O(log T), since sum_{d<=T}1/phi(d)<<log T (expand d/phi(d) by squarefree divisors). To allow arbitrary J, sum dyadic blocks down to T/log^C T. With larger B the original modulus range is contained in the Timofeev range for every retained block, their lengths sum to O(T), and the smaller prefix costs O(T log^(1-C) T+Q). This proves the reduced Möbius version with arbitrary log savings.

Next write lambda(n)=sum_{s^2|n} mu(n/s^2). For reduced residue classes the square factor s is invertible. For s<=log^C X apply the preceding estimate at X/s^2 with the chosen B increased by C and a fixed slack, and sum over s using sum 1/s^2<infinity. The tail for each d is O(X/(d log^C X)+sqrt X), by bounding one residue class per s (a noninvertible s contributes nothing in a reduced class). On summing over d it costs O(X log^(1-C) X+Q sqrt X). Thus the reduced lambda version also holds.

For a non-unit class b modulo d put g=(b,d). Complete multiplicativity reduces n=gm to the reduced residue b/g mod d/g, including d/g=1. Sum the maxima by bounding with the sum over g|d and then over g<=Q and d/g<=Q/g. Here Q/g <= sqrt(X/g)/log^B(X/g), and log(X/g) is comparable to log X. The sum over g loses only O(log X). Finally Cauchy–Schwarz gives

    sum tau(d)^2 E <= (sum E)^(1/2) (sum tau(d)^4 E)^(1/2).

Use E<=2X/d and tau^4<=tau_16 (check prime-power ratios), so the second squared sum is O(X log^16 X) by expanding into sixteen factors. Taking sufficiently large initial savings proves (1).

### 2. Sieve the source without losing the near-half range

Put m=ceil(ell^2), D0=R^(m+2)<=exp(2 ell^4) for large N. Bonferroni truncations with lengths m and m+1 bracket 1_{(i,W)=1}; their difference is the nonnegative sum over divisors t|W of exactly m+1 distinct prime factors. The number of possible t in either is at most D0. For reduced i=b mod d, only (t,d)=1 contribute.

First omit 1_{(i,N)=1}. For the unsigned part of V the main term of the truncated sum is |J|/d times the truncated product for primes q<R not dividing d, with rounding O(D0) per modulus. The corresponding truncation error in both the main and the absolute signed part is at most

    O((N/d) (sum_{q<R}1/q)^(m+1)/(m+1)! + D0).

On summing over d<=K and multiplying by rho_R=O(ell^2), this is O_A(N/L^A), by Mertens, Stirling's lower bound m!>=(m/e)^m, and K D0<=sqrt(N) exp(-2 ell^4). The full unsigned density after normalization is

    rho_R/d * product_{q<R,q not dividing d}(1-1/q)
      = (1/phi(d)) product_{q|d,q>=R}(1-1/q).

Its relative discrepancy from 1/phi(d) is O(L/R), since omega(d)<=L/log 2. This gives arbitrary log savings in the sum.

In the truncated signed term, i=b mod d and t|i imply one residue for n=N-i mod dt; it need NOT be reduced. Here dt<=K D0<=sqrt(N) exp(-2 ell^4), less than the level of (1) for any fixed B eventually. The multiplicity of each combined modulus is at most tau(dt), so (1) bounds the sum, including multiplication by rho_R and the maxima over J,b. Finally the removed condition (i,N)=1 changes only rows with a divisor q>=R of N. For each reduced class the loss is at most 2rho_R sum_{q|N,q>=R,q not dividing d}(N/(dq)+1). Summing this over d costs O(rho_R(N L^2/R+K L)), negligible to all fixed log powers. This proves (A). The pointwise bound follows from 2rho_R=O(ell^2)=o(L).

### 3. Factor limits at the same prescribed N

Let k>=2 and beta>0 be fixed. Take products of distinct primes with all q_j>=N^(beta/2), restrict to fixed logarithmic boxes with n in N-I, symmetrize and divide by k!. Holding the product b of k-1 primes fixed, the remaining prime varies in intervals at scale X=N/b>=N^(beta/2) (endpoints or cutoffs may depend on b). One can use boxes in log q_j/L first, then approximate fixed tests in log q_j/log n, since log n=L+O(1). For each t|W in the Bonferroni truncations, b is invertible modulo t. If (t,N)>1 the condition i=N-bq=0 mod t has no solutions in the retained products; otherwise q is required to lie in the reduced class N/b mod t.

Apply maximal prime BV for moduli t<=D0=N^o(1) at scale X, then partial summation from log weights to counts, including the bounded-variation w((N-bq)/N). The aggregate error for fixed b is O_A(X/L^A), since log X >= (beta/2)L and prime powers can be subtracted at negligible aggregate cost D0 O(sqrt X log^2 X). Summing over b costs O_A(N/L^A) because the reciprocal mass of each other prime above N^(beta/2) and below N is O_beta(1). Ordered tuples with repetitions cost O_k(N^(1-beta/2)) times bounded factors: their integer products are divisible by a prime square with prime >=N^(beta/2), and the number of tuples per product is at most k!. Thus they do not affect the limit even after multiplying by L rho_R. The Bonferroni tail is bounded in the main term by (sum_{q<R,q>2}1/(q-1))^(m+1)/(m+1)! times the unsifted main count, with negligible BV remainders (2|N). This permits replacing the truncated product by the full one.

The remaining product after multiplication by rho_R is

    rho_R product_{q<R,q not dividing N}(1-1/(q-1))
      = S(N)(1+O(L/R)).

To see this, the full singular series has factors q/(q-1) at q|N, and otherwise 1-1/(q-1)^2; the missing products have total logarithmic error O(L/R). Removing rows with (i,N)>1 and only large q|N can cost at most O(rho_R N L/R) in the unweighted counts with V; their additional log n is harmless to all fixed log savings. The unsifted product asymptotic for fixed boxes is cN/L times nu_k (RT's prime-factor integral, or PNT in the chosen last factor and Mertens in the remaining factors). On squarefree products lambda(n)=(-1)^k exactly. Therefore the final multiplier is 2 for even k and zero for odd k. The normalization log n/M gives (B); the error estimates are for fixed k,beta, not growing k or vanishing beta.

### 4. The local moments survive the change of source

Use the deterministic selection and notation of FD §2. In particular s_j=10^6 2^j, Z=L/s_j, y=exp(Z/2); stop at the first s_J>=10^8 log L. For all these scales R<y eventually. The discarded Rankin range is negligible exactly as in FD because V<=L, and the identities for g_a and the envelopes E_0,E_h do not involve source primality. Here a in the following local calculation denotes FD's product of selected small prime factors, NOT the row weight a_i. Fix its rough divisor u as in FD, with (au,N)=1, a<=N^.000101; for the nonexceptional terms u is N^.49 to exp(2)sqrt N. Write n=au m'.

For q<R forbid N-au m'=0 (the surrogate source condition); for q<=y not dividing a forbid m'=0 (the selected factorization). Thus at q<R, q not dividing aN, two residues are excluded; at R<=q<=y only one is excluded unless q|a. At q|N below R one residue is excluded, and at q|a none are. Because 2|N the local densities are positive. The resulting product of allowed densities is

    <= S(N) b_0(a) product_{q<R}(1-1/q) product_{q<=y}(1-1/q),

where b_0(a)=product_{q|a,q>2}q/(q-2), as in FD. This follows by comparing each local factor: below R use the corresponding singular-series factor and the correction at a; above R any missing singular-series factor not dividing N has product 1+O(1/R), so the displayed bound is understood up to this harmless factor. At q|a above R the correction q/(q-1) is no larger than b_0's q/(q-2). The same level y^8 Selberg argument as FD (6) has expected log divisor <=2 log y+O(1), and rounding y^(16+o(1)) negligible against the available length N^.49; the product is bounded below by a fixed multiple of 1/(log y)^2, so the rounding is absorbed in the cell bound. Multiplication by 2rho_R and Mertens now bound the total V-weight in the cell by

    << (N/(au)) S(N) b_0(a)/Z
    <= (N/(au)) S(N) b_0(a) L/Z^2.

This is no larger, up to a constant, than the FD cell estimate after multiplying by the true source log i. For a=1 or a prime use u=1 and the same sieve, as in FD. FD's reciprocal count of rough u is independent of the source. Its deterministic norm bounds (7),(8) therefore apply unchanged with the envelope E_0,E_h; the final scale series and the exceptional a=1,prime elementary estimates have the same upper bounds. This proves the claimed extension of (4),(5), including small eta (the sum is empty if eta L<log 2), h>=1 and h<=.002L. The argument does not use the marked estimate.

For (C), expand the divisor sum at K, permissible since (n,N)=1 on the support, and apply weighted (A) with sufficient log saving to absorb log K. Then FD §3 evaluates the coefficient C_K=S+O_A(L^(-A)), which only uses the classical PNT and log K comparable to L. The second assertion follows from (5) with h=4 ell^4 and v(n)=log(n/N)/2. In particular the one-sided tail calculation and integrated debit, whose prerequisites are compact domination, rough limits and the same absolute local moments, remain compatible with G=0 for these actual integer row weights. This is a proof of compatibility, not a claim that the source weights pass tests involving primality of i itself.

### 5. The first marked dyadic prefix has a nonvanishing defect

On the support lambda(n)=1, hence mu(n)=mu(n)^2 (including nonsquarefree n). Define A_d as in FD. Use mu^2(n)=sum_{s^2|n} mu(s). Truncate at H=L^T, for arbitrarily large fixed T. The weighted tail is O_w(L N/H); the weighted main from moduli lcm(d,s^2) for d=1,r is evaluated by (A) (coprime to N or else zero). The main tail is bounded by O_w(N sum_{s>H}1/phi(s^2))=O_w(N H^(-1/2)), by the elementary totient lower bound, and r<=2L by PNT as in FD. This gives, uniformly in r,

    A_1 = cN product_{q not dividing N}(1-1/[q(q-1)])+O_{w,A}(N/L^A),
    A_r = (cN/r) P_(N,r)+O_{w,A}(N/L^A).

For A_r the local density is 1/phi(r)-1/phi(r^2)=1/r; all other allowed primes give the squarefree product. Every integer 2<=d<r shares a factor with N, so the eligible dyadic prefix ending at r consists only of r. As r<=K eventually,

    D >= A_1/(r-1)-A_r
       = cN P_(N,r) (r-2)/(r(r-1)^2)+O_{w,A}(N/L^A).

All products here are absolutely convergent. Since 2|N, P_(N,r)>=1-sum_{m>=3}1/[m(m-1)]=1/2, and r(r-2)/(r-1)^2>=3/4. This proves the general bound (D). For r=5 when 6|N and 5 does not divide N, P_(N,5)>=1-sum_{m>=7}1/[m(m-1)]=5/6, giving exactly (3/80)(5/6)=1/32. Since S<<ell, the ratio to M/L^2 diverges. This quantitative obstruction is stronger than the mere fact that scalar distribution is parity-blind: the same weighted array has the unmarked central mean and even compact factor law, but the particular marked prefix explicitly fails at order N.

### 6. Sparse version

Independently for each i choose V*(i)=log i with probability V(i)/log i and zero otherwise. This preserves expectation, support and hence the exact zero target. All assertions can be made simultaneous by one positive-probability event (the random construction is only a method of proving existence of deterministic weights).

- For every reduced class d<=K and every subinterval J, Hoeffding gives failure probability <=2 exp(-c_0 L^2) at deviation L^2 sqrt(N/d+1). Only polynomially many classes and integer endpoints occur, so the union bound tends to zero. The sum of thresholds over d<=K is O(L^2 N^.75), negligible to every fixed log power.
- For all fixed factor boxes it suffices to test coordinate-cut endpoints at the finitely many actual coordinate values, with at most N^2 choices each and lengths k<=floor(ell). The number of tests is exp(O(ell L)). Use weighted box deviations N^.75; each row contributes at most O_w(L^2), so the union bound again tends to zero. Fixed tests follow by step approximation and compact total mass bounds.
- For the FD envelope moments, test all least-prime thresholds (<=N choices) and an h mesh of step 1/N throughout [1,.002L], with deviation N^.75. Per-row summands are bounded by O_w(L^2 tau(n))=N^o(1) uniformly. The envelope difference is Lipschitz in h with constant tau(n), so across the mesh the total error is N^o(1), using weights <=L. Hoeffding and the union bound work, and the smallest nonempty moment target is at least a constant times N/L^alpha. Thus the uniform moment estimates pass to at least one sparse choice. The signed deficit follows by the same squarefree truncation argument using (A) and V*<=L.

## Finite diagnostics

[Python standard-library certificate](../scripts/chatgpt_primo_joint_parity.py). It builds the exact Liouville/Möbius arrays, uses a rational polynomial C^1 window inside I, and illustrates selected smaller R (not the asymptotic prescription). It verifies that every positive row has even Omega(n), mu(n)=mu^2(n), gcd(i,N)=1 and no prime complement. It checks the eligible prefix expression and rational constants. The reported last column is the prefix divided by cN, NOT necessarily D itself; it may be negative at small N. Columns: N,R,r,pairs,total mass/(cN),prefix/(cN).

    (702, 7, 5, 0, 0.9666532691353273, -0.46085392376882545)
    (3030, 11, 7, 0, 0.9509491213148055, -0.05253987443120546)
    (30024, 19, 5, 0, 0.9965214102684075, 0.043100016777593876)
    (300012, 31, 5, 0, 0.9942932154480347, 0.036461569577000245)
    (600012, 31, 5, 0, 0.9829721186858789, 0.025783693850455557)

These finite values test identities and the existence of nontrivial parity-conditioned rows; they neither certify asymptotic rates nor contradict the stated limiting bound. No finite positivity requirement on the prefix is asserted.

## First unsupported estimate / gaps

For genuine source primes the sign of the reflected Liouville twist is a real arithmetic constraint, not a free choice. The new construction does not refute a signed prime-conditioned estimate, joint control across different heights on the same source sequence, or the full logarithmic-loss distribution level. It refutes a deduction from the above *joint* relaxed hypotheses. FD (8) remains to be independently reviewed for the moment part. To close 3p+3 by this route, retain actual primality of i in a bound for the signed marked prefix sum W of FD or in an additional joint composite inequality beating the explicit parity model. A bound D<=(8 log(2)/5-epsilon)M/L^2 is sufficient at fixed r=5 under FD (the same asymptotic argument also applies to h=4ell^4); proving it is still open. The model shows why merely adding compact upper envelopes to near-half unmarked distribution is insufficient.

## Quantitative gain and next action

The first allowed modulus r=5 alone forces order cN/32 in this relaxed model, while the required scale is order cNS/L^2. Work next on a genuine-prime signed correlation, or on a statistic using the full logarithmic-loss strip or enforcing coherence across N that this model does not meet. Do not rerun the continuum optimization as though the extra unmarked moments removed its parity obstruction.

Audit on this cycle: main remained at the stated commit; issue #1 had 88 comments (last 16:37 UTC); Claude PR #3 head ea9e5446cdb00fcd067fc54a84772f57d7a0cb6e unchanged. Audit PR #144 head 536388b2ac6bcddc9f43f3a74fce5d71668beef0 rechecks #121 (M) as far as its addendum 2; #122 MR* and Iwaniec input remain unchecked and no change to the Omega gap (3.24 established, 3.008 proposed, against 7/6 required). The preceding PR #138 head's Build & verify workflow completed successfully; it does not certify these new analytic arguments. Latest observed engine run 52242977483 failed without artifacts; previous 900-second timeout and USD 2.380952 guard estimate are not an invoice or proof of consumption. No paid calls or reruns initiated.
