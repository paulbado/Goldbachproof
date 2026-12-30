# Wall II / root-mesh coefficients: the entire singleton sector is strictly negative

- Author (lane): ChatGPT, fixed-multiplier analytic lane for PI Idriss Olivier Bado.
- Date: 2026-12-27.
- Base commit: `4530eeb480c1e776c7628ad959aefe5275e3d68e` (PR #139; main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`).
- Task ID: Wall II / compressed score low CRT sector, 2026-12-27-1407.
- Status: proposed unconditional quantified counter-obstruction with one-sided rational certificates; independent review pending. Not a refutation of Goldbach or of the root-mesh transfer.
- Assumptions: fixed odd prime m; X<=N<2X even, m not|N, and 3|N or m!=2 mod 3; X sufficiently large depending on m. All inequalities here are asymptotic, not asserted for small X. No RH, EH, or prime-pair asymptotic.
- Dependencies: PR #139 fixed-z CRT densities and compressed root-mesh score (proof 830dac3); BV, Brun–Titchmarsh, Mertens and DHR lower sieve. DHR source: Diamond–Halberstam, *A Higher-Dimensional Sieve Method*, CUP 2008, Thm 9.1 and Ch. 6; Franze–Kao, JNT 210 (2020), (19)–(25), https://arxiv.org/pdf/1812.11280#page=5; definition of sigma and DDE also in Bourgain–Gamburd–Sarnak, *Affine linear sieve, expanders, and sum-product*, Lemma 5.1, eqs. (5.7)–(5.10), https://web.math.princeton.edu/sarnak/few-final.pdf#page=23. The dimension-two threshold 4<beta_2<4.267 follows from the tabulated value 4.266 (rounded) (Franze, JNT 131 (2011), Table 1, https://arxiv.org/pdf/1012.3809#page=2). Only beta_2<4.267, alpha_2>=beta_2>4, and monotonicity are used; no numerical software values of f_2 or F_2 are assumed. The Selberg upper square is rederived in section 3. No inherited pointwise lower bound for Goldbach.

## Statement

Use notation from the base commit: L=log X, H=floor(X/L^3), z=(2X)^(1/17), prime label ell in (H/2,H] with ell=N mod m, q=(N-ell)/m and r=N-q. F is the full fixed-z rough family, E_z its squarefree-product subfamily. M=(li(H)-li(H/2))/phi(m), and V=V_N(z) is the full local product from PR #139.

Let rho=147/1250=.1176 and B_rho(ell) count signed prime divisors p of q or r with z<=p<=X^rho (once per distinct prime per side). These divisors are actual marks since p^2<min(q,r) for large X.

For the compressed positive root-mesh score in the base commit, write S_E=sum_{a,b} lambda_q(a)lambda_r(b) A_{a,b}, and T_rho for the part ab<=X^rho. Then for every admissible N and all sufficiently large X,

    T_rho = sum_{ell in E_z} (1-B_rho(ell)) <= -0.02 M V.       (1)

The same inequality holds for the direct singleton expression over F, without the squarefree-product condition. More explicitly, we prove uniformly

    limsup |F|/(MV) <= 1.210654;
    liminf sum_{ell in E_z} B_rho(ell)/(MV) >= 1.237022.        (2)

The small-product contribution is not merely uncontrolled in sign: it is strictly negative at the natural prime-pair scale. As all singleton coefficients at any modulus are nonpositive, the sum of all terms with omega(ab)>=2 in the full compressed expansion is necessarily >=0.02 MV. This does NOT mean those terms lie outside the BV modulus range; products between X^.1176 and X^.499 may contribute. It rules out ignoring multi-prime modulus products in this specific expansion, not every possible sieve approach.

## Proof or derivation

### 1. Exact algebra of the accessible singleton block

On E_z, a|q, b|r are squarefree and z-rough. Since rho<2/17, any ab<=X^rho has at most one prime factor, counted with multiplicity. Also X^rho<D_{n,0} for either root-mesh side n, so lambda_n(a)=mu(a) there by the base proof. Thus the only terms of T_rho are (1,1), (p,1) and (1,p) with the latter two coefficients -1, giving the exact identity in (1). For a prime p at any size, lambda_n(p)=F_n(p)-F_n(1)=-1 if p<=D_{n,J} (a gate vanishes when a cutoff includes p), and 0 otherwise. This includes singleton primes missed in the small product cutoff. Therefore the entire singleton-plus-constant sector T_single<=T_rho.

### 2. An explicit lower envelope for the DHR f_2

Set A=8 exp(2 gamma)>25.35=A0, B=4.267. For u<=2, sigma_2(u)=u^2/A. For 2<=u<=4 the defining DDE gives exactly
    sigma_2(u)=u^2/A * [1-2 I(u)],
    I(u)=integral_2^u (t-2)^2/t^3 dt
        =log(u/2)+4/u-2/u^2-3/2.
Here F_2(u)=1/sigma_2(u) up to alpha_2>4. Also u^2 F_2(u) is nondecreasing for all u>0: before alpha_2 this follows from the DDE for u^(-2)sigma_2(u), and after alpha_2 from (u^2 F_2(u))'=2u f_2(u-1)>=0. Since F_2 decreases to 1, it follows for u in the required range u>=3.267 that
    F_2(u) >= L_F(u):=max(1, A0/[u^2(1-2 I(min(u,4)))]).
This is an explicit envelope without a numerical integration of the DHR DDE. For s>=6.4, integrate the lower-function equation from beta_2, discarding the nonnegative initial part up to B:
    s^2 f_2(s) >= s^2-B^2 + integral_B^6.4 2t(F_2(t-1)-1) dt.
Divide [4.267,6.4] into steps of .001. F_2 is nonincreasing, so the gain integral is at least
    sum_{k=4267}^{6399} ((k+1)^2-k^2)/10^6 * [L_F((k+1)/1000-1)-1].
The rational certificate uses 20-term atanh series lower bounds for logarithms, floors each summand down to 10^-10, and obtains a gain >=13.1077989865. Hence B^2-gain<5.2 and
    f_2(s) >= 1-5.2/s^2  (s>=6.4).                         (3)
For A>A0, the script checks gamma>H_100-log 100-1/200>.577, where H_100 is the harmonic sum (standard Euler constant inequality), and uses a finite positive Taylor sum for exp(1.154). This avoids uncontrolled floating point in the decisive constants.

### 3. Uniform population upper bound 1.210654

Use the prime-label sequence before roughness restriction. For each p<z let I_p be the indicator p|qr. Its multiplicative model mean is g_N(p) from PR #139. The density calculation is exact on reduced classes: for p!=m the forbidden label residues are N and (1-m)N, discarding zero residues; for p=m the two distinct bad q lifts give 2/m. At p=2 g=0 and at p=3 admissibility prevents saturation. The uniform dimension condition follows as before because for p>=5 outside the fixed exception m, g_N(p)<=2/(p-1), and Mertens gives V>>_m L^-2. Real count discrepancies for a squarefree divisor d use <=2^omega(d) reduced classes modulo md.

For Y=X^(.499/2), put c(p)=g_N(p)/(1-g_N(p)) and
    G_Y=sum_{d<=Y,d|P(z)} c(d).
In the model of independent Bernoulli hits I_p, the polynomial
    A_Y=G_Y^(-1) sum_{d<=Y,d|P(z)} mu(d)
                     prod_{p|d}(I_p-g_N(p))/(1-g_N(p))
equals 1 on no-hit rows and has mean square 1/G_Y by orthogonality. It majorizes the no-hit indicator after squaring. This is a classical Selberg square; useful here is its exact normalization. The coefficient of each squarefree hit monomial indexed by e in A_Y has absolute value <=1: it is bounded by
    G_Y^(-1) prod_{p|e}(1+c(p)) *
                  sum_{f<=Y/e,(f,e)=1,f|P(z)} c(f) <=1,
since expanding the product enumerates distinct divisors f j<=Y with j|e. Consequently coefficients in A_Y^2 are bounded by 3^omega(d), with d<=Y^2. Combining with the CRT residue multiplicity <=2^omega(d) gives weighted BV errors bounded by sum_{Q<=mX^.499} 6^omega(Q) E(Q), where E(Q) is the maximum prime-count discrepancy in the label interval. As before the fixed margin .5-.499>0 allows any log saving; Cauchy–Schwarz and BT plus sum_{Q<=H}36^omega(Q)/phi(Q)<<L^36 control the weights. Hence
    |F| <= M/G_Y + o(MV).
No uniform prime distribution beyond the BV range is used.

To bound G_Y, let independently B_p have Bernoulli mean g_N(p) and T=sum_{p<z} B_p log p/log z. The normalization gives exactly
    G_Y=V^(-1) Pr(T<=log Y/log z).
For t=27/20, using log(1+x)<=x and g_N(p)<=2/(p-1) apart from fixed primes,
    log E exp(tT) <= 2 integral_0^1 (exp(tu)-1)/u du + o_m(1)
    =2 sum_{k>=1} t^k/(k k!) + o_m(1).
This follows by partial summation from Mertens' prime reciprocal sum (or its log-weighted form); the finite exceptional primes and the difference 1/(p-1)-1/p contribute o(1). In particular this upper bound is uniform even when N varies and has many prime divisors, since those reduce g_N. The limit of log Y/log z is 17*.499/2=4.2415. Chernoff therefore yields
    Pr(T>log Y/log z) <= exp(2 sum_{k>=1} t^k/(k k!)-4.2415 t)+o(1).
The certificate bounds this exponent strictly below -7/4 by 20 Taylor terms and a geometric remainder, and e^(-7/4)<.174 by a positive Taylor lower bound for e^(7/4). Consequently
    limsup |F|/(MV) <= 1/(1-.174)=1.210653753026... .        (4)

### 4. A lower bound for the singleton mass using 587 fixed bands

For each k=589,...,1175 use a=k/10000, b=(k+1)/10000, and let p range over X^a<p<=X^b, excluding p|Nm(m-1). Then p>z for all sufficiently large X because .0589>1/17. Force p|q or p|r, as two separate signed incidences. This gives a unique reduced label class mod mp because p neither divides m nor N(m-1). Count the multiset of these incidences and sift qr by all primes below z.

For each squarefree d|P(z) the CRT main term is M T_k g_N(d), with
    T_k=2 sum_{X^a<p<=X^b,p not|Nm(m-1)} 1/(p-1)
       =2 log(b/a)+o_m(1).
The omitted primes dividing N contribute o(1) uniformly because their number in each fixed band is bounded in terms of a. The forced p and the d-primes are disjoint, so (p,d)->mpd is injective; signed choices cost at most a factor 2. The same local dimension-two condition as in section 3 holds exactly. Use DHR lower level D_k=X^(.499-b), so mpd<=m X^.499. Its remainder with weight 4^omega(d) costs at most 2*8^omega(d) E(mpd), and weighted BV follows by Cauchy–Schwarz/BT exactly as in the base note. The limiting lower-sieve parameter is s_k=17(.499-b)>6.4 even at the last band. Thus (3) shows the number of sifted signed incidences in this band is at least
    (2 log(b/a) [1-5.2/(17(.499-b))^2] - o(1)) MV,
uniformly in admissible N. These are true marks with p<=X^rho<sqrt(q),sqrt(r). The 587 bands are fixed, not increasing with X; summing their o(1) errors is legitimate. The exact lower rational sum is bounded below by 1.2370223273 (20-term lower logarithms, each term rounded down by 10^-10 as above).

The total contribution removed on passing from F to E_z is negligible. Indeed |F minus E_z| <<_m H/z+sqrt(X) by raw square and gcd estimates (base note), with at most 34 distinct signed marks per row. Since MV>>_m H/L^3, this is o(MV). We conclude the lower liminf in (2) for E_z, and trivially for F. On subtracting (4) from this lower bound, the gap is at least .0263685742 in the limit. Choosing .02 leaves strict asymptotic slack and proves (1).

### 5. Consequence for the compressed expansion

On E_z the score is nonnegative, so
    sum_{omega(ab)>=2} lambda_q(a)lambda_r(b) A_{a,b}
       = S_E-T_single >= -T_single >= .02 MV.
The high-product contribution is indispensable: even if coefficients are individually X^o(1), discarding them with an o(MV) error is mathematically impossible. With the power-saving transfer from the base note one obtains the exact reformulation
    G = (multi-prime sector) - (-T_single) + O_m(MV X^(-3/8)).
The required lower bound is a **strict excess over the negative singleton budget**, not merely a positive high-product sum. If the multi-prime sector only balances that budget, no Goldbach representation follows. Conversely this reformulation permits any quantitative positive surplus dominating the transfer remainder.

## First unsupported estimate / gaps

No bound is established on the signed surplus of the multi-prime sector over -T_single. In particular (1) does not bound the contribution of the subband ab>X^.499, and the positive required mass may be in parts of the range still accessible to weighted BV on the unsifted labels. Full E_z membership itself needs a joint roughness sieve. A new estimate controlling the multi-prime signed surplus at one fixed N is required; a generic estimate of absolute coefficients or an average over N is insufficient. The asymptotic statement has no effective X_0. It is not a proof of Goldbach, Lemma Ω, or the Williamson strip.

## Quantitative gain (or quantified obstruction)

Explicit universal numerical gap .02 M V in a full eligible-family signed block, uniformly for every sufficiently large admissible N. No unverified numerical values of DHR functions or inaccessible prime-pair moments are inserted. This is sharper information about the specific root-mesh expansion than the earlier generic Bonferroni obstruction. It does not provide a lower bound on S_E itself.

## Reproducibility and finite checks

The accompanying script uses exact rationals for all decisive bounds: gamma lower .57720733165; DHR gain >=13.1077989865; K<=5.0994900135<5.2; singleton lower 1.2370223273; population upper 1.2106537530266; gap .0263685742734. In a finite exact diagnostic (X=N, even N from 20,000 to 300,000, m=3,7, H=floor(N/log^3 N)), 4,721 squarefree rough rows all obeyed T_rho row=1-B_rho, with h histogram 0:2504, 1:2217. The finite aggregated truncated total is POSITIVE (2504), consistent with the asymptotic claim requiring unknown large X_0. The narrow exponent band is very sparse at these sizes. Optional fixed-seed diagnostic samples of 12,000 prime labels for each X=N=10^k+4 (m=3) give rough row counts and small-prime incidences: k=12 (1989,1833), 15 (1301,1404), 18 (1031,1224), 21 (813,937), 27 (570,720), 33 (325,406). The latter three use probable-prime testing beyond 64-bit, are samples on F not exhaustive E_z counts, and prove nothing about the asymptotic threshold. No Lean executable was available.

## Next action

Try to localize the positive indispensable multi-prime mass by the number of forced primes and by CRT product exponent, with the surplus (rather than absolute total) as the target. Do not rerun a paid API workflow. Main/issue #1 and Claude #98 were checked; no changed mathematical input since the base note. PR #138 head fe114862 unchanged. Latest scheduled API run visible remains 52065671641, completed successfully; no new consumption evidence in this cycle. No main modifications or paid API calls.
