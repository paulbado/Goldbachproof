# Mur II — independent HT2 referee; stronger direct cap and exact partition integration

- **Author (lane):** ChatGPT independent analytic referee; PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, 22 cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; initial sprint head e4f868e51999e15965ff50ebe29dc9e3b71d59c6. Issue #1 latest comment 8264629442 (20:24 UTC) and source note bf1c9eab00259bbd4f4155a00183e42b29232042 read, as well as the PM transfer/referee artifact 53029641861. PR #173 audit precedes this HT2 note; do not count it as an audit of the latter.
- **Task ID:** Wall II pointwise HT2, fixed cap-26 whole support and adjacent balanced band.
- **Status:** independently reconstructed/audited partial analytic estimate (classical inputs below); new stronger direct low-t cap and rigorous rational continuum upper sums. Not global Wall II, not goldbach, not explicit cutoff. Source HT2 proof checked mathematically, no reliance on consensus, conditional D/F or the unverified 1103ee6 density input.
- **Assumptions:** PNT, elementary Fourier/Poisson/Mellin and character Gauss identities, Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Theorem 1 (1.4), p.119: https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; Graham–Kolesnik, *Van der Corput's Method of Exponential Sums*, Thm 2.2 p.8 and Lemma 2.5 pp.10–11, primary book excerpt https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf (independently opened; both precise forms checked). Robert–Sargos p.27 (1.2), https://www.impan.pl/shop/en/publication/transaction/download/product/81992, is NOT itself the exact third derivative bound quoted in HT2; below derive the precise bound needed directly from Graham–Kolesnik. Elementary Selberg square is rederived; no external sieve optimum theorem used.
- **Dependencies:** bf1c9eab §§1–6, 1082765c original cap26 threshold. No paid calls/reruns/main edits. No Lean executable found.

## Statement

Retain notation of the source. Uniformly for even N, K=log_P(N) in [5/3,1.667], m=pi(P)-1, q~P^u,r~P^t distinct primes, s=u+t, H=m times the two dyadic reciprocal-prime sums, J the corresponding prime-label pair occurrences. The following new direct bound holds on the wider balanced band

    D* : .574 <= u,t <= .740, 1.186 <= s <= 1.407:

    J/H <= 2/.0366 + o(1) = 10000/183 + o(1).

This includes all of source region C (D26 intersect t<.668), where the source used 100+o(1), and adjacent points outside D26. It is not necessarily better than the source cap A where that cap applies. All exponent margins are uniform.

On D26: .501<=u<=.647, 1.295<=s<=1.414, t=s-u, let A=(t>=.668, u>=U(s)), B=(t>=.668,u<U(s)), C=(t<.668), where U(s)=min(.535, 4/3(s-1)+.002). Use the source caps on A and B, and the new direct cap on C. Then

    genuine D26 pair mass / m <= .576650555162 + o(1)
    genuine D26 log-weighted pair mass / m <= .783444185419 + o(1).

Both follow from exact rational bounds on the continuum integrals (not from sampling). In particular the prescribed .875m insertion in the cap26 profile family cannot be carried inside D26; at least .298349444838m-o(m) of **that stipulated insertion** must leave D26 if it is to survive. Likewise a profile with weighted mass >=7/6 has at least .383222481247... of weighted mass per m outside D26. These are constraints on deformations, not uniform exclusions of such deformations.

## Proof or derivation

### 1. Audit of divisor remainders and normalization

Write d squarefree, b=(d,N), e=d/b. If q and r are prime and both exceed d, they are units mod d. If r is the composite square majorant, restrict (r,N)=1; for any term satisfying d | N-qrv, a prime dividing both r and d would divide N, impossible. Thus enforcing (qr,d)=1 is correct for all actual terms and must remain in the main term. Squarefreeness gives (b,e)=1 and (N/b,e)=1. Then v=bn and qrn=N/b mod e (also n unit mod e).

For each character mod e take its unique primitive inducer chi mod f, e=fk. The character forces unit mod f. Since (f,k)=1, removing the remaining unit condition on n mod k via sum_{c|k} mu(c) and substituting n=cz is exact. The weight chi(c)*conjugate(chi(N/b)) has absolute value one. For fixed b,k,c impose (qr,k)=1 by the coefficients; (qr,f)=1 by the character; (qr,b)=1 as above. Neither q/r coefficient depends on f except via its character. For fixed primitive f and c, normalize free polynomial by X=V/(bc), q/r by Q,R. Then QRX=N/(bc). The Mellin transform of W on the imaginary line has sup O(P/N), hence the prefactor is O(P/(bc))*1/phi(fk). At f~F, 1/phi(fk) <= P^{o(1)}/(Fk). This yields exactly (*) in bf1c9eab, after dividing by P. Summing b|N, k<=P^lambda with 1/k, c|k, and dyadic F costs P^{o(1)}, even with any fixed divisor weights. No extra factor F is lost; the count of primitive characters is inside the hybrid norm, not absorbed into 1/F.

For f=1, subtract the free-variable integral before applying any low-frequency decay. Integrating this continuous term against Mellin inversion for each q,r gives N/(bc qr) int W(y)dy since psi is identically one on the relevant continuous v/V range. Summation c|e gives the exact main factor (1/b phi(e))*sum mu(c)/c=1/(be)=1/d. The restrictions (qr,d)=1 survive. Absolute errors use the corrected free polynomial for f=1; where f=1 and beta=log_P(bc)>=.00001, the subtracted integral's absolute Mellin contribution is O(P^{o(1)}) in normalized polynomial units because its transform is rapidly decaying in |tau|, so its normalized prefactor P^-beta saves a fixed power. This fills explicitly the potential principal-conductor loophole. W enlarged by O(P/(NL)) has int W=(1+O(1/L))P/N; h=.6671 exceeds K-1 by >=.0001, so fixed arbitrarily high derivatives yield arbitrary polynomial tail saving, even after summing divisor weights and all dyads. No almost-all quantifier is introduced.

### 2. Audit the two cofactor tools and the citation correction

Let F=P^a denote the primitive conductor range, X=P^x the free variable. The normalized smooth polynomial C uses a fixed smooth compactly supported cutoff on n/X, support bounded away from 0. Via Poisson with primitive Gauss coefficients of modulus f^-1/2, stationary frequencies have |j|~ fY/X, Y=|tau|. When fY/X is >= a fixed constant, their count is O(fY/X), each normalized integral O(Y^-1/2) by the second-derivative integral bound (proved by splitting at the stationary point and integrating by parts outside distance Y^-1/2). Their sum is O(sqrt(fY)/X). Nonstationary tails decay, for any fixed A, as O_A((Y+|j|X/f)^-A), by repeated integration by parts outside a fixed stationary range. If fY/X is a fixed negative power of P, the nonzero modes are all power-negligible (take fixed A large). For f>1 there is no zero mode; for f=1 it is the continuous integral just subtracted in Section 1. Thus (P) and its low-frequency corrected form hold.

**Citation correction.** Robert–Sargos (1.2) is a different, weaker statement for generic third derivatives, so it should not stand as a verbatim source for (V). Here (V) follows directly from the precise Weyl–van der Corput inequality (Graham–Kolesnik Lemma 2.5, conditioned difference length H<=M) and the second derivative estimate (Thm 2.2: O(M lambda2^1/2+lambda2^-1/2) when |g''| comparable to lambda2). Split into residue classes mod f. Each class has length M~X/f; phase (tau/2pi)log(a+fn) has third derivative comparable to Y/M^3 and constant sign. On a difference j<=H, second derivative is comparable to jY/M^3. Dividing the Weyl inequality by M^2 yields

    |S/M|^2 << 1/H + sqrt(HY/M^3) + sqrt(M/(HY)).

Subintervals of length <=M satisfy the same bound with the full M as length parameter (or use weighted differencing; the smooth shifted products have bounded total variation), so partial summation causes no new power. Choose H~M/Y^(1/3) between 1 and M when 1<=Y<=M^3; the floor is harmless since every region used has a strict power margin for Y<M^3. Taking square roots gives Y^(1/6)M^-1/2+Y^-1/6, which on averaging the f classes gives exactly (V). In A tiny conductors X/f>=P^.25265-o(1) (using a+beta<=.00001), in B low frequencies handled by (P), and in C new band below X/f>=P^.22306666..., so this use of (V) respects H's range. All fixed-character phase signs are harmless. No need to assume a general third derivative result beyond the checked book statements.

The hybrid large sieve (MV Thm 1 plus primitive Gauss identity and Plancherel time-localization) yields (Z+F^2T) sum |coeff|^2. For variable t cutoff H0 the G(t-t') Gram kernel bound (P) at f=1 and the smooth cutoff >=1 on the dyad gives O((1+|t-t'|)^-2+sqrt(|t-t'|)/Q) on high differences; constant small differences are covered by the first term. On each interval of length H0 Schur yields O(1+Z_E sqrt(H0)/Q), where Z_E is local set measure. Sum over <=O(1+T/H0) intervals gives (RM), with normalized coefficient energy <=P^{o(1)}. This is a legitimate restricted mean-value inequality for each character; no distribution of primes or exceptional N assumed. Powers C^j have normalized divisor-bounded coefficient polynomials of length O(X^j) for fixed j; ordinary time mean-square yields P^{o(1)}(1+T/X^j). In the principal corrected case the extra rapidly decaying continuous integral has bounded moments; applying |x-y|^{2j}<=2^{2j-1}(|x|^{2j}+|y|^{2j}) justifies moments for the corrected polynomial.

### 3. Audit A and B margins

Both-active grouped exponent in source §3 is h+a-K/2-beta/2<=.6671+.166-5/6=-.0002333...; only-active terms <=-.00045 or -.0432, as stated. Neither active gives -a-beta. With a+beta>=.00001 uniform fixed saving follows. In tiny-conductor range, (V) saves at least .0065 over |tau|>=P^.04, using x-a>=5/3-1.414-.00001. At each dyadic magnitude class interpret the notation P^-c/2 in source as (P^-c)/2, not P^(-c/2). Modest O(1/log P) endpoint changes preserve margins. Let h=.6671, c0=(h-u)/2+.0005. For .0064<=c<=c0, H0=P^(h-2c+.001) is between 1 and T. Chebyshev for the 2j-th moment and (RM) give the exponent (2j-3)c+h/2+.0005+(h-jx)_+-u. For j=3, x>=.252656..., and u>=.535, at c0 the exponent <=2h-2.5u+.002<=-.0013. For j=2 at c0, as in source, exponent <= h+(h-2x)_+-1.5u+.001. If h<=2x it is negative already at u=.501; else using u>=4/3(s-1)+.002 gives <=-.0011133.... Lower-amplitude complement exponent -.001. Taking square roots loses half the saving, still exceeds count P^(.00002+o(1)) of tiny primitive characters. All constants strict.

In B: constraints imply t>=.86475 (strict away from the common boundary). Expand the Selberg square on r with lcm support <=P^.390, enforce (r,NM0 k)=1 by inclusion-exclusion. The number of lcm indices j is <=P^(.390+o(1)), weights per index P^{o(1)} by fixed divisor powers; more precisely each collected coefficient at r is P^{o(1)}. Thus j>P^.393 tail normalized l1 mass <=P^(.390+o(1))*(P^-.393+R^-1), and l2 mean bound with R>T gives squared time norm O(P^(-.003+o(1))). For j~J=P^y<=P^.393, r=jn, use smooth cutoff in n/(R/J) and separate long-dyad cutoff by Mellin convolution. Its L1 transform polylog bound follows from bounded variation and derivatives costing log powers; tail past P^.001 negligible. Then the product of normalized j and free n sums is bounded in squared mean by P^{a+h-2t+2y+o(1)}(1+P^{(h-y)_+}), via (P) and mean-square respectively. Exponent <=.00001+2*.6671-2*.86475+.393=-.00229. Shifts by <=P^.001 change exponent bounds by o(1) and preserve high range; Minkowski sums O(log P) pieces. Low frequencies use corrected cofactor. QX has exponent K-t-beta>=.75365>h. Character count and prefactor retain a power saving. This accounts for both the composite long-factor tail and principal conductor.

### 4. New direct band (replaces §5 with λ=.0366)

Set lambda=.0366, h=.6671, a+beta<=lambda, x=K-s-beta. On D*, x-a>=5/3-1.407-.0366=.223066666..., so 3(x-a)-h>=.0021. This both guarantees the van der Corput H choice and implies (V) saves a positive power for all high frequencies. Below |tau|<=P^.04, fP^.04/X <= P^{lambda+.04+1.407-5/3}=P^(-.183066...) and (P) gives arbitrary power saving of the corrected free variable. For the high block h'=log_P Y in [.04,h], take sigma=min(h'/6,(K-s-a-beta)/2-h'/6). At this range the second argument is at least .00035 and the first at least .00666....

Use separate hybrid LS on A,B (counts primitive characters in the hybrid norm as in the source), and the pointwise bound on C, to bound the normalized exponent in (*) by

    E=.5[(2a+h'-u)_+ + (2a+h'-t)_+] - a - beta
      - min(h'/6, (K-s-a-beta)/2-h'/6).

To bound E, check both subtractions in the min (equivalently the larger of the resulting exponents).
* Neither active: E<=-.00035.
* Both active, subtract h'/6: E<=lambda+5h/6-s/2<=-.000483333....
* Both active, subtract second: E<=1.5a-.5beta+7h/6-K/2<=1.5lambda+7h/6-5/6=-.00015.
* Only A active: without C the exponent is (h'-u)/2-beta. Subtract first term => h/3-u/2<=-.0646333.... Subtract second => 2h/3+(t-K+a-beta)/2 <=2h/3+(.740-5/3+lambda)/2=-.0003. For only B swap u,t.

Thus all moduli and characters yield weighted divisor remainders O(P^{1-eta}) for some fixed eta>0. Taking λ=.0367 exactly would exhaust the both-active margin; we do not claim it. Strict margins tolerate the O(1/L) dyadic endpoint and compact-support enlargements. Region C of D26 is wholly within D*: u>.627, u<=.647, .648<=t<.668, 1.295<=s<1.315. Thus this improves C from 100 to 54.644808743...; D* is a proven independent new frontier, not a heuristic extrapolation of zero-density arguments.

### 5. Audit Selberg normalization and integration

For G(z)=sum_{j<=z}mu²(j)/phi(j), the Euler product of its Dirichlet series divided by zeta(1+s) has local factor

    1 + [1/(p-1)-1/p] p^-s - p^(-1-2s)/(p-1).

Its residual coefficients are absolutely summable with weight n^epsilon for small epsilon>0, and local factor 1 at s=0. Convolving with 1/n and summing gives G(z)=log z+O(1). Let y_j=mu(j)/(phi(j)G(z)) for squarefree j<=z else 0; inverse lambda_d/d=sum_{d|j}mu(j/d)y_j gives lambda_1=1 and |lambda_d|<=d/phi(d). The quadratic form by gcd identity is sum lambda_a lambda_b/[a,b]=sum phi(j)y_j²=1/G(z). Squaring these coefficients detects all prime labels>z=P^(lambda/2) and has lcm<=P^lambda, divisor-bounded coefficients, admissible for weighted remainder above. The O(z) low prime labels omitted contribute O(z) actual pair occurrences: for each row N-ell, all q,r>P^.50, with bounded number of distinct divisors at that scale (N<=P^1.667). Therefore negligible on each full-dyad P/log^3 P scale.

For B composite majorant a single fixed square is used on labels. With (r,d)=1 retained, set y'_l=sum_{l|d,(d,r)=1}lambda_d/d. For (l,r)=1, inclusion-exclusion gives y'_l=sum_{j|rad(r)}mu(j)y_{lj}, else zero. Absolute y'_l<=|y_l|prod_{p|r}(1+1/(p-1))=|y_l|r/phi(r). Hence label quadratic form <=(r/phi(r))²/G(z). Composite r has all factors>L, so (r/phi(r))²=1+o(1) uniformly (number of distinct factors O(L/log L)). The harmless excluded genuine r|N can yield only ell=r, and O(1) such incidences. Under harmonic summation the long-factor square has reciprocal mass <=(log 2+o(1))/G(P^.195)+O(P^(.390-t+o(1))). This follows termwise from sum_{d|r}w(r/R)/r=(1/d)int w(y)dy/y+O(1/R) using smooth w of bounded variation and int w=(interval length weighted) log2+o(1). The square weights are nonnegative so ignoring the composite restriction can only increase this mass. Dividing by genuine prime reciprocal sum ~(log2)/(tL) yields 2t/.390. This checks the exact local factor in B; there is no hidden singular series in the stated upper bound.

Consequently A,C cap 2/lambda and B cap (2/.166)*(2t/.390) all follow, with uniform o(1). To pass to D26, use ordinary disjoint dyads and the PNT uniformly at all prime lengths >=P^.5009; dyadic boundary expansion O(1/log P) in exponent coordinates has vanishing area. Each dyad gives H/m~(log2/L)^2/(ut) uniformly. Summing caps times these Riemann masses yields integral cap(u,s)/(u(s-u)) du ds, and for weighted mass multiply by s. Since u<=.647<t throughout D26, counting unordered pairs once is valid. No multiplicative factor two is missing.

## Quantitative gain — rational polygon proof, not overcounts or sampled estimates

Partition D26 into exactly 146*119=17374 cells [a,b]x[c,d] of mesh 1/1000 in (u,s). Clip each rectangle by s-u<.668 for C, then its complement by u<.535 and s>1+3(u-.002)/4 for B, leaving A. All are rational polygon half-planes; boundaries have area zero. Use the A area = high area minus B area exactly. On the whole rectangle u(s-u) is increasing in u since s-2u>=.001, and increasing in s, so its minimum is a(c-a). B's t cancels from density. Hence upper contributions per cell are area_A*(2/.166)/(a(c-a)), area_B*(4/(.166*.390))/a, area_C*(2/.0366)/(a(c-a)). For log-weight multiply each cell upper contribution by d. Round each contribution UP at denominator 10^12 before adding. This is a rigorous rational upper Riemann construction using full exact areas; no sampled continuum claim.

Original C=100, the more precise integration already improves source .742113... to .598089270826 (weighted .811360413450). With C=2/.0366, independent deterministic Python verifier gives the following integers at denominator 10^12:

|part|exact area|mass upper numerator|weighted upper numerator|
|---|---:|---:|---:|
|A|254/15625|440612455937|595526361987|
|B|459/500000|110208321213|154283813644|
|C|1/5000|25829778012|33634009788|
|total||576650555162|783444185419|

The decimal bounds follow. No need for arbitrary-precision floating-point integration; the separate scipy estimate only served exploratory verification. Lean/lake not present. The 17374 cells and exact polygon clipping/arithmetic can be independently rerun using the companion reproducible script.

## First unsupported estimate / gaps; next action

The independently audited partial theorem and new band have no additional conjectural hypothesis beyond the stated classical analytic inputs; the third-derivative citation and magnitude-class notation corrected above do not remove validity. The result remains asymptotic, not an effective cutoff. It excludes fixed-support cap26 insertions and forces major relocation, but supplies no lower bound on genuine relocation cost. First remaining global task: exclude transferred mass outside D26 with coupling to pre-existing row/global saturation constraints, or prove uniform remaining-core positive-deficit estimate V_{16,rest}^+ <= .28/.296 (all groups). The low-t direct band D* offers a wider unconditional cap for that search; one must not use it where its exponent conditions fail. No proof of Wall II (global budget 7/6 vs 3.244 best proved) or Goldbach. PM artifact lane separation preserved: this note audits and extends the transfer lane, not the analytic signed Type II proposal.
