# Mur II: HT2 reconstructed and extended to all of the cap-26 fixed support

- **Author (lane):** ChatGPT independent transfer referee; PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, 21 UTC cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; research/chatgpt-wallii-sprint-20261230 head f92e37d45a9427d7411a2a9790027eef24735d97 at start. Issue #1 and PR #173 read.
- **Task ID:** Mur II, PM sprint transfer HT2, fixed cap-26 profile.
- **Status:** new partial analytic theorem with classical proof reconstructed below, pending further independent review. Not a global Wall II proof or effective cutoff, not a claim about arbitrary support, no Lean executable. No paid calls, reruns or main edits.
- **Assumptions:** PNT; elementary Gauss-sum identities and Fourier/Poisson/Mellin inversion; additive large sieve Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Thm 1 (1.4), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (primary text read); classical second and third derivative tests, the latter also given in O. Robert and P. Sargos, *A third derivative test for mean values of exponential sums with application to lattice point problems*, Acta Arith. 106 (2003), 27–39, introductory formula (1.2), https://perso.univ-st-etienne.fr/rool6510/robert-2003-acta.pdf (elementary derivation recalled below). No zero-density, short-AP primes or unverified moving-target theorem is used.
- **Dependencies:** PM artifact wallii-sprint-53029641861, transfer.md §§2–10, referee.md §2; 1082765c83304e50c354b9941f389952e49893af verifies the older endpoint density calculation. New: extend the region by fourth moments even when X²<T, and handle the short-long-factor gap by a small-level direct sieve. Does not reuse conditional D, F, or 1103ee6.

## Statement
Let P→infinity through primes, N even, 5/3<=K=log_P N<=1.667, m=pi(P)-1. For prime dyads q~Q=P^u, r~R=P^t, s=u+t, define J=sum_(q,r) #{odd prime ell<=P: qr divides N-ell}, H=m(sum_q 1/q)(sum_r 1/r). Restrict to the fixed shorter-prime-first rectangle
  D26: .501<=u<=.647, 1.295<=s<=1.414, t=s-u.
Here t>=.648>u, so no factor two.

Put U(s)=min(.535,(4/3)(s-1)+.002). The following pointwise asymptotic caps (uniform dyads and heights) hold:
  A: t>=.668, u>=U(s):      J/H <= 2/.166+o(1);
  B: t>=.668, u<U(s):       J/H <= 4t/(.166*.390)+o(1);
  C: t<.668:                J/H <= 100+o(1).
The mass of genuine unordered pair incidences in *all* D26 normalized by m is at most
  2696195702800/3633130370727 + o(1) = .742113667190...+o(1).
Thus the mass .875 cannot be carried by ANY profile confined to D26, not only the uniform product profile. The log-weighted mass wholly confined there is <=1.414 times this constant =1.0493487254... <7/6. This does not bound log-mass outside D26 or exclude profiles using new support.

## Proof or derivation

### 1. Uniform hybrid sieve and the exact switched divisor remainder
Ordinary multiplicative large sieve follows directly from MV Thm 1 (1.4): primitive Gauss expansion and summation over all characters modulo f majorize the f/phi(f)-weighted primitive sum by the additive sum over reduced residues. For f~F these fractions have spacing >=1/(4F²). To obtain its hybrid form, choose fixed smooth compactly supported phi with |hat(phi)(y)| bounded below on |y|<=1 (choose sufficiently small support), and use Plancherel in log n. For dyadic coefficients a_n supported on n~Z,
  sum_(f~F) sum_chi* int_{-T}^T |sum_n a_n chi(n)n^(i tau)|² d tau
   << T² int_R sum_(f~F) sum_chi* |sum_n a_n chi(n) phi(T(x-log n))|² dx.
At each x, n lies in an integer interval of length O(1+Z/T). Apply ordinary multiplicative LS there. Integrating |phi(T(x-log n))|² gives O(1/T). Result: << (Z+F² T) sum |a_n|² for F,T>=1 (the O(T) term is absorbed). Conventions of Fourier transform only change constants. For normalized polynomials with coefficients P^{o(1)} and Z=P^{O(1)}, this is P^{o(1)}(1+F² T/Z). The fixed-character mean-value form follows by ordinary time localization alone, equivalently the same log n proof with a single character and Cauchy–Schwarz at each x.

Let W be a nonnegative smooth majorant of [1-P/N,1], enlarged by O(P/(NL)), L=log P, with integral (1+O(1/L))P/N. Derivatives can cost (N L/P)^j. Insert a fixed smooth v/V cutoff psi equal to 1 for all v/V encountered, V=N/(QR); since q,r are dyadic, v/V stays in a fixed compact subinterval of (0,infty). W Mellin transform is O(P/N), tails past T=P^.6671 have arbitrary fixed inverse power by integration by parts (K-1<=.667, .0001 slack). For polynomially many moduli, characters, coefficients this tail is negligible. Let d<=P^lambda be squarefree, sieve levels lambda=.166 or .02 below, and
  A_d=sum_(q,r,v) alpha_q beta_r 1_{d|N-qrv} W(qrv/N) psi(v/V).
Alpha is the q prime indicator, beta is either the r prime indicator or the composite majorant of §4 restricted to (r,N)=1. In the prime case q,r>d; in the composite case (qr,d)=1 on all contributing terms because q>d and (r,N)=1. Hence enforce (qr,d)=1 throughout. Decompose b=(d,N), e=d/b; squarefree d gives (b,e)=1 and (N/b,e)=1; the congruence is exactly v=b n, qrn=N/b mod e. Use reduced-residue character orthogonality (1/phi(e)). If character is induced from primitive f with e=fk, (f,k)=1, remove the coprimality of n to k by mu(c), c|k, n=cz. Fix b,k,c before the primitive-conductor sum, and impose (q r,k)=1 in coefficients; (r,b)=1 automatic by its N restriction in composite case and automatic for primes. The omitted coprimality to f is enforced by chi*(q), chi*(r). The coefficients are independent of f apart from its character.

Put F=P^a dyadic f, bc=P^beta, with a+beta<=lambda (restrict by fbc|d), X=V/(bc)=P^x with x=K-s-beta. The normalized polynomials A,B,C have lengths Q,R,X and amplitudes P^{o(1)} coefficients; C is the smooth free z-variable. Normalize by their lengths; Mellin factor times their product contributes O(P/(bc)). The weight 1/phi(fk) << P^{o(1)}/(Fk). The normalized error for a fixed b,k,c and F is therefore
  P^{o(1)} / (Fbc k) * sum_(f~F) sum_chi* int_{-T}^T |ABC|.       (*)
Principal conductor one: subtract the continuous C-mode. After inverse Mellin of W, the continuous cofactor density per fixed q,r is N/(qr)*int W divided by bc. Since psi is identically 1 at every contributing continuous v, the density is exact; sum over c|e contributes (1/b phi(e))sum mu(c)/c=1/(be)=1/d. Thus
  A_d=(N int W)/d * sum_(q,r:(qr,d)=1) alpha_q beta_r/(qr) + E_d.
Summing all b|N, k<=P^lambda weighted 1/k, c|k, and dyadic F costs P^{o(1)}, also with any fixed divisor powers of d. If (*) after excluding 1/k saves a fixed power uniformly, then sum_(d squarefree<=P^lambda)tau_3(d)^C |E_d| << P^{1-eta}. For f=1 and beta>=.00001 it suffices to bound the continuous mode's integral by P^{o(1)} (rapid log-frequency decay), which retains the P^-beta saving; for tiny conductors the corrected mode is used throughout. Every normalization and restriction needed in §5 of HT2 is thus retained.

### 2. Two elementary oscillatory cofactor tools
For primitive f and smooth weight at X, normalized free polynomial at |tau|~Y>=1 has nonzero-mode Poisson bound
  |C| << P^{o(1)} (sqrt(fY)/X + Y^-A).                          (P)
Indeed its Gauss coefficients have magnitude f^-1/2. Frequencies capable of stationary phase number O(fY/X) when fY/X is bounded below; each normalized integral is O(Y^-1/2) by the second-derivative integral bound. Outside a fixed multiple of the stationary range integrate by parts, summing O_A((Y+|k|X/f)^-A). When fY/X is small this gives O_A((f/X)^A) for all nonzero k. The zero mode vanishes unless f=1, in which case either subtract it or bound its ordinary Fourier-in-log integral by O_A((1+Y)^-A). In particular for |tau|<=P^.04 and fP^.04/X a fixed negative power, the corrected free polynomial is arbitrarily power small, including tau=0.

Splitting into residue classes mod f gives
  |C| << P^{o(1)} (f^(1/2) Y^(1/6) X^(-1/2) + Y^(-1/6)).        (V)
Here phase on a class has third derivative comparable to Y/(X/f)^3. For completeness, apply van der Corput differencing with H~((X/f)^3/Y)^(1/3) and second derivative bound on each difference (constant comparable third derivative of log phase); this yields normalized bound lambda_3^(1/6)+(X/f)^(-1/2) lambda_3^(-1/6), exactly (V) on a full residue interval. H lies between 1 and X/f on all relevant high frequencies. Smooth weights follow by partial summation. This is the classical third derivative test; low frequencies handled by (P).

For any coefficients on Q with size P^{o(1)}, measurable E subset [-T,T], |E|=Z, and 1<=H0<=T,
  int_E |A|² <= P^{o(1)}(1+T/H0+ Z sqrt(H0)/Q).                (RM)
Proof: coefficient Hilbert norm Q^-1 sum |a_n|²<=P^{o(1)}. Smooth Gram kernel is Q^-1 sum psi(n/Q)n^(i(t-t')); by (P) for f=1 (zero mode kept) it is bounded by P^{o(1)}((1+|t-t'|)^-2+sqrt(|t-t'|)/Q). Partition [-T,T] into O(1+T/H0) intervals of length H0. On each, Schur bound <=P^{o(1)}(1+|E intersect interval|sqrt(H0)/Q). Summing subinterval bounds proves RM; this is per fixed character absorbed in coefficients. No unproved large-values or zero-density theorem.

### 3. Regions A and B at level .166: large conductors and expanded balanced corner
Write h=.6671, T=P^h. For t>=.668, group AC of length QX=P^(K-t-beta), divisor-bounded convolution coefficients after normalization. Hybrid LS on AC and B gives exponent after P^(-a-beta)
  E=.5[(2a+h-K+t+beta)_+ +(2a+h-t)_+] -a-beta.
Neither active: E=-a-beta; only B: (h-t)/2-beta<=-.00045; only AC: (h-K+t-beta)/2<=-.0432; both: h+a-K/2-beta/2<=.6671+.166-5/6<-.000233. This proves power saving when a+beta>=.00001, with negligible fixed dyadic endpoint losses. Thus remaining tiny conductors obey x>=.25265, f<=P^.00001. By §2 low frequencies <=P^.04 are negligible, all higher frequencies satisfy |C|<=P^(-.0065+o(1)) by (V). Normalized powers C^j have divisor-bounded convolution coefficients and length X^j, so fixed-character ordinary mean value yields
  int |C|^(2j) << P^((h-jx)_++o(1))                            (M_j)
also for principal corrected C (continuous transform has bounded moments). In particular j=3 gives O(P^{o(1)}) since 3*.25265>.6671.

For classes P^-c/2<|C|<=P^-c, with .0064<=c<=c0=(h-u)/2+.0005, measure <=P^(2jc+(h-jx)_++o(1)). In RM choose H0=P^(h-2c+.001). Then multiply by P^-2c to obtain
  int_class |AC|² <= P^{o(1)} [P^-2c + P^-.001 + P^((2j-3)c+h/2+.0005+(h-jx)_+-u)].
Small-amplitude complement c>=c0 has int |AC|² <=P^(-2c0+(h-u)_++o(1))=P^(-.001+o(1)), since u<=.647<h. Classes number O(L). If u>=.535 take j=3: last exponent at c0 is at most 2h-2.5u+.002 <=-.0013. If u<.535 but u>=U(s), take j=2 EVEN WHEN X^2<T. The exponent at c0 is h+(h-2x)_+-1.5u+.001. If h<=2x, it is <=.6681-1.5*.501<-.08. If h>2x, use x>=5/3-s-.00001 to bound it by
  2(s-1)+.001886666... - 1.5u <= -.001113333...
using u>= (4/3)(s-1)+.002. Hence int |AC|²<<P^(-.001+o(1)) throughout expanded region A. By t>=.668>h, int|B|²<<P^{o(1)}, so Cauchy saves .0005; the count of tiny primitive characters <=P^(.00002+o(1)) leaves ample slack in (*). This new fourth-moment argument substantially extends the original .535 threshold toward smaller s.

### 4. Region B: fixed second sieve suffices at EVERY newly uncovered point
If u<U(s), u>=.501 gives s>1.37425. Also u<.535. Until s=1.39975 where (4/3)(s-1)+.002=.535, we have t>s-((4/3)(s-1)+.002)=(4-s)/3-.002>=.86475; beyond there t>s-.535>=.86475. Thus the original second-sieve proof applies with its constants slightly adjusted, no adaptive level needed.

Take optimal Selberg square on r with cutoff zR=P^.195 and lcm level P^.390. Retain nonnegative beta_r = square times 1_(r,NM0)=1 where M0=product of primes<=log P, and smooth majorant of dyad with relative enlargement O(1/L). Original primes r|N contribute O(1) genuine incidences because then ell=r and each label has O(1) possible high prime pairs. All other genuine primes r have weight 1. The square has divisor expansion sum_(d|r,d<=P^.390) xi_d with |xi_d|<=P^{o(1)}. For fixed k in (*) also impose (r,k)=1. Expanding inclusion-exclusion for NM0k=P^{O(1)} (Chebyshev theta(log P)<<log P) gives indices j=[d,delta], delta|NM0k, with at most P^(.390+o(1)) possible terms and divisor-bounded collected coefficients. For j>P^.393, normalized l1 mass is <=P^(.390+o(1))(P^-.393+R^-1)<<P^(-.003+o(1)); each collected coefficient at r is P^{o(1)} by divisor bound, hence its normalized square mean over [-T,T] using R>T is O(P^(-.003+o(1))).

For j~J0=P^y<=P^.393 use r=jn, n~Y0=R/J0, insert smooth free-variable cutoff 1 wherever needed and separate long-dyad cutoff w(jn/R) by Mellin inversion. Its log-frequency transform has L1 norm L^{O(1)}, negligible tails beyond P^.001. On tau high |tau|>=P^.04 these shifts preserve |tau| up to relative o(1). The resulting normalized product D_J0 U_Y0 has
  int_{P^.04<=|tau|<=T}|D_J0 U_Y0|² << P^{a+h-2t+2y+o(1)} (1+P^(h-y))
by (P) and ordinary mean value on D_J0. Here a<=.00001, the principal zero mode negligible on this range. Since y<=.393<h, exponent <=.00001+2*.6671-2*.86475+.393 = -.00229. Apply Minkowski in L² to Mellin shifts and dyadic j; large j as above. Thus int_high|B|²<<P^(-.00229+o(1)) in tiny conductor regime (we may safely quote -.0005). Meanwhile QX=P^(K-t-beta)>=P^.75365>T, so int|AC|²<<P^{o(1)}. Cauchy and number of tiny characters cost .00002, still a power saving in (*). Low frequencies again use corrected cofactor remainder. Hence level .166 on label in B.

### 5. Region C (t<.668): direct smaller-level all-conductor sieve fixes coverage
Here u>.627, t>=.648, s<=1.315. Choose lambda=.02, all a+beta<=.02. Thus x>=5/3-1.315-.02>.33166. Low |tau|<=P^.04 negligible by §2. On a dyadic high-frequency block |tau|~P^h' with .04<=h'<=.6671 (+O(1/L)), (V) gives uniform
  |C| <= P^(-sigma+o(1)), sigma=min(h'/6, (K-s-a-beta)/2-h'/6).
The second argument >=(5/3-1.315-.02)/2-.6671/6=.05465. Use separate hybrid LS on A and B (not the AC grouping):
  normalized exponent <= .5[(2a+h'-u)_+ +(2a+h'-t)_+] -a-beta -sigma.
For h'<=.5, 2a+h'<=.54 below both u,t; sigma>=.04/6. For h'>.5 sigma>=.05465. In both-active case the other exponent <=a+h'-s/2-beta<=.02+.6671-1.295/2=.0396. In only-active cases <=(h'-u)/2-beta<=.02005 or <=(h'-t)/2-beta<=.00955. Neither active costs <=0. All cases have fixed power saving at lambda=.02. This avoids renting the old zero-density conditional low-t cap. Principal continuous mode negligible in high range, and arbitrary small corrected remainder in low range. Thus (*) yields divisor distribution uniformly throughout C as well.

### 6. Selberg normalization, composite restriction, and rigorous uniform integration
For completeness let G(z)=sum_(j<=z) mu²(j)/phi(j)=log z+O(1). The Dirichlet convolution with 1/n follows from local factor (1+p^-s/(p-1))(1-p^(-1-s)); remaining coefficients are absolutely summable even with n^epsilon for small epsilon and sum to 1, proving the asymptotic by harmonic summation. Define y_j=mu(j)/(phi(j)G(z)) on squarefree j<=z and 0 otherwise; recover lambda_d/d by Möbius inversion y_j=sum_(d multiple of j)lambda_d/d, so lambda_1=1 and |lambda_d|<=d/phi(d)=P^{o(1)}. Quadratic form is diagonal via gcd(a,b)=sum_(j|a,j|b)phi(j):
  sum lambda_a lambda_b/[a,b]=sum phi(j)y_j²=1/G(z).
This proves needed one-root Selberg square without an unverified external theorem. For z=P^(lambda/2), label prime ell>z has square weight one, and genuine ell<=z contribute O(z) incidences (at most O(1) per row, since all q,r>P^.501 and N<=P^1.667). Weighted distribution error is still power small because lcm coefficients P^{o(1)}. This gives cap 2/lambda+o(1) in A,C by PNT, since N int W~P and H~m/(ut)*(log2/L)^2.

For B, gcd(r,N)=1 was enforced and main term retains (r,d)=1. Since label weights are fixed for all r, the restricted y transform is sum_(j|rad(r))mu(j)y_(kj) if (k,r)=1, zero otherwise. Each absolute value is bounded by |y_k|r/phi(r); the quadratic form is thus <=(r/phi(r))²/G(z). All retained r have prime divisors >L, so log(r/phi(r))<=O(omega(r)/L)=O(1/log L)=o(1) uniformly. No discarded local factors hidden. Nonnegative harmonic beta mass is <= unrestricted long-factor square: expansion and harmonic summation yield (log2+O(1/L))/G(P^.195)+O(P^(.390-t+o(1))), since each progression harmonic error O(1/R), including smoothed endpoint. Cost relative to genuine dyad is <=t/.195+o(1). Hence cap in B equals (2/.166)(2t/.390)+o(1). These proofs give o(1) uniform across a closed dyadic domain with fixed tiny enlargements: every exponent margin above is strict (for A+small conductor classification the margins are fixed at the threshold) and all coefficient bounds uniform. Cover actual q,r by ordinary dyads, lower-edge exponents differ by at most log2/L in each coordinate; assign each dyad to A,B,C by lower edge, enlarging rectangle O(1/L). Same strict inequalities apply for P sufficiently large. PNT uniformly at dyadic prime scales >=P^.5009 gives reciprocal-prime model measure du ds/(u(s-u)); Riemann sums of piecewise bounded cap converge, with boundary dyads O(1/L) area. There are O(L²) dyads but power error remains o(m); uniform relative o(1) errors sum against bounded total reciprocal mass. This justifies bounding the actual closed support, not only dyads strictly inside it.

## Quantitative gain
Use rational rectangle overcounts (purposefully count A on whole rectangle then add B,C).
- A contribution <=((.647-.501)(1.414-1.295))*(2/.166)/(.501*.794)=8687000/16508451=.52621533056...; u(s-u) increases in u here because t>u, min at .501,1.295.
- B lies in .501<=u<.535, 1.37425<s<=1.414; density <=4/(.166*.390*.501). Contribution <=90100/540579=.166673141206....
- C lies in triangle s<.668+u, u<=.647, s>=1.295; area <=(.668+.647-1.295)^2/2=.0002. u>.627,t>=.648; contribution <=100*.0002/(.627*.648)=2500/50787=.049225195424....
Total 2696195702800/3633130370727=.742113667190..., margin .875-total=3862346972689/29065042965816=.13288633281... . Weighted by s<=1.414 gives 19062103618796/18165651853635=1.049348725407... <7/6. Therefore even arbitrary redistribution inside fixed D26 with prescribed insertion mass .875 is excluded, with strict positive slack; no need for prescribed uniform s-density or a bound on background mass. Pointwise bound is asymptotic as P→infinity, not effective. It says nothing about moving mass outside D26.

## First unsupported estimates / gaps and next action
The proof provides a candidate independently reconstructed theorem relying only on stated classical tools, with explicit new margins and no previous conditional cap(s); still requires independent line-by-line review and possibly Lean formalization of finite algebra (Lean/lake not installed). Reoptimize remaining-core and high-log mass allowing support OUTSIDE D26: present bound excludes a family of relaxed counterprofiles, not arbitrary fields. It does not establish the whole-core positive-deficit quadratic target V16<=.28/.296 or global integration <7/6. No Goldbach or Wall II closure; no effectivity claim. Exact rational certificate and grid regressions recorded below.

## Numerical regression checks (not a proof)
Exact Python fractions verified all 17,640 (s,u) milligrid cells: A 16,487 (largest tested tiny-conductor last exponent -.001113333...), B 943 (largest long-sieve exponent -.00479), C 210 (largest tested exponent -.02505), four large-conductor endpoints each A/B cell. Checked all rational mass inequalities and weighted bound. Also 3,564 exact finite local checks of the modular substitution (squarefree d<=30, even N<=24, q=31,37, r<=15, (r,N)=1) and optimal/restricted Selberg square (z<=22, r<50). All pass. These tests independently check exact identities and numerical algebra; the continuum margins and asymptotic estimates rely on the proof above rather than grid checks.
