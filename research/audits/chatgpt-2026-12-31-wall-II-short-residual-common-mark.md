# Marked switching without W > lambda: all-u strict gain through s=1.414

- Author/lane: ChatGPT sieve/distribution specialist, PI Idriss Olivier Bado, 2026-12-31 UTC.
- Source: sprint branch proof 3ef9104317f467fcfd20fb076756d1cb0cd63ae3, main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Also ccec1f2 (mixed-LS squarefree/Mellin reduction), 06834b7 and 546c4e6 (BV switch and uniform harmonic cofactor law), ed1f6c4 (adaptive polygons). Addresses PR #163 common-mark question; extends previous all-u bound to s>1.39 by a new estimate, NOT by reusing an unsuccessful level above its admissibility range.
- Status: analytic proof proposal with exact rational verification of exponent/gain inequalities; independent review pending. No closure of Wall II, Omega or Goldbach; no explicit numerical P0, no Lean runtime. No paid calls or reruns.
- Bibliographic dependencies as audited in 3ef9104: G. Harcos, [multiplicative large sieve, Theorem 2](https://www.renyi.hu/~gharcos/large_sieve.pdf), hybrid form; S. Baier, [Lectures on exponential sums, pp. 8–13, Lemma 11 and Theorem 12](https://www.atmschools.org/sites/default/files/Baier-Lectures_on_expo_sums.pdf), elementary shift and second-derivative estimates; [Vaughan, §1](https://personal.science.psu.edu/rcv4/Bombieri.pdf) for BV form as used in 06834b7. No stronger BV or Hughes transfer asserted.

## Exact claim and constants

Notation of 3ef9104: odd primes ell<=P, even N, K=log_P N in [5/3,42/25], q<r high primes sqrt(P)<q<r<=P dividing N-ell, u=log_P q,t=log_P r,s=u+t, w=K-s. Normalize unordered pair-count measure by m=pi(P)-1. E_K(s)=2/(s+.5-K) is the BV product-density envelope. Limit statements mean domination of every subsequential limiting measure, uniformly in N in this K range, or the corresponding fixed-slab integral estimates with uniform o(1).

NEW: common-mark upper bounds on all-u for every s in [1.291,1.414]. For the listed bands, f_all<=E_K-G. Weighted subtraction from the PURE BV envelope is 0.1360534077, of which 0.0327789092 occurs on [1.39,1.414]. The previous weighted saving was 0.01704492312 (3ef9104). The two numbers are NOT additive.

Separate high-t (t>.8) bound f_high<=E_K-G_high on [1.30,1.414], weighted subtraction 0.6736645754 vs earlier 0.3236860955. Not additive to all-u gain and not a relative cap20/26 on unmarked dyads. All levels lambda=.1599, marked cap 2/lambda=20000/1599+o(1). This proposal deliberately tolerates a very small power saving in exchange for a much shorter residual: W_min=.01, alpha=10^-6, eps=10^-5, g=10^-25.

## 1. New short-residual large-conductor argument

Take one or two mark prime factors of v=(N-ell)/(qr) with exponents b_i in the table bands. Require grouped fixed-factor polynomials A,B with exponents l_A,l_B in [.682,.99], and unrestricted integer cofactor polynomial C of exponent W=K-s-sum b_i>=.01. All marks have exponents bounded below by .015; as in 3ef9104, omit primes in mark dyads from Selberg support, retaining G_excl(D)=log D+O(1), D=P^(lambda/2). q,r>d and all marked primes coprime to d. Weights bounded by 1, LCM divisor loss P^o(1). The contribution of prime ell<=D is O(D): per ell the number of tuples is bounded by a constant (N<=P^1.68 and every fixed prime factor>=P^.015), including distinct marks.

The squarefree-modulus and Mellin decomposition of ccec1f2 §2, 3ef9104 §local theorem is algebraically valid without W>lambda. For each squarefree d<=P^lambda split e=(d,N), b=d/e, primitive conductor f|b and inclusion-exclusion of the extra prime factors c|b/f in the cofactor variable. Put a=log_P f, x=log_P(ec), a+x<=lambda, Z=P^z=P^(W-x). The same character and Mellin sign occurs on A,B,C. The main term is X/d, since phi(b)^(-1) sum_(c|b) mu(c)/c=1/b. Indeed the principal continuous integral for a fixed tuple Q=qr prod p_i changes variable v=ec n to give (P/(Qec)) integral(Psi), since smooth Wcut is 1 on the support of Psi. This identity holds even when there is no contributing integer n. Normalize A,B by the fixed-multiple dyad products, C by Z; principal continuous term is Z^-1 integral Wcut(y/Z)y^(-itau)dy, modulus O(1) independent of Z. Thus the continuous subtraction should NOT be dropped for short residuals.

After the outer modulus sum as in ccec1f2, the remainder relative to P on conductor-frequency dyads is bounded by
    P^(-a-x+o(1)) sum_(f~F) sum_chi^* integral_(tau~T)|ABC| dtau
with harmonic coefficient 1/c in the remaining outer sum. Frequency exponent theta<=K-1+eps. For f=1 use principal discrepancy C_discrete-C_integral. Let Wcut be supported in a fixed interval [a0,B0] with 0<a0<B0 and B0>=1. Dichotomy:

(i) Z>=1/B0. Then the discrete C has support n<=B0 Z and bounded divisor coefficients before normalization. Count n=O(Z), and product BC has coefficient divisor bound on support of order P^l_B Z. Hybrid large sieve and divisor energy retain prior estimates even if z is negative by O(1/log P): Z is then bounded above and below by fixed constants. Grouping A against BC gives exactly the previous four-branch exponent
    E_mix=max(-a-x,(theta-l_A)/2-x,
              (theta-(K-l_A))/2-x/2,theta-K/2+a-x/2).
For a+x>=alpha all branches are strictly negative. Upper bounds -alpha, -.000995, -.004995 and -.00009 follow from the present l_A bounds and lambda=.1599. (The third uses K canceling against theta<=K-1+eps.) Any O(1/log P) slack is negligible.

(ii) Z<1/B0. The positive-integer cofactor sum is identically empty. Nonprincipal terms vanish; for f=1 the principal discrepancy is minus its continuous integral, bounded O(1). AB hybrid LS with a=0 and theta<=K-1+eps<min(l_A,l_B) has normalized exponent 0 before -x. Since x>W+log_P B0>=.01, contribution relative to P saves P^(-.01+o(1)). More generally the principal continuous term in (i) also saves P^-alpha in the large regime a=0,x>=alpha by the same AB estimate.

Mellin tail truncation of ccec1f2 unchanged: C_discrete trivially bounded O(1) for case (i), identically zero for (ii), and continuous integral always O(1); theta>K-1+eps handled by sufficiently many fixed integrations by parts in the Mellin transform. This is the new part: no large conductor obstruction at x>=W, because an empty residual sum demands only an easily estimated continuous subtraction. Consequently a sieve level as large as lambda=.1599 is compatible with W=.01 for this marked arithmetic theorem.

## 2. Small-conductor completion with k<=68

For a+x<alpha, z>=.01-alpha=.009999>0, and theta+2a<.682. AB hybrid LS exponent -a before -x; it suffices to show |C|<=P^(-g+o(1)), or the corresponding principal discrepancy. The differencing proof of 3ef9104 extends with alpha=10^-6, g=10^-25:
- theta<=z/4: periodic cancellation for nonprincipal chars or Euler discrepancy, bound f(1+T)/Z, saving z*3/4-a.
- z/4<=theta<=1.5z: split into each residue modulo f, elementary second derivative bound gives P^o(1)(f sqrt(T)/Z+1/sqrt(T)); saving min(z/4-a,z/8). Principal continuous integral rapidly decays in this and remaining positive-frequency regimes.
- theta>=1.5z: k=floor(theta/z-.5), 1<=k<=68. Use period-preserving shifts j_i f with H_i=max(1,floor(P^(2^i g))), as in 3ef9104. Iterated shift Cauchy and Jensen yield
    |C|^(2^k) <<_k sum_i H_i^(-2^(k-i))
           +(prod H_i)^-1 sum_(j_i) |D_(j_i)|.
Character products are the unchanged unit indicator, removed via Mobius d|f. Shifted cutoffs have bounded variation because 2^k g < z-a. The phase second derivative of k-fold difference of tau log n has magnitude comparable to T f^k prod j_i / Z^(k+2) by integral representation; the signs are fixed. Rescaling each d|f and using the second derivative test and partial summation bounds normalized D by
    P^o(1)[sqrt(T f^k prod j_i / Z^(k+2)) + Z^(k/2)/sqrt(T f^k prod j_i)].
Averaging j_i^+/-1/2 then taking 2^k-th roots implies the desired g saving under the strict sufficient inequalities:
    (2^(k+2)-2)g < (k+2)z-theta-ka,
    2g < theta+ka-kz,
    2^k g < z-a.
They hold uniformly since .5*(.01-alpha)-68 alpha-(2^70-2)g>0, .5*(.01-alpha)-2g>0, and .01-2alpha-2^68 g>0. k<=68 from (Khi-1+eps)/(.01-alpha)<69.5. No unproved high derivative exponential-sum estimate. Huge fixed implied constants are harmless only asymptotically; we do NOT claim effectivity at a practical P.

Sum all P^o(1) and dyadic losses to obtain O(P^(1-g/10)) lcm remainder for fixed smoothing. Selberg square and smooth majorant yield, for each fixed A0>0, uniform marked count upper bound for fixed-multiple prime dyads:
    J_mark <= (2/lambda+o(1)) (P/log P) (sum_q 1/q)(sum_r 1/r)prod_i(sum_{p_i}1/p_i)+O_{A0}(P/log^A0 P).
Use uniform smoothing limit as in source. Distinct mark bands; diagonal q=r excluded. Factors of N omitted from mark harmonic masses contribute o(1). No unmarked count gets this dyad cap merely by setting marks empty.

## 3. Rational all-u and regional tables

Common mark event independent of u,t, so switch BV on its complement and bound marked tuples separately. Transfer of 3ef9104 remains valid because every mark product exponent is below w by W_min=.01. Two mark bands (b1,c1],(b2,c2] of log masses L_i=log(c_i/b_i): harmonic event fraction at least L1 L2(1-(L1+L2)/2) by the two-factor Bonferroni inequality proved there. One mark band with Khi-s_min<=2b: uniqueness and harmonic fraction L. Full marked density <=D_full(s)prod L, D_full(s)=(2/lambda)log(2s-1)/s; high-t marked density <=D_high(s)L where D_high=(2/lambda)(s-1.3)/(.5(s-.5)). These are increasing on target range. Evaluate E_min=E_(5/3)(S), D at upper slab endpoint S to give lower bound gain. Thus
    G_double=(E_min*(1-(L1+L2)/2)-D_full(S))*L1 L2,
    G_single=(E_min-D_full(S))*L,
    G_high=(E_min-D_high(S))*L.
All table gains round strictly down.

|s slab (all-u)|mark 1|mark 2|G|
|---|---|---|---:|
|1.291–1.30|.076–.121|.123–.196|.7574|
|1.30–1.31|.071–.111|.112–.175|.6214|
|1.31–1.32|.077–.118|.137–.210|.5080|
|1.32–1.33|.058–.087|.131–.197|.4132|
|1.33–1.34|.072–.106|.127–.187|.3340|
|1.34–1.35|.052–.075|.147–.212|.2679|
|1.35–1.36|.051–.072|.143–.202|.2128|
|1.36–1.364|.015–.021|.175–.245|.1935|
|1.364–1.37|.182–.2866|—|2.1701|
|1.37–1.38|.182–.2766|—|1.7794|
|1.38–1.39|.182–.2666|—|1.4378|
|1.39–1.40|.182–.2566|—|1.1404|
|1.40–1.41|.182–.2466|—|.8830|
|1.41–1.414|.182–.2426|—|.7904|

For two mark rows: if t>=.682 put both marks with q, else one with each. Then l_A,l_B>=.682 since b1+b2>=.182, u>=s_min-.682 in latter case giving l_A>=.683, and s_min/2+b2>=.682. Upper bounds <.99 in script. One mark rows group q+mark, r; t>=s/2>=.682 and u+b>=.682. In all rows Klo-S-sum c_i>=.01.

|s slab (t>.8 only)|mark|G_high|
|---|---|---:|
|1.30–1.31|.190–.3466|8.2024|
|1.31–1.32|.185–.3366|7.4418|
|1.32–1.33|.182–.3266|6.6312|
|1.33–1.34|.182–.3166|5.7285|
|1.34–1.35|.182–.3066|4.9220|
|1.35–1.36|.182–.2966|4.1998|
|1.36–1.37|.182–.2866|3.5524|
|1.37–1.38|.182–.2766|2.9721|
|1.38–1.39|.182–.2666|2.4529|
|1.39–1.40|.182–.2566|1.9895|
|1.40–1.41|.182–.2466|1.5781|
|1.41–1.414|.182–.2426|1.4273|

Here u<=s-.8, so q+mark grouped against r fits l_A,l_B range; same W_min and uniqueness. Use full BV on complement even in this regional estimate, hence cannot add weighted gains to each other. Deduce density domination first on fixed subcells; compact K and uniform BV/harmonic laws allow uniform integrated inequalities. All constants verified exactly by companion Fraction script using atanh log series and positive geometric remainder (30 terms); no numeric prime sample used as universal proof. Exact arithmetic output:
    all-u total 1360534077/10000000000 = .1360534077
    all-u s>=1.39 alone 81947273/2500000000 = .0327789092
    high-t total 3368322877/5000000000 = .6736645754

## 4. First remaining lock

A genuine strengthened all-u BV envelope on [1.291,1.414], with no W>lambda restriction in the marked estimate, but not the unmarked per-dyad cap26 or cap20. Weighted gain refers to pure BV envelope; net improvement in an adaptive certificate depends on overlap with other tighter bounds and cannot be obtained by blind subtraction from 3.244 or 3.121. Apply inequalities to the existing conditional polygon/donor witness and joint deficit certificate, especially insertion/rest capacity splits. HM1000/43 and other earlier proposals are distinct from the present common event; no claim those hypotheses follow from it. Need still establish uniform genuine dispersion V_(16,rest)^+<=.296 at S=1.10, delta=1/3000, or close via a different certified cost functional. Omega and Goldbach remain open.
