# Wall II: common-zero kernel caps on complementary outer s bands

- PI Idriss Olivier Bado; 31 Dec 2026 UTC, independent sieve lane.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; research head at start be173f06fef6a2d510e4507f683defebddc373ac. Direct dependencies f07d5e8520236c995c0dc6a7c1b2d8c6ac425291 (common zero kernel) and 54d716e2efe74d867f9c55b4bc4941172a650527 (balanced cap), exact arithmetic reductions a34197046a248dc80f67abe679416f5fb7d208c0 and 9a6a255abb919511f1b4e60bc5d7113f275bc9f7. Read Claude #165; its short-residual issue is handled explicitly below. Main not modified.
- Status: local asymptotic arithmetic caps with extended parameter ranges and explicit rational margins, pending independent audit of this extension and full inherited arithmetic. Neither pointwise cap5 nor the global PD(A)/V target follows; in particular the complementary-band PD(A) countermodel being studied by the coordinator is not ruled out. Neither Wall II nor Goldbach nor Lemma Omega claimed. No paid calls/reruns; no Lean/lake executable available.

## 1. Statements

Same J,H as f07d5e85: J counts primes ell in [3,P] and q,r in full prime dyads [Q,2Q],[R,2R] with qr|N-ell; H=(P/log P)(sum_q 1/q)(sum_r 1/r). Let K=log_P N in [5/3,1.68], u=log_P Q, t=log_P R, s=u+t, w=K-s, u>=.5, u<=t. Then for any fixed A the proposal is uniformly

    J <= (20000/1599+o(1)) H + O_A(P/log^A P)
       if 1.180<=s<=K-.0051, .6801<=t<=.9991;                 (H-outer)

    J <= (4000/119+o(1)) H + O_A(P/log^A P)
       if 1.225<=s<=1.414, t<=.6801.                          (B-outer)

The B-outer portion s>=1.291 already follows from 54d716e2; this note covers the gap to 1.225. High-t changes are substantial at low AND high s, not interpolation from the previous strip. Neither statement is for arbitrary subsets or marked subevents. With fixed positive neighborhoods of the displayed domains (specified below) the same full-dyad limiting density transfer as before yields bounds cap/(ut), in particular on possible weak-limit mass at strip boundaries. No assumption of absolute continuity outside the covered domains.

## 2. Inputs, dictionary, inherited proof

Montgomery–Vaughan III [author volume](https://personal.science.psu.edu/rcv4/Vol3/Vol3.pdf), pp.197–203, zero counting definition (28.3), Thm28.3 eqs (28.11),(28.12), Cor28.4; [author chapter slides](https://personal.science.psu.edu/rcv4/597-5f25/Class597-28.pdf). Use aggregate primitive zero count N2(sigma,F,T) with multiplicity, log loss, exponent h d(h) in F²T for h=1−sigma∈[0,.5]. Available d: 12/5 all h, 3/(1+h) all h (Ingham), max(2.01,3/(2−3h)) when h<=1/3 (Huxley eta=.01). Conductor 1 by corresponding zeta version. This requires no conjectural density hypothesis. Khale arXiv:2210.06457 Thm1.1, (3.3), [primary PDF](https://arxiv.org/pdf/2210.06457), with high heights bounded below by a fixed positive power of P and f<=log^M P gives zero-free width >>_M (log P)^(-2/3)(log log P)^(-1/3); zeta VK separately. No use of claimed new density exponent 7/3 or Hughes reflection. The additional second derivative sum estimate O(L sqrt(delta)+1/sqrt(delta)) on an interval of length L when |phase''| comparable to delta>0 is the classical van der Corput test (already used in a34197046, sec.4). Its application to the original cofactor, rather than to its differenced correlations, is detailed below.

Use squarefree reduction and smooth prime dyad majorants U,V from f07d5e85, with level d<=P^lambda, e=(d,N), b=d/e, primitive f|b, c|b/f, dyadic f~F=P^a, x=log_P(ec), a+x<=lambda. Put Z=P^z, z=K−s−x, T_K=P^(K−1+eps), eps=.00001. For normalized polynomials A,B,C as in the dependency, SAME primitive chi and tau sign, write C'=C except f=1 where C'=C−C_cont. Cofactor C=Z^-1 sum_n W(n/Z)chi(n)n^-i tau. Smooth W has fixed compact support in positive reals, equals 1 when needed in Mellin inversion. The principal subtraction, exact phase and weight from squarefree congruence, divisor-weighted sieve reconstruction, hybrid large sieve, prime-power replacement, explicit formula and common-zero covariance identity are inherited from the two previous notes. The exact outer expression (after division by P) is

    log^C P sum_(e|N) d(e)^J/e sum_c d(c)^J/c²
         sum_F (max_(f~F)d(f)^J)/F sum_(f~F)sum_chi^* integral_|tau|<=T_K |ABC'|.

When fixed power margin holds, divisor weights and dyadic counts cost only P^o(1), with the power exponent of the prefactor −a−x; when only log saving holds retain exact e,c weights and the explicit F factor. The dyadic conductor/truncation constants harmless (a=log_P F). For nonzero C with W supported in [c0,C0], we have Z>=1/C0, and trivial C≪1 uniformly; C_cont≪_j(1+|tau|)^(-j) uniformly after change y/Z. Thus this tail truncation stays valid even if Z is bounded or small.

## 3. High-t extension at lambda=.1599

Work on enlarged domain u,t>=.4999, u,t<=.99915, t>=.68005, s>=1.1799, w>=.005, no order required. Desired H-outer lies inside it with strict boundary margins.

### 3A. Large corner and residual edge

When a+x>=.001, C≠0 implies Z>=1/C0. The normalized product AC has coefficient energy O(log^C P/(QZ)): all support n'~QZ; convolution coefficients bounded by O(d_2(n')/(QZ)), using trivial prime weight bound, and standard divisor moment. Even if Z=O(1) this proof holds, since QZ is then comparable to Q and 1/Z bounded; no unproved assertion about distinct representations for tiny residual. Likewise BC. Hence inherited hybrid AC vs B estimate yields relative exponent

    E_mix=max(-a-x,(theta−t)/2−x,(theta−(K−t))/2−x/2,
              theta−K/2+a−x/2),  theta<=K−1+eps,

uniformly at most −.001,−.00002,−.00042,−.00009 in its four branches. If CZ<1 (where C here means support endpoint C0), the discrete polynomial is exactly zero and only principal subtraction remains. Whenever a=0 and a+x>=.001 the principal continuous term after normalization contributes P^-x times an integral with rapid decay by tau; e.g. for |tau|<=P^.001 the AB hybrid product mean is bounded. High |tau| is negligible by fixed arbitrarily large decay. This resolves the small-cofactor boundary without extrapolating the positive-Z moment estimate into its empty-support range.

### 3B. Small corner and common kernel

a+x<.001 now implies z>=.004 and D=theta+2a<=.68201=:D0. At |tau|<=P^.001 periodic summation nonprincipal, Euler summation principal discrepancy, give C'≪f(1+|tau|)/Z, saving at least .002; AB hybrid energy gives bounded integral. At higher frequencies principal continuous rapidly decays; use Mellin explicit formula in A*,B* with retained zeros (P^.001)/2<=|gamma|<=2T_K. This lower cutoff still gives same VK region with fixed constants.

Prime-power replacement of A, B into Lambda-polynomials A*,B*: errors have LS energy O(log^C P P^(-.06784)), since u,t>=.4999, D<=D0. The partner AC or BC product has support exponent at least 5/3−.99915−.001 (now slightly below D0), and its squared L² norm bounded by O(log^C P P^p) for p=max(0,D0−(5/3−.99915−.001))=.01549333... . Thus Cauchy for each replacement still saves power since .06784−p=1963/37500>0. The pointwise contour error O(P^(-u)log^C P) paired with partner likewise saves u−(D0+p)/2>=90689/600000>0; product of error terms has exponent D0−u−t<0. These are recomputed bounds, not copied from the core strip. Trivial and principal poles and distant zero tails treated as in dependency; rapid Mellin decay makes them harmless even with new low cutoff.

Consequently the same kernel w_rho(tau)=(1+|gamma−tau|)^-2, weighted Chebyshev covariance in beta of the TWO prime zero sums, bounds |A*B*| by log^C P times sum_rho w_rho P^(-s(1−beta)). In any beta stratum of width <=1/log P, with h=1−sigma, sigma its lower endpoint, including the aggregated beta<=.5 stratum (h=.5), we have two alternative estimates prior to outer weight. For fixed positive integer k, cofactor moment LS on C^k as before gives exponent

    M_k = h[(1−1/(2k))d(h)D−s] +(D−kz)_+/(2k).

For the second alternative, split the high-height integral into O(log P) dyads |tau| in [T,2T], T≥P^.001/2, allowing bounded dyadic endpoint constants (equivalently start at P^.001). In each dyad truncate the zero kernels to T/2<=|gamma|<=4T (and retain the earlier polynomial lower threshold); both omitted tails save arbitrary powers by rapid smooth Mellin decay and unit-interval zero count, since |tau−gamma| is then ≫max(T,|gamma|). This local truncation is essential: the direct estimates need aggregate density at height 4T rather than T_K. Bounded height constants are absorbed in O(1) or P^o(1), or choose first dyad starting exactly P^.001. Now use direct residue splitting for |tau|~T: on each class n=m f+r in support the log phase has |phase''(m)| comparable to f²T/Z², length O(Z/f). Smooth partial summation then total over at most f classes and dividing by Z yields

    |C| ≪ f sqrt(T)/Z + 1/sqrt(T).

Here we use it only at low s where Z/f→∞; for empty classes the estimate trivially holds. Integrate W_sigma over tau and characters; as before its mass ≪N2(sigma,2F,2T). The two direct exponents, prior to outer weight, are

    C1=h[d(h)(theta+2a)−s]+a+theta/2−K+s+x,
    C2=h[d(h)(theta+2a)−s]−theta/2.

No independence or arbitrary sign cancellation of zeros is assumed.

### 3C. Low s: 1.1799<=s<=1.231

Use C1,C2 with theta=log_P T, theta in [.001,K−1+eps]. The C1 upper bound increases with theta, s (coefficient 1−h positive), and a+x. Set theta=K−1+eps,s*=1.231,a+x=.001 and use Ingham d(h)=3/(1+h), obtaining

    Y_K(h)=(K−1+eps+.002)*3h/(1+h)−1.231h+.001
                                  +(K−1+eps)/2−K+1.231.

Affine in K, so only K0=5/3,K1=1.68 matter. For each fixed K endpoint it is concave in h, and upper bounded by its tangent at .277 or .289 respectively for all h∈[0,.5]. Both tangent endpoint maxima <=−.00493563 by exact arithmetic. For C2 use globally d<=2.4; affine theta means at theta=.001, coefficient h times 2.4*(.001+.002)−s negative, so C2<=−.0005; at theta=K−1+eps, bound C2 <= max(0,(2.4D0−1.1799)/2)−(K0−1+eps)/2 <−.10487. Thus direct stratum bound saves a fixed power across the full low-s part.

### 3D. Moment intervals from s=1.231 to K−.005

For s∈[1.231,1.3246] choose k=2 all h: 2z>D0 and s−1.8D0≥.003382. For s∈[1.3246,1.3645] choose k=3 when h<=.2 (d<=15/7, 3z>D0; coefficient margin .106725). For h>=.2 choose k=2: on nonpositive-additive branch save .0193964, on positive-additive branch max occurs at upper s since slope .3, save .0074572333. For higher s partition following closed overlapping intervals, using d=12/5 all h.

| s interval | k |
|---|---:|
|1.3645–1.4383|3|
|1.4383–1.4951|4|
|1.4951–1.5292|5|
|1.5292–1.5519|6|
|1.5519–1.5682|7|
|1.5682–1.5804|8|
|1.5804–1.5974|10|
|1.5974–1.6088|12|
|1.6088–1.6230|16|
|1.6230–1.635|24|
|1.635–K−.005|180|

For each row check k(K0−s_upper−.001)>D0 and s_lower−(1−1/(2k))*2.4D0>0; last row instead uses z>=.004. Script checks exact margins, all positive. Large k=180 is expensive in fixed log exponents but legitimate by divisor moment for FIXED k. No uniformity in k or effective cutoff asserted. Each row gives M_k≤−eta h with eta>0 not depending on P. Combine strata and conductor dyads exactly as f07d5e85: for F>=log^M P no h gap needed since F^-1 max d(f)^J saves arbitrary logs if M fixed sufficiently large; for smaller F use VK with new polynomial lower cutoff, so exp(-eta delta log P) saves arbitrarily many logs, retained all zero-count losses only logarithmic. This proves the new high-t arithmetic range.

## 4. Balanced lower extension at lambda=.0595

Work on enlarged s∈[1.2249,1.29095], u,t<=.6802 (and hence u,t>=.5447). Covers the low extension and overlaps old widened core s>=1.2909. All conductor sizes now use zero kernel: D=K−1+eps+2a<=.79901; z=K−s−x. Prime-power saving min(3u_min/2−.79901,u_min/2)=.01804, partner AC/BC has exponent K−max(u,t)−x≥D+.12795, contour margin .145195. On |tau|<=P^.1 periodic C' saving≥.2162 with AB LS available; use high-frequency formula at remaining heights with same VK cutoff. In this region 3z−D≥.2819733, so M_3 has no additive term.

After outer factor put E_k=M_k−a−x, now always with theta=K−1+eps in M_k (as in old proof). For h<=.17 use d<=2.02, k=3; same algebra gives E3≤−.07h−.42a−x. Thus all log savings in old proof hold, with −.07h instead of −.14h, retaining exact c/e weights and F suppression. For h≥.17 and D>2z, the old convex combination 2h E2+(1−2h)E3 cancels s and is unchanged; fixed power margin .000094 follows by endpoints .17,.25 and derivative ≤−.07306746 after .25.

New case h≥.17, D<=2z: E2 has no additive term. The direct residue splitting above applies Z/f→∞ throughout; for C1 after outer −a−x cancels direct a+x. For dyadic theta'∈[.1,K−1+eps], its upper bound increases with theta', so use theta=K−1+eps:

    E2<=.75 hd(h)*(K−1+eps+2a)−hs−a−x,
    EC1<=hd(h)*(K−1+eps+2a)−hs +(K−1+eps)/2−K+s.

For direct second term, after outer, maximize affine theta' endpoints. At theta'=.1 use hd<=1 and h>=.17, giving E_C2<=.05+lambda−.17*1.2249=−.098733. At theta'=K−1+eps, E_C2<=max(0,(2.4*.68001−1.2249)/2)+lambda−(K0−1+eps)/2 <−.07027633. Thus if EC1 < 0 with fixed margin then both direct terms save, rather than mistakenly using min of the two direct summands.

The script rigorously encloses the minimum of E2,EC1 instead of hoping either alone works. Choose d(h) as min of available bounds listed in §2; hd(h) is nondecreasing over [.17,.5] (when Huxley stops at 1/3 it is already dominated by Ingham, each function is increasing on its range). Tile h in rational cells [h0,h1] of width ≤1/4000, s in [sL,sH] of width ≤1/1000. Let H=h1*d(h1). On the entire cell the two affine upper bounds (dropping −x) are

    E2<=b2+c2*a,
      b2=3H*.68001/4−h0*sL, c2=3H/2−1;
    EC1<=bC+cC*a,
      bC=H*(KC−1+eps)+(KC−1+eps)/2−KC+(1−h0)*sH,
      cC=2H,
      KC=1.68 if H>=.5, else 5/3.

The expression for KC is exact maximization over K (coefficient H−.5). Maximum of the min of the two affine forms on [0,.0595] occurs at a=0, .0595, or their intersection. Checking all cell enclosures using fractions proves uniform margin >=449153/520000000=.0008637557. This is a certified grid *covering* a continuum, not sampled tuples. Coupled with direct EC2 negative margin and positive-additive branch, every stratum h>=.17 has fixed power margin >=.000094. Finish as previous argument, using precise log conductor weights near one. This fills balance to 1.225, not merely an interpolation.

## 5. Consequence, audit and first remaining lock

Apply inherited Selberg square at D_s=P^(lambda/2) with |weights|<=1 and exact optimizer G(D_s)=log D_s+O(1), after divisor-weighted remainder O_A(P/log^A P) uniformly in N. Small ell cost O(D_s) since boundedly many q,r per ell; smoothing majorization and ordinary dyadic reciprocal-prime PNT recover constants 2/lambda and limiting densities as in prior proofs. Enlarged parameter neighborhoods allow closed boundaries in both claims. Exact verifier records the smallest high-t algebraic margin 1/50000 and balanced 47/500000. It does NOT verify analytic theorems, nor is this a Lean certificate.

First remaining lock: transfer these expanded caps to a rigorous regional deficit functional accounting for the edges t>.9991, w<.0051, balanced s<1.225, and any marked constraints. Neither cap is as small as the global conditional cap5 considered by the PD(A) lane, whose countermodel survives that stronger density restriction anyway. Therefore these extensions provide genuine local distribution gains, not a closure of PD(A) or Wall II. Full independent audit, quantitative uniform effectivity and global arithmetic–geometry interface remain open.

Exact verifier commit: 293ebcee57567ced1b09f1cc3115890a334137e6
