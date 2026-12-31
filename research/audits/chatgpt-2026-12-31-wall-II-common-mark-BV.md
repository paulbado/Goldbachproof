# Common marked switching: strict saving in the ALL-u BV product measure

- Author/lane: ChatGPT sieve specialist for PI Idriss Olivier Bado, 2026-12-31 UTC.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint a34197046a248dc80f67abe679416f5fb7d208c0.
- Status: new analytic proposal with proof and exact rational verifier; independent scientific review pending. ALL-u BV density saving on [1.291,1.390], regional high-t saving on [1.30,1.414]. No proof of Omega, Wall II closure, Goldbach, or explicit P0. No Lean runtime or paid calls.
- Sources/dependencies: ccec1f2 (mixed-LS-bands §§2–6), ed1f6c4 (adaptive polygons), 8cdaa30a47d8b585673503802ad8ccc98da01c1e (balanced marked estimate), 06834b7 and 546c4e6 (short-cofactor BV switching, harmonic weight). Earlier 8cdaa30's gain applies only to balanced t<=.682. New common mark event permits global subtraction.
- Bibliography: G. Harcos, [multiplicative large sieve, Thm 2](https://www.renyi.hu/~gharcos/large_sieve.pdf) for hybrid form ccec1f2 §3. S. Baier, [Lectures on exponential sums, pp 8–13, Lemma 11, Thm 12, iterated A-process discussion](https://www.atmschools.org/sites/default/files/Baier-Lectures_on_expo_sums.pdf), for elementary shift/differencing and second derivative estimates. Conductor-preserving k-fold transfer proved below, not assumed as customary exponent pair. BV prime-count form [Vaughan, §1](https://personal.science.psu.edu/rcv4/Bombieri.pdf), used exactly as in 06834b7. No new distribution conjecture nor fixed-shift Hughes transfer.

## Claim and numbers

P prime tending to infinity, N even, K=log_P N in [5/3,1.68], m=pi(P)-1. Count distinct sqrt(P)<q<r<=P dividing N-ell for ell odd prime<=P. Write u=log_P q,t=log_P r,s=u+t,w=K-s. Let f_all be density of limiting unordered pair-count measure in s normalized by m, f_high restriction to t>.8. Statements mean domination of every subsequential limiting measure, equivalently uniform added o(1) for integrated fixed-slab bounds. Existing BV envelope E_K(s)=2/(s+.5-K). There are at most two high factors on these rows since s>K-.5 by fixed margin.

NEW f_all(s)<=E_K(s)-G(s) on the following slabs; other columns are cofactor v=(N-ell)/(qr) mark events and Selberg level lambda.

| s slab | first mark band | second mark band | lambda | G |
|---|---|---|---:|---:|
| 1.291–1.300 | .074–.103 | .108–.144 | .119 | .4077 |
| 1.300–1.310 | .065–.089 | .117–.150 | .117 | .2914 |
| 1.310–1.320 | .055–.074 | .127–.157 | .115 | .2018 |
| 1.320–1.330 | .045–.060 | .137–.163 | .113 | .1337 |
| 1.330–1.340 | .035–.046 | .147–.169 | .111 | .083 |
| 1.340–1.350 | .025–.032 | .157–.175 | .109 | .047 |
| 1.350–1.360 | .015–.019 | .167–.180 | .107 | .022 |
| 1.360–1.364 | .015–.017 | .167–.177 | .108 | .0129 |
| 1.364–1.370 | .182–.1989 | — | .0971 | .1339 |
| 1.370–1.375 | .182–.1947 | — | .0963 | .077 |
| 1.375–1.380 | .182–.1906 | — | .0954 | .036 |
| 1.380–1.385 | .182–.1866 | — | .0944 | .010 |
| 1.385–1.388 | .182–.1842 | — | .0938 | .0025 |
| 1.388–1.390 | .182–.1827 | — | .0933 | .00024 |

Hence on [1.291,1.414], retaining BV alone above 1.390,

    integral s f_all(s) ds <= integral s E_K(s) ds - 213061539/12500000000
    (saving .01704492312).

This is a weighted saving relative to the WHOLE product BV envelope; not necessarily the net cost of the best combined certificate, which may already use other tighter pointwise bounds.

Separately f_high(s)<=E_K(s)-G_high(s) with one mark as follows.

| s slab | mark band | lambda | G_high |
|---|---|---:|---:|
| 1.300–1.316 | .190–.300 | .050 | 5.40 |
| 1.316–1.330 | .182–.285 | .050 | 4.19 |
| 1.330–1.340 | .182–.274 | .052 | 3.22 |
| 1.340–1.350 | .182–.259 | .057 | 2.39 |
| 1.350–1.360 | .182–.245 | .061 | 1.71 |
| 1.360–1.370 | .182–.233 | .063 | 1.16 |
| 1.370–1.380 | .182–.221 | .065 | .73 |
| 1.380–1.390 | .182–.210 | .066 | .40 |
| 1.390–1.400 | .182–.199 | .067 | .17 |
| 1.400–1.405 | .182–.194 | .067 | .093 |
| 1.405–1.410 | .182–.190 | .066 | .038 |
| 1.410–1.414 | .182–.186 | .066 | .011 |

Separate weighted subtraction .3236860955 from the whole BV envelope used as bound on t>.8 alone, on [1.30,1.414]. NOT additive to all-u saving. Neither table implies an unmarked per-dyad relative cap 20 or 26.

## Local marked arithmetic theorem

Take arbitrary prime subsets in fixed-multiple dyads for q,r and the one or two mark primes p_i of exponents b_i. In a listed region, uniformly for each fixed A>0,

    J_mark=sum_(q<r,p_i) #{ell prime<=P: qr prod p_i|N-ell}
      <=(2/lambda+o(1))(P/log P)(sum_q 1/q)(sum_r 1/r) prod_i(sum_(p_i)1/p_i)
          +O_A(P/log^A P).

Dyad exponent edges can be buffered by o(1), using fixed slack. Two-mark bands disjoint. For overlapping q,r dyads drop q<r in positive upper bound.

Group the fixed factors into two polynomials A,B:
- Two-mark t>=.682: put q and both marks in A, r in B; exponents l_A=u+b_1+b_2>=.682, l_B=t>=.682.
- Two-mark t<.682: put q and mark1 in A, r and mark2 in B. Table gives u>=s_min-.682, hence l_A>=.683, and t>=s/2>=.6455, b2>=.108, hence l_B>=.682.
- Single mark: group with q. Both exponents >=.682 because t>=s/2>=.682 or t>.8.

Always l_A,l_B<=.95, unrestricted residual n=(N-ell)/(qr prod p_i) has exponent W=K-s-sum b_i>=19/375=.050666..., and W_min>lambda in each row. Set eps=.00001, alpha=.0001, g=.000001.

Apply source squarefree/Mellin reduction ccec1f2 §2 with d<=P^lambda. Omit primes in mark dyads from Selberg support (possibly mark1<lambda), so all fixed prime factors are units mod d. The finite square has weights bounded by 1 (same downward-closed-support inversion) and norm 1/G_excl(D_s), D_s=P^(lambda/2), G_excl=log D_s+O(1). Indeed loss from unrestricted G is bounded by G times sum of 1/(p-1) over omitted primes, O(1/log P) by prime count in finitely many positive-exponent dyads. LCM coefficients divisor bounded unchanged. O(D_s) smaller labels cost only bounded possible tuples per label. Main term X/d as source, X=P integral(Psi) sum over fixed tuples 1/(qr prod p_i); nonnegative smooth Psi majorizes [0,1] and integral approaches 1 after limit.

Split as source into primitive conductor f=P^a, imprimitive/cofactor-divisor penalty e*c=P^x, a+x<=lambda, residual length Z=P^z, z=W-x. Same character and Mellin sign for all A,B,C. Their coefficients and product coefficients divisor bounded. The normalized remainder relative to P at each conductor-frequency slab is bounded by

    P^(-a-x+o(1)) sum_(f~F) sum_chi^* integral_(tau~T)|A B C| dtau,

where theta=log_P T<=K-1+eps (source Mellin tail). If a+x>=alpha, hybrid LS of A and BC gives exponent

    E_mix=max(-a-x,(theta-l_A)/2-x,
                 (theta-(K-l_A))/2-x/2,theta-K/2+a-x/2).

Upper bounds respectively -alpha,-.000995,-.024995,-.00019, using lambda<=.1598. Principal removed continuous integral f=1 is O(1), while AB Cauchy exponent <=0 before -x (both lengths exceed theta), so x>=alpha also saves.

If a+x<alpha, theta+2a<.682<=min(l_A,l_B), hence AB hybrid LS exponent is -a before -x. It suffices to bound the normalized residual polynomial C by P^(-g+o(1)) (for f=1 subtract continuous integral). Here z>=19/375-alpha. For theta<=z/4, summation by parts using complete-period cancellation gives C<<f(1+T)/Z (principal discrepancy <<(1+T)/Z). For z/4<=theta<=1.5z, split into classes mod f and apply second derivative bound to tau log n, giving C<<P^{o(1)}(f sqrt(T)/Z+1/sqrt(T)), saving min(z/4-a,z/8)>g. Smooth cutoff has bounded variation. Principal continuous integral rapidly decays when theta>=z/4.

For theta>=1.5z, choose k=floor(theta/z-.5), hence k>=1, (k+.5)z<=theta<(k+1.5)z and k<=12. For each i=1,..,k take H_i=max(1,floor(P^(2^i g))). Apply shift Cauchy-Schwarz iteratively with shifts j_i f, 1<=j_i<=H_i. After first shift character products give indicator (n,f)=1, preserved thereafter. Phases are +/-tau Delta_(j_1 f)...Delta_(j_k f)log n, cutoff products of shifted/conjugate cutoffs. By induction and Jensen/Cauchy on each shift average,

    |C|^(2^k) <<_k sum_i H_i^(-2^(k-i))
       +(prod H_i)^(-1) sum_(j_1,...,j_k)|D_(j_1,...,j_k)|,

where D is normalized k-fold correlation. Squaring the prior bound raises all earlier diagonal powers by two and introduces next diagonal H_i^-1 when applying shift inequality to each |D|^2. Total shifts o(Z) by 2^k g<z-a; bounded k and fixed support imply uniform total variation of cutoff products. Integral representation of differences shows phase second derivative comparable in absolute value to T f^k prod j_i / Z^(k+2), since derivative (k+2) of log n has constant sign and magnitude ~(k+1)!/Z^(k+2).

Remove the unit indicator by Mobius sum over d|f. On n=dm, phase derivative gains d² and support length divides by d. The elementary second derivative estimate normalized by Z, then summed over d|f, gives

    |D| << P^{o(1)}[
         sqrt(T f^k prod j_i / Z^(k+2)) + Z^(k/2)/sqrt(T f^k prod j_i)].

Partial summation gives same bound for bounded-variation cutoff. Average factors j_i^±1/2; using sum_i 2^i g=(2^(k+1)-2)g, sufficient strict conditions for C<<P^(-g+o(1)) are

    (2^(k+2)-2)g < (k+2)z-theta-ka,
    2g < theta+ka-kz,
    2^k g < z-a.

First margin >=.5*(19/375-alpha)-12*alpha-(2^14-2)*g >.00770; second >=.5*(19/375-alpha)-2*g>.025; third >=19/375-2*alpha-2^12*g>.046. All fixed positive. Principal subtraction for f=1 negligible by rapid integral decay. No application of higher derivative estimates directly to oscillatory characters: period-preserving shifts remove them.

Thus small conductor saves g in addition to -a-x. Source dyadic/divisor P^{o(1)} losses absorbed, total lcm remainder O(P^(1-g/10)) for each fixed smoothing. Source Selberg square with G_excl proves the local asserted bound via uniform smoothing diagonal selection. No effective numerical P0.

## Marked-to-product transfer and common event

Let mark bands I_i=(b_i,c_i], l_i=log(c_i/b_i). Local marked count density in (u,t,b_i) is bounded by (2/lambda)/(u t prod b_i), after normalization by m. Cover fixed exponent boxes by O(log^4 P) dyads, choose A>10 and use reciprocal-prime Riemann sums; diagonal u=t and other boundary strips have vanishing marked mass by same dyad bounds. The Jacobian (u,t)->(u,s) is 1. Sorted strict q<r counted once. Hence at each s the all-u marked density is bounded by D_full(s) prod l_i, with

    D_full(s)=(2/lambda) integral_.5^(s/2) du/[u(s-u)]
             =(2/lambda) log(2s-1)/s.

In high region t>.8 the analogous bound is D_high(s) l_1 with
    D_high(s)=(2/lambda)(s-1.3)/(.5*(s-.5))
because u in [.5,s-.8], u(s-u)>=.5(s-.5). Both bounds increasing on the slabs (derivative numerator for D_full is 2s/(2s-1)-log(2s-1)>0). Thus evaluate at upper slab endpoint S, while E_K(s)>=E_min(S)=2/(.5-5/3+S).

For the cofactor indicator use 546c4e6's harmonic weight mu_N(v)=1_(v,N)=1 S(N) F(v)/v with cumulative log Y+O((1+log log P)^3). The switched sieve is valid for arbitrary subsets of v, since the summed absolute BV error bound is unchanged. For fixed squarefree product d of mark primes, each >=P^.015 and coprime to N,

    mu_N(d n)=mu_N(n)/d*(1+O(P^(-.015)))

from the local factor F, uniformly whether n shares mark primes. Prime divisors of N among mark bands have total reciprocal mass O(log P/P^.015)=o(1). On a fixed cofactor exponent cell, normalize harmonic mass by log P. Distinct mark factorial moments have reciprocal-prime densities when the product exponent is below the entire cell, by the cumulative identity, uniform for d. If it exceeds a cell endpoint, the positive moment is at most the unrestricted density: after dividing v interval by d, the logarithmic length of intersection with n>=1 cannot increase. The normalized cumulative error O((1+log log P)^3/log P), multiplied and summed with reciprocal-prime factors over fixed bands, is o(1). No probabilistic independence assumed for actual integers.

For two-mark event M={n1>=1 AND n2>=1}, n_i counts distinct divisors p in I_i, we have integer inequality

    1_M >= n1*n2 - binom(n1,2)*n2 - n1*binom(n2,2).

If both positive, RHS=n1*n2*(2-(n1+n2)/2), <=1 by checking sums 2,3,>=4; otherwise RHS=0. Every two-mark product exponent below w by fixed positive W_min. Negative triple terms can use unrestricted upper factorial moments even when the product exceeds w. Consequently harmonic fraction of M at least H=l1*l2*(1-(l1+l2)/2). Switched sieve on complement of M bounds unmarked ALL-u density by E_K(s)(1-H). Actual marked pair count on M <=tuple marked count, itself <=D_full(s) l1 l2. Adding,

    f_all(s) <= E_K(s) - [E_K(s)*(1-(l1+l2)/2)-D_full(s)] l1*l2.

Critical: THE MARK EVENT IS INDEPENDENT OF u,t. Repartitioning prime factors between A and B in the proof does not change event. Thus the released capacity cannot be reclaimed by unbalanced pairs; unlike previous balanced estimate, subtraction from whole BV envelope is justified.

In one-mark rows, the mark is unique if present, since Khi-s_min<=2*b_min and the band open at lower endpoint. Its harmonic fraction exactly l1 since c1<w by fixed margin. Therefore f_all(s)<=E_K(s)-(E_K(s)-D_full(s))l1, and f_high(s)<=E_K(s)-(E_K(s)-D_high(s))l1 in the separate regional rows, using ALL-u switched BV on the complement. Regional subtraction cannot be added to the global result.

These arguments first give fixed-subcell estimates and domination of subsequential limiting measures; uniform harmonic identity and compactness of K make the corresponding integral estimates uniform in N. Boundary strips have mass O(width) by full BV bound (they lie at fixed distance from w=0, w=.5). The companion Fraction script verifies all rational margins and rounded-down table gains via 30 terms of the positive atanh series for logs with explicit geometric remainder. It also checks both weighted integrals. Subsequent optimization must take minima with other proved bounds, not add overlapping savings.

## First remaining lock

This gives strict improvement of all-u BV without assuming hypothetical cap26. The high-t region also has a marked arithmetic estimate throughout [1.30,1.414], but its unmarked aggregate cap is NOT the conditional relative cap20 required by polygon capacity theorem 5eabb09. Above s=1.39 the global common-mark method ceases to give positive gain at these arithmetic levels (short residual and D_full approaching/exceeding E_K). Weighted savings taken relative to pure switched BV envelope, not an automatic cost reduction in existing Mur II certificate (3.244, conditional 3.121, F=3.008). Existing diffuse donor witness requires fresh testing against these inequalities and marked cofactor constraints; no assertion it is excluded. First unresolved genuine dispersion estimate remains V_(16,rest)^+<=.296 at S=1.10, delta=1/3000. Omega and Goldbach remain open.
