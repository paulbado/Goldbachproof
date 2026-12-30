# Elementary Selberg upper bound and tunable log-saving transfer

27 December 2026 — continuation of PR #138 (08af878, aba4f737). This note derives the classical two-linear-form upper sieve directly and shows how to tune the earlier detector to arbitrary fixed error exponent below 3. The quadratic sieve is classical (not a claim of novelty); the application and parameter bookkeeping are specific to our detector. No private collaboration material is quoted or attached. No positive lower bound for prime pairs is claimed.

## 1. Uniform explicit two-linear-form bound

Let P prime, 2P<=N<=4P even, L=log P, ell=log L, R=floor(30 ell), Z=P^(1/(3R)). Let k be a positive odd integer with gcd(k,N)=1 and k<=4P/Z. Put T=P/k, so log T>=L/(3R)-log 4. Define the usual singular series S(A)=2 C2 prod_{p>2,p|A}(p-1)/(p-2) for even A. Then uniformly over these k,N:
  #{v prime : N-kv prime, 3<=N-kv<=P} <= (8+o(1)) S(kN) T/(log T)^2.
The constant is not optimized. In particular this supplies the previously used bound <<H(N)h(k)R^2 P/(kL^2), without relying on the application of an external two-linear-form lemma.

Classical source for the Selberg quadratic upper sieve and its optimized denominator: Terence Tao, 254A Notes 4: Some sieve theory (2015), https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ ; K. Kedlaya, The Selberg sieve, https://kskedlaya.org/ant/chap-selberg.html. We give the calculation in full.

For v between (N-P)/k and (N-3)/k (interval length <=T), let I_p(v) indicate that v(N-kv)=0 mod p. The number nu(p) of forbidden residues is 1 if p|kN, and 2 otherwise, since gcd(k,N)=1; p=2 is always in the first case. Write g(p)=nu(p)/p and b(p)=g(p)/(1-g(p)), extend b to squarefree numbers and set it zero on nonsquarefree numbers. Choose Y=sqrt(T)/(log T)^10. For any valid prime pair with both primes >Y all I_p=0 for p<=Y. v>=T>Y; the rows with N-kv<=Y cost at most Y+1.

Let G_Y=sum_{d<=Y,squarefree} b(d). The following standard orthogonal presentation of the Selberg square is convenient:
  A(v)=G_Y^(-1) sum_{d<=Y} mu(d) prod_{p|d}(I_p(v)-g(p))/(1-g(p)).
It equals 1 if all hits are absent, and its square is nonnegative on all rows. In the model of independent Bernoulli hits of means g(p), the products are orthogonal, and the squared norm of the product indexed by d is b(d), so E A^2=1/G_Y.

On expansion, the absolute coefficient of the monomial indexed by squarefree c is
  [prod_{p|c}(1+b(p))] * sum_{e<=Y/c,(e,c)=1} b(e)/G_Y <= 1,
because the numerator enumerates distinct terms b(ef), f|c, all with ef<=Y. It is supported on c<=Y. On squaring and using I_p^2=I_p, each coefficient at the monomial d is bounded by 3^omega(d) and vanishes for d>Y^2: each prime in the union can belong to the first set, second set, or both. CRT counts a monomial's hits with main term length*prod g(p) and error O(2^omega(d)). Consequently
  count <= T/G_Y + O(Y+Y^2(log(2Y))^6).
The elementary divisor mean for 6^omega suffices for the error, and our choice of Y makes it o(T/(log T)^2).

### Uniform denominator evaluation

Put A0=kN<=16P^2. Factor the multiplicative b as b=(tau(n)/n)*c (Dirichlet convolution). Local coefficients of c at powers p,p^2,p^3 are respectively
  b(p)-2/p, 1/p^2-2b(p)/p, b(p)/p^2,
and higher powers vanish. The first is O(p^-2) for p not dividing A0 and O(p^-1) otherwise; the other two are uniformly O(p^-2) and O(p^-3). For eta=min(1/4,1/(4 ell)), the absolute shifted product satisfies
  sum_{d>=1}|c(d)|d^eta << (1+ell)^C.
Indeed the generic local factors are 1+O(p^(-2+eta)); the exceptional factors are 1+O(p^(-1+eta)). For p<=L^2, p^eta<=exp(1/2), so Mertens yields a fixed power of 1+ell. There are O(L/ell) exceptional primes exceeding L^2 because A0<=16P^2; they contribute a bounded product. Absolute logarithmic moments up to any fixed order are therefore bounded by fixed powers of 1+ell.

By the elementary hyperbola estimate,
  sum_{n<=u}tau(n)/n = (1/2)(log u)^2+O(log(2u)), u>=1.
Convolve with c and replace log(Y/d) by log Y in the main quadratic, bounding the correction via the first and second logarithmic moments; the omitted tail d>Y is <<Y^(-eta)(1+ell)^C. This gives
  G_Y = (1/2)(log Y)^2 sum_{d>=1}c(d) + O((1+ell)^C log(2Y)).
The absolutely convergent local product sum c is
  prod_p (1-1/p)^2/(1-g(p)) = 1/S(A0).
Since S(A0)<<1+ell and log Y >> L/ell, the error is relative o(1), uniformly. Thus G_Y=(1+o(1))(log Y)^2/(2 S(A0)), and log Y~(1/2)log T proves the claimed constant 8. All constants are independent of the moving residue N and k in the stated band.

## 2. Tunable smoothing parameters

Fix any 0<epsilon<1. Choose alpha=epsilon/64, beta=epsilon/16, s=ceil(12/alpha), and define
  y=exp(L^(1-alpha)), y0=exp(L^beta),
  D=floor(sqrt(P)/L^B) for sufficiently large fixed B,
  K_s(n)=U_D(n) W_{D,1}(n) W_{D,s}(n),
where U_D and W_{D,j} are the same as in 08af878. This is a new choice of score: its lcm coefficient lambda_s depends on s. Do not identify its residual discrepancy with the old s=200 discrepancy. We establish
  sum_{i in I, N-i composite}|K_s(N-i)| <<_{B,epsilon} P/L^(3-epsilon),
  sum_{D<m<=N-3,(m,N)=1}lambda_s(m)/phi(m)
       = S(N)/log(N-3) + O_{B,epsilon}(L^(-2+epsilon)).
These follow by the same complementary-divisor proof and reciprocal Mobius transform as 08af878 and aba4f737, with the details of changing parameters given below. All asymptotic thresholds may be huge.

### Composite transfer

K_s bounded absolutely by 8^omega. The exceptional class Omega(a)>R, a=N-i odd, costs O(P L^(15-30 log 2)) by the same nonnegative divisor convolution as 08af878, still O(P/L^5.7). If a has at least s distinct primes <=y, its s-fold difference of t_+^s is at most s! times the product of the s increments log p, and hence |W_{D,s}| <<_s 2^omega L^(-alpha*s). The elementary mean of 8^omega costs L^7, so this class is O(P/L^5). The use of s as a fixed integer depending on epsilon is essential; we do not let it grow with P.

On the remaining class remove squares p^2|a for p>y0, at cost <<8^R(P/(y0-1)+sqrt(P))=o(P/L^A) for every fixed A, and similarly prime powers. Then log(a/rad(a))<=R log y0. Let T0=1+B ell+R L^beta, so |log D-(1/2)log rad(a)|<<_B T0=o(L).

The restricted harmonic sum for c=4,8 is
  sum_{k: odd prime factors<=4P, fewer than s distinct primes <=y}
      c^omega(k) h(k)/k <<_s (1+ell)^(s-1) L^(c*alpha),
where h(k)=prod_{p>2,p|k}(p-1)/(p-2). Indeed the small-prime selection contributes only a fixed polynomial in ell; the sum of reciprocals over primes >y and <=4P equals alpha*ell+O(1). Positive powers are absorbed by the convergent local geometric factors. This is the only change to the harmonic estimate in 08af878.

For odd distinct-factor count (>1), the exact complementary-divisor pairing gives J_{sqrt(rad(a))}=0 for J_x=sum mu(d)(log x-log d)_+. Its Lipschitz bound gives |K_s(a)|<< (T0/L)8^omega. Write a=kv with v a largest prime >=Z, and use section 1 followed by the c=8 harmonic bound. The odd contribution is
  << H(N)R^2 (1+ell)^(s-1) T0 P/L^(3-8alpha).
For even distinct-factor count, U_{sqrt(rad(a))}=0. Each divisor crossed between the two cutoffs is in [D exp(-C T0),D exp(C T0)]. Write that divisor as uc and its complementary factor in a as vf, choosing the largest primes u,v>=Z, which are distinct since repeated factors >y0 were removed. Each of the two remaining W weights gives a bound 2^omega; together <=16*4^omega(c)*4^omega(f). The reciprocal sum over u in the log window is <<R(1+T0)/L. Use section 1 in v, then two c=4 harmonic bounds to obtain
  << H(N) R^3 (1+T0)(1+ell)^(2(s-1)) P/L^(3-8alpha).
These are O(P L^(-3+8alpha+beta) (1+ell)^C_s). Since 8alpha+beta=3epsilon/16<epsilon, fixed powers of ell are absorbed in the claimed error. The other excluded classes are smaller.

Thus the composite transfer proof now rests on the elementary upper square of section 1 and standard Mertens/Chebyshev estimates. This is a rederivation of that input and parameter improvement; it is not an external referee report.

### Arithmetic model

Use the reciprocal-Mobius identity of aba4f737:
  sum_{m<=X,(m,N)=1}lambda_s(m)/phi(m)
   =sum_{d<=X,d squarefree,(d,N)=1} K_s(d)/phi(d) F_{dN}(X/d),
where X=N-3 and F_A(t)=sum_{e<=t,(e,A)=1}mu(e)/phi(e).
The uniform estimate from section 1 of aba4f737, derived through convolution with mu(n)/n and the classical zero-free-region PNT, is
  sup_{t>=Y*}|F_A(t)| + integral_{Y*}^infty |F_A(t)| dt/t = O_C(L^(-C))
for Y*=exp(L^beta), A even <=16P^2 and any fixed C. Indeed its bound is a fixed polylog(ell) times [(log(2t))^(-D0)+t^(-eta/2)]; choose D0 sufficiently large. Also |F_A(t)|<< (1+ell)^C uniformly and integral_1^infty F_N(t)dt/t=S(N). These identities are unchanged.

The small-d portion d<=X/Y* is therefore negligible by the absolute harmonic bound O(L^8). In the remaining dyadic window, length L^beta in log scale, repeat the harmonic composite proof of aba4f737, now with T0=O_B(1+ell+L^beta), since d is squarefree. In the odd case the largest prime contributes reciprocal weight O(R/L) per dyadic interval; in the even case two largest primes contribute O(R^2(1+T0)/L^2), one in the cutoff window and one in the dyadic interval. The other harmonic factors cost L^(8alpha) times a fixed polynomial in ell. Thus the per-dyadic error is O(L^(-2+8alpha+beta)(1+ell)^C_s), and summing O(L^beta) intervals gives O(L^(-2+8alpha+2beta)(1+ell)^C_s). The change from 1/d to 1/phi(d) and the uniform bound for F_{dN} cost only fixed powers of ell. High-factor-count and many-small-factor classes are negligible as before. Because 8alpha+2beta=epsilon/4, the composite contribution is O(L^(-2+epsilon)).

For prime d in the near-top window, K_s(d)=1 and F_{dN}(X/d)=F_N(X/d). Interchanging sums as in aba4f737 and applying PNT with log-saving error gives prime contribution
  sum_{e<=Y*,(e,N)=1} mu(e)/phi(e) * log(log(X/e)/log(X/Y*))
   + O_C(L^(-C)).
Taylor expansion gives (log(Y*/e))/log X plus O(L^(2beta-2)); the absolute e-weight sum is O(log Y*)=O(L^beta), so the Taylor error is O(L^(-2+3beta)), also smaller than the target. The remaining log-weighted reciprocal Mobius sum is S(N)+O_C(L^(-C)) from the integral identity. Subtract the negligible initial segment m<=D, where lambda_s=mu, to obtain the claimed model estimate.

## 3. Improved reduction and remaining gap

Define B_m, I and G(P,N) as in earlier notes. With the new score parameter s, let
  Delta_s(P,N)=sum_{D<m<=N-3,(m,N)=1}lambda_s(m)[B_m-pi(P)/phi(m)].
Using the existing unconditional small-cutoff cancellation (choose B sufficiently large) and the two preceding estimates gives
  G(P,N)=S(N) P/L^2 + Delta_s(P,N) + O_{B,epsilon}(P/L^(3-epsilon)).
In replacing log(N-3) by L the error is O(P(1+ell)/L^3), absorbed. The exact cap on moduli remains N-3, and |lambda_s(m)|<=7^omega(m) stays true since each weight is in [0,1].

For example epsilon=1/4 gives an error O(P/L^2.75), improved from O(P/L^2.25), using a large fixed s=3072. The family N=3p+3 retains S(N)>=4 C2=2.640647... . The target Delta_s>=-2.6 P/L^2 remains sufficient and remains OPEN. In particular the upper-square method does not prove the necessary lower bound for the signed residue. The sign-block obstruction of 9fe7548 persists for each fixed s, though its constants depend on s; a separate absolute estimate cannot replace the missing comparison.

## Status

Classical Selberg square made explicit with uniform constant and self-contained denominator evaluation, replacing a specialized external upper-sieve invocation. Quantitative improvement of the earlier detector and arithmetic-model remainder to every fixed exponent below 3. Still on-paper research; no independent referee or Lean validation, no claim of novelty for the classical sieve, and no closure of either wall. No private review material or numerical data imported. Main untouched.
