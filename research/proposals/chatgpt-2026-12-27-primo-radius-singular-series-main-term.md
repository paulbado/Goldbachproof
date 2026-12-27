# Singular-series evaluation of the full arithmetic model

27 December 2026. Continuation of PR #138, commits 08af878 and 8833701. The new lemma below evaluates the expected progression-count main term over the entire signed modulus tail. It is independent of the earlier full-composite transfer (the subsequent conclusion for the actual Goldbach count uses that transfer and inherits its pending audit). No pointwise discrepancy bound is claimed.

## Statement

Let P tend to infinity through primes, L=log P, ell=log L, 2P<=N<=4P even, X=N-3, D=floor(sqrt(P)/L^B), B sufficiently large and fixed. Set
  U_D(n)=sum_{d|n,d<=D} mu(d),
  W_{D,j}(n)=sum_{d|n,d<=D} mu(d)(log(D/d)/log D)^j,
  K_D(n)=U_D(n) W_{D,1}(n) W_{D,200}(n).
As before K_D(n)=sum_{m|n}lambda(m), where lambda is squarefree-supported, |lambda(m)|<=7^omega(m), and lambda(m)=mu(m) for m<=D.

Define C2=prod_{q>2}(1-1/(q-1)^2) over primes and
  S(N)=2 C2 prod_{q>2,q|N}(q-1)/(q-2).
Then the proposed unconditional arithmetic lemma is
  sum_{D<m<=X,(m,N)=1} lambda(m)/phi(m)
      = S(N)/log X + O_B(L^(-5/4)),
uniformly in N. In fact the same estimate holds with the lower cutoff removed. The proof uses classical prime number estimates, not any equidistribution hypothesis for primes in large progressions. The error is deliberately weakened to absorb powers of log log P. S(N) is the classical binary Goldbach singular series: its novelty is NOT claimed; the purpose is to evaluate this particular signed detector's full truncated arithmetic model.

## 1. A uniform reciprocal Mobius cancellation lemma

For Q even, Q<=16P^2, put F_Q(t)=sum_{e<=t,(e,Q)=1}mu(e)/phi(e). Define f_Q(e)=1_{(e,Q)=1}mu(e)/phi(e), and multiplicative g_Q by the Dirichlet convolution f_Q=(mu(n)/n)*g_Q. Its prime-power values for j>=1 are
  g_Q(q^j)=q^(-j)                     if q|Q,
            -q^(-j)/(q-1)             otherwise.
This follows by dividing the Euler factor for f_Q by that for mu(n)/n. Since Q is even, the second case never involves q=2.

Take eta=min(1/4,1/(4 ell)) for large P. Uniformly in Q,
  sum_{h>=1}|g_Q(h)|h^eta << (1+ell)^C
for an absolute C: primes q not dividing Q contribute convergent local factors 1+O(q^(-2+eta)); q|Q contribute (1-q^(-1+eta))^(-1). For q<=L^2, q^eta<=exp(1/2), and Mertens bounds the logarithm of the product by O(log(1+ell)). For q>L^2 dividing Q, there are O(L/ell) such primes, each contributing O(L^(-2+2eta)), hence a bounded product.

The classical zero-free-region consequence of the prime number theorem is sum_{n<=z}mu(n)/n <<_A (log(2z))^(-A) for every fixed A. Indeed the corresponding bound for the Mertens summatory function follows from the classical zero-free region; partial summation and the value zero of 1/zeta(s) at s=1 give the reciprocal bound. In particular this reciprocal sum is bounded for all z>=1. Split the convolution at h=sqrt(t), using cancellation below and the shifted absolute sum above. This proves
  |F_Q(t)| <<_A (1+ell)^C [(log(2t))^(-A) + t^(-eta/2)]
for t>=2, and |F_Q(t)| << (1+ell)^C for all t>=1.

Consequences, with Y=exp(L^(1/10)):
  sup_{t>=Y}|F_Q(t)| = O_A(L^(-A)),
  integral_Y^infty |F_Q(t)| dt/t = O_A(L^(-A)).
For any desired saving choose the exponent in the preceding bound sufficiently large. The second term integrates to (2/eta)Y^(-eta/2), negligible against fixed powers of L.

Furthermore
  integral_1^infty F_N(t) dt/t = S(N).
Proof: for real z>0,
  sum_e f_N(e)e^(-z)= z integral_1^infty F_N(t)t^(-z-1)dt
  = zeta(1+z)^(-1) sum_h g_N(h)h^(-z).
Here e^(-z) denotes the integer e raised to the power -z. The integrable bound just proved permits dominated convergence after dividing by z and taking z down to 0. The absolutely convergent product for sum g_N at zero has factors (1-1/q)^(-1) for q|N and (1-1/(q-1))/(1-1/q)=1-1/(q-1)^2 otherwise; the pole of zeta contributes exactly 1. Since 2|N, the product is S(N). In particular
  sum_{e<=Y,(e,N)=1} (mu(e)/phi(e)) log(Y/e)
  = integral_1^Y F_N(t)dt/t = S(N)+O_A(L^(-A)).
Also S(N)<<1+ell by Mertens and the elementary bound N/phi(N)<<1+ell (or by splitting the prime divisors at L^2).

## 2. Invert the full coefficient sum

For squarefree m, lambda(m)=sum_{d|m}mu(m/d)K_D(d). Factoring phi on coprime factors gives the exact finite identity
  M(X,N):=sum_{m<=X,(m,N)=1}lambda(m)/phi(m)
  =sum_{d<=X, d squarefree,(d,N)=1} K_D(d)/phi(d) F_{dN}(X/d).
Only squarefree d,e with gcd(d,e)=1 occur, which is exactly the condition in F_{dN}. Since N is even, d is odd and dN<=16P^2.

For d<=X/Y, section 1 gives arbitrary log-saving; the total absolute harmonic weight is bounded by
  sum_{d<=X,squarefree} |K_D(d)|/phi(d)
   <= prod_{q<=X}(1+8/(q-1)) << L^8,
using |K_D|<=8^omega and Mertens. Thus this part is O_A(L^(-A)). We now evaluate the remaining d in the near-top window X/Y<d<=X. Its logarithmic length is L^(1/10), not a fixed proportion of log P.

## 3. Unconditional harmonic composite estimate in the near-top window

We prove
  sum_{X/Y<d<=X,d squarefree,composite,odd} |K_D(d)|/d
    <<_B L^(-7/5)(1+ell)^C_s,
where C_s is a fixed constant (potentially large), s=200. No progression count or full-composite transfer is involved. The same estimate with 1/phi(d) in place of 1/d costs only another factor O(1+ell). Partition the window into O(1+L^(1/10)) dyadic intervals (M,2M], with M>=P^(0.99)/2 eventually. Restrict to the window when needed, even if a dyadic interval extends beyond it. Let R=floor(30 ell), y=exp(L^(19/20)), Z=P^(1/(3R)), T=1+B ell+L^(1/10). Uniformly in the window |log D-(1/2)log d|<<_B T.

(i) If omega(d)>R, since d is squarefree the dyadic harmonic sum of 8^omega(d) is bounded by 2^(-R) times the harmonic sum of 16^omega(d), which is O(2^(-R)L^15)=O(L^(-5.7)). The elementary mean-value estimate follows by expanding 16^omega as the divisor sum of mu^2*15^omega (here the product is pointwise). More generally sum_{n<=x}c^omega(n)<<_c x(log(2x))^(c-1).

(ii) If at least s distinct prime factors are <=y, split the squarefree-divisor sum defining W_{D,s} into subsets of s selected primes and all other subsets. The s-fold difference of t_+^s with increments log q_j has absolute value <=s! prod log q_j. Therefore |K_D(d)|<<_s 8^omega(d)L^(-s/20)=O_s(8^omega(d)L^(-10)). Its dyadic harmonic sum is O(L^(-3)) by the mean-value estimate for 8^omega. This argument applies even if omega(d)>s.

(iii) On the rest omega(d)<=R and the number of primes <=y is <s. We use the elementary restricted harmonic bound, for c=4,8,
  sum_{k squarefree: all prime factors<=4P, #{q|k:q<=y}<s} c^omega(k)/k
      <<_s (1+ell)^(s-1) L^(c/20).
The bound remains true without the squarefree requirement by harmless Euler factors, but we only need squarefree k. It follows by expanding the finitely many small-prime choices, using sum_{q<=y}1/q=O(1+ell), and the Euler product on primes >y, whose reciprocal sum is (1/20)ell+O(1) by Mertens. We will also use the Chebyshev bound
  sum_{v prime, Z<=v<=4P, v in interval of multiplicative ratio <=exp(V)} 1/v
       << R(1+V)/L.
This is obtained by covering with O(1+V) dyadic intervals and summing using pi(t)<<t/log t.

If omega(d) is odd and d composite, omega(d)>=3. Pairing divisors with their complements at sqrt(d) gives J_{sqrt(d)}(d)=0, where J_x(d)=sum_{h|d}mu(h)(log x-log h)_+ (the full sum equals Lambda(d)=0). J_x is 2^omega-Lipschitz as a function of log x. Consequently |K_D(d)|<<_B (T/L)8^omega(d). Choose a largest prime v|d and put d=kv; v>=M^(1/R)>Z for large P. For each fixed k, the allowed v in (M/k,2M/k] with v>=Z contribute reciprocal sum O(R/L). The sum of 8^omega(k)/k over k is bounded by (iii). Thus the weighted dyadic sum is
  <<_B (T/L)(R/L) (1+ell)^(s-1)L^(8/20).

If omega(d) is even, complementary divisors give U_{sqrt(d)}(d)=0. Hence |U_D(d)| is bounded by the number of divisors h|d in
  D exp(-C_B T) <= h <= D exp(C_B T).
For each such h, both h and d/h exceed P^(1/3) eventually and each has at most R prime factors. Write h=uc, d/h=vf with u and v largest primes >=Z. Squarefreeness ensures u,v distinct and all chosen factors coprime as originally assigned. The product of the two W weights has magnitude <=4^omega(d)<=16*4^omega(c)*4^omega(f). For fixed c,f, sum over u in the indicated multiplicative window divided by c (and u>=Z), costing O_B(R(1+T)/L); for each u, v lies in the dyadic interval determined by M<ucvf<=2M (and v>=Z), costing O(R/L). Applying (iii) to c and f separately after dropping the remaining restrictions on the nonnegative upper bound yields
  <<_B R^2(1+T)/L^2 *(1+ell)^(2(s-1))*L^(8/20).
Both estimates are O_B(L^(-3/2)(1+ell)^C_s) because T=O_B(L^(1/10)). Multiplying by O(L^(1/10)) dyadic intervals proves the claimed harmonic estimate. Cases (i) and (ii) are smaller.

By section 1, |F_{dN}(X/d)|<< (1+ell)^C; since d/phi(d)<<1+ell uniformly, the total near-top composite contribution to M(X,N) is O_B(L^(-5/4)) after absorbing fixed powers of ell. This is the key independent arithmetic estimate.

## 4. Evaluate prime d in the near-top window

Such d satisfies d>D and K_D(d)=1. Also d>Y and X/d<=Y for sufficiently large P, so F_{dN}(X/d)=F_N(X/d) for prime d (d does not divide any e<=Y). Interchanging the finite sums gives
  sum_{e<=Y,(e,N)=1} mu(e)/phi(e)
      * sum_{X/Y<r<=X/e, r prime,(r,N)=1} 1/(r-1).
All excluded prime divisors r|N in this range are O(1) in number, and their individual weights O(Y/X) negligible. The classical prime number theorem with logarithmic savings and partial summation yield, uniformly for e<=Y,
  inner sum = log( log(X/e) / log(X/Y) ) + O_A(L^(-A)).
Replacing 1/(r-1) by 1/r has an exponentially small error, since the primes here have size >=X/Y=P^(1-o(1)). Both endpoints are comparable on the logarithmic scale even when they are nearly equal.

Let V=log Y=L^(1/10), H=log X=L+O(1). Uniformly for 0<=log e<=V,
  log((H-log e)/(H-V)) = (V-log e)/H + O(V^2/H^2)
by Taylor's theorem. The absolute reciprocal mu-weight sum for e<=Y is O(log Y)=O(L^(1/10)), via prod_{q<=Y}(1+1/(q-1)). Thus the Taylor error costs O(L^(-17/10)), and the PNT errors are arbitrarily small. Using section 1,
  prime contribution = (1/log X) sum_{e<=Y,(e,N)=1} mu(e)/phi(e) log(Y/e)
                      +O(L^(-17/10))
                     = S(N)/log X+O(L^(-17/10)).
Combined with sections 2 and 3 this establishes M(X,N)=S(N)/log X+O_B(L^(-5/4)). Finally sum_{m<=D,(m,N)=1} lambda(m)/phi(m)=F_N(D)=O_A(L^(-A)) by section 1, because lambda=mu there. Subtract to prove the stated signed-tail evaluation.

## 5. Consequence for the actual Goldbach count, conditional on auditing the earlier transfer

Let I={odd primes i<=P:gcd(i,N)=1}, B_m=#{i in I:i=N mod m}, G(P,N)=#{i in I:N-i prime}. Define the remaining signed discrepancy
  Delta(P,N)=sum_{D<m<=N-3,(m,N)=1}lambda(m)[B_m-pi(P)/phi(m)].
Combining the earlier proposed full-composite transfer with the new arithmetic lemma and PNT, using log X=L+O(1), S(N)<<1+ell, yields
  G(P,N)= S(N) P/L^2 + Delta(P,N) + O_B(P/L^(9/4)).
In particular the arithmetic main term is strictly positive, not a heuristic assumption about signs of lambda. By the preceding Maynard-sector note, the sector F(P) of suitably factorizable moduli up to P^0.5009 contributes O_A(P/L^A) to Delta, so it may be removed from the discrepancy. The remaining moduli are not controlled by that theorem.

For N=3p+3 with P the next prime after p, 6|N for odd p; hence S(N)>=4 C2 =~2.640647. It now suffices to prove a one-sided bound
  Delta(P,3p+3) >= -(4 C2-epsilon) P/L^2
for some fixed epsilon>0 and all sufficiently large prime p. This is weaker than proving a full Goldbach asymptotic (which would require Delta=o(P/L^2)). No such uniform one-sided estimate is established here. In particular the evaluation of M(X,N) must not be confused with replacing the actual B_m by their expected values: doing so throughout the entire modulus range is precisely the unsupported step. The finite threshold would remain to be certified even if the discrepancy estimate were proved.

## Status

The independent arithmetic model lemma and the uniform sign margin are the new contribution. The constants/exponents are convenient rather than optimized and the asymptotic threshold may be huge. The classical PNT/zero-free-region, Mertens and elementary Chebyshev inputs are stated above. No GRH or EH is used. Proof on paper, not formally verified in Lean or independently refereed; literature novelty not established. Previous results are not overwritten. Main branch untouched.
