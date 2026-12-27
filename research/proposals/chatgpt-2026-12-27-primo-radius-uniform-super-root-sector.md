# Uniform super-square-root sector and signed cancellation obstruction

27 December 2026. Continuation of commit 08af878 (full-composite transfer) on PR #138. We use Maynard's uniform-residue-class theorem to remove the prime-distribution error on a genuinely super-square-root sector of the signed tail. We also prove that large positive and negative contributions occur even inside this controlled sector. The pointwise Goldbach lower bound is NOT obtained. The consequences using the full-composite transfer inherit its pending independent audit.

## 1. Definitions and external input

P prime, 2P <= N <= 4P even, L=log P, ell=log L, D=floor(P^(1/2)/L^B), B sufficiently large fixed. Let I, U_D, W_{D,j}, K_D=U_D W_{D,1} W_{D,200}, lambda(m), B_m and G(P,N) be as in the preceding note:
  research/proposals/chatgpt-2026-12-27-primo-radius-smoothing-full-composite-transfer.md.
In particular lambda is squarefree-supported, |lambda(m)|<=7^omega(m), and
  G(P,N)=sum_{D<m<=N-3,(m,N)=1} lambda(m) B_m + O_B(P/L^(5/2)).

External input: James Maynard, Primes in arithmetic progressions to large moduli III: uniform residue classes, arXiv:2006.08250v1, Theorem 1.2, https://arxiv.org/pdf/2006.08250, pp. 3–4. For fixed 0<delta<1/1000, Q1 Q2 Q3=x^(1/2+delta),
  x^(40 delta) < Q2 < x^(1/20-7 delta),
  x^(1/10+12 delta)/Q2 < Q3 < x^(1/10-4 delta)/Q2^(3/5),
it bounds by O_{A,delta}(x/(log x)^A) the sum over q1<=Q1, q2<=Q2 of the supremum over primitive b modulo q1q2 of the sum over q3<=Q3 of the supremum over primitive a modulo q1q2q3 with a=b mod q1q2 of
  |pi(x;q1q2q3,a)-pi(x)/phi(q1q2q3)|.
Taking b=N mod q1q2 and a=N mod q1q2q3 for each tuple coprime to N therefore yields a bound independent of N, even though N is of size x. No fixed-small-residue theorem is invoked.

Choose either of the following admissible exponent triples (Qj=P^alpha_j):
  delta=0.0001, (alpha1,alpha2,alpha3)=(0.3961,0.0200,0.0840);
  delta=0.0009, (alpha1,alpha2,alpha3)=(0.3894,0.0400,0.0715).
For the second, 0.036<0.0400<0.0437 and
  0.0708<0.0715<0.0724.
The exponents sum to 0.5009. The first triple satisfies the inequalities as well. Below we use the stronger second choice.

## 2. Transfer of a complete selected sector beyond sqrt(P)

Let F(P) be the set of squarefree m>D admitting m=q1 q2 q3 with each qj<=P^alpha_j, with the second exponent triple. Thus m<=P^0.5009; some factors may be 1. Write F_N for those coprime to N. Define
  M_F(P,N)=sum_{m in F_N} lambda(m)/phi(m).
Then for every fixed A>0, uniformly for N in the entire band,
  sum_{m in F_N} lambda(m) B_m
  =pi(P) M_F(P,N)+O_{A,B}(P/L^A).

Proof: set E_m=|pi(P;m,N)-pi(P)/phi(m)| for gcd(m,N)=1. Every m in F_N has at least one admissible tuple, so Maynard gives sum_{m in F_N} E_m <<_{C} P/L^C for arbitrarily large fixed C. Brun–Titchmarsh gives E_m << P/(L phi(m)) uniformly since m<=P^0.5009. By Cauchy–Schwarz,
  sum_F |lambda(m)| E_m
  <= (sum_F E_m)^(1/2) (sum_F |lambda(m)|^2 E_m)^(1/2).
The second squared sum is << (P/L) prod_{q<=P}(1+49/(q-1)) << P L^48. Choosing C sufficiently large gives the desired logarithmic saving. The removal of i=2 and primes dividing N changes each progression count by <=1+omega(N)=O(L). Summing the weighted error costs at most O(L sum_{m<=P^0.5009} 7^omega(m))=O(P^0.5009 L^7), negligible for any fixed A (the mean bound follows from the nonnegative divisor expansion for 7^omega). This proves the transfer. The same proof applies to any subset of F_N.

Consequently the remaining problem may be written
  G(P,N)=pi(P) M_F(P,N)
        +sum_{D<m<=N-3,(m,N)=1,m notin F(P)} lambda(m) B_m
        +O_B(P/L^(5/2)).
Here the first sum is explicit purely arithmetic and the distribution error on F is removed. This does not establish positivity; M_F itself is signed, and the complementary sector includes moduli much larger than P^0.5009 and moduli lacking a suitable factorization.

## 3. Exact sign formula for minimal over-cutoff moduli

Call squarefree m minimal above D if m>D and every proper divisor t|m is <=D. Möbius inversion of K_D(n)=sum_{t|n}lambda(t) gives
  lambda(m)=mu(m)+K_D(m)
because U_D(t)=0 for every proper t>1 and K_D(1)=1.
For omega(m)>=2, the full sum sum_{d|m}mu(d) log(D/d) is zero. Omitting d=m therefore implies
  U_D(m)=-mu(m), W_{D,1}(m)=mu(m) t_m,
  t_m=log(m/D)/log D >0.
Hence the exact identity
  lambda(m)=mu(m)-t_m W_{D,200}(m).

For omega(m)<=200 the normalized W weight lies in [0,1]: it is an omega(m)-fold backward difference of x_+^200 at x=log D, divided by (log D)^200. For differences of order <=200, successive integration of the nonnegative derivative proves nonnegativity at every x. Each successive difference subtracts a nonnegative translate of the preceding one, so it is <= the preceding difference at the same x, and hence <=(log D)^200 before normalization. Thus for 2<=omega(m)<=200,
  if omega even: 1-t_m <=lambda(m)<=1;
  if omega odd: -1-t_m<=lambda(m)<=-1.
This sign formula is exact (not a distribution heuristic).

## 4. Two super-square-root sign blocks

All intervals below are exponent intervals: a prime r assigned (a,b] satisfies P^a<r<=P^b. Let the negative block consist of products of three primes drawn from the distinct intervals
  (0.3892,0.3894], (0.0398,0.0400], (0.0713,0.0715].
Let the positive block consist of products of four primes drawn from
  (0.1898,0.1900], (0.1992,0.1994], (0.0398,0.0400], (0.0713,0.0715].
In the positive block take q1 as the product of the first two primes; in the negative block take the first prime as q1. In both cases q2 and q3 are the primes in the last two intervals. All products have unique labeled decompositions by disjointness of intervals. Restrict to gcd(m,N)=1.

The negative block lies between P^0.5003 and P^0.5009, the positive block between P^0.5001 and P^0.5009. They lie in F(P). Every proper divisor is at most P^(0.5009-0.0398)=P^0.4611<D eventually. Hence they are minimal above cutoff. Uniformly for their m, t_m<=0.003 eventually, since t_m<=(0.0009 L+B log L+O(1))/(0.5L-B log L+O(1)). By section 3, lambda in the negative block is between -1.003 and -1, and lambda in the positive block is between 0.997 and 1.

For either block, Mertens' theorem for primes gives
  sum_{m in block,(m,N)=1} 1/phi(m) = prod_j log(b_j/a_j)+o(1)
uniformly in N. Indeed factor the sum into sums of 1/(r-1) over the specified prime intervals. Excluding primes dividing N removes O(1) primes from these intervals (each r>P^0.0398, N<=4P), each reciprocal weight o(1). The constants C_minus and C_plus, the two products of positive logarithms, are strictly positive. Apply section 2 to each separate block. It follows for sufficiently large P, uniformly in N,
  sum_{m in negative block,(m,N)=1} lambda(m) B_m <= -(C_minus/2) P/L,
  sum_{m in positive block,(m,N)=1} lambda(m) B_m >=  (C_plus/2) P/L.
(The factors 1/2 allow for PNT, Mertens and the arbitrarily small distribution error.)

## 5. Quantified cancellation on the full signed tail

Write S_+ as the sum of lambda(m) B_m over D<m<=N-3, gcd(m,N)=1, lambda(m)>0, and S_- as the sum of -lambda(m) B_m over the corresponding lambda(m)<0. Both are nonnegative. The two preceding blocks are contained in this range for large P. Thus unconditionally S_+,S_- >> P/L, with tiny but absolute positive constants.

On the other hand the preceding full-composite transfer gives S_+-S_-=G(P,N)+O_B(P/L^(5/2)). The ordinary two-linear-form upper bound sieve for primes i and N-i gives G(P,N)<<H(N)P/L^2 with H(N)=prod_{q>2,q|N}(q-1)/(q-2)<<1+ell. This is the k=1 case of the same sieve used in the preceding note, retaining log(P/k)=L rather than weakening it by R; see also Lichtman, Primes in arithmetic progressions to large moduli, and Goldbach beyond the square-root barrier, arXiv:2309.08522, https://arxiv.org/pdf/2309.08522, for Goldbach upper bounds. It follows, conditional only on the verification of the earlier full-composite transfer, that
  |S_+-S_-| <<_B P(1+ell)/L^2,
  S_+/S_-=1+O_B((1+ell)/L).
This exposes an intrinsic signed-cancellation scale for this method. A separate lower bound for the positive terms that merely matches P/L^2 is insufficient: the negative terms alone already have order at least P/L. Conversely the controlled sector can be evaluated by its signed arithmetic main term with negligible distribution error; it must not be discarded.

## 6. Applicability to N=3p+3

Take P the prime following p. For all sufficiently large odd p the band holds by PNT. N is divisible by six; the coprimality restriction removes 2 and 3 and any other prime factors of N. In the two blocks all factors are polynomially large, so removing the finitely many such prime divisors has uniformly negligible harmonic effect. Consequently both signed contributions persist specifically for N=3p+3. The factorization 3(p+1) does not by itself remove either block.

The next target is the signed contribution of the complementary factorization sector, jointly with M_F, not a lower bound on positive terms alone. The needed final bound is still S_+-S_- >= c P/L^2 uniformly (or any positive bound larger than the transfer error). Neither that bound nor a theorem for every prime p is obtained here. No assumption of GRH, EH, or a fixed-small-residue result has been used. The selected-sector transfer and sign-block lemmas have a complete paper argument using stated classical results; they have not been formalized in Lean. The numerical exponent choices are deliberate convenient choices, not an optimal level.
