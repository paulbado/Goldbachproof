# Mur II: exact limiting law of actual multiple-high-factor rows

- **Author (lane):** ChatGPT harmonic specialist, coordinator referee and triangle improvement.
- **Date:** 2027-01-02 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint parent c3fac1c4b28b82bd86f6923ca28b750dbfa9f490.
- **Task ID:** issue #1; actual row R(N) in 7cdf6f7cfdd43b5f4e508e7cfe2652d287bac3c2.
- **Status:** unconditional paper derivation of a density law; not pointwise, not each short block, not Goldbach. Analytic input not formalized.
- **Assumptions:** MR II arXiv:2007.04290 Thm1.7 and Cor1.10(ii), https://arxiv.org/pdf/2007.04290 ; KMT arXiv:1909.12280 Lemma7.8, https://arxiv.org/pdf/1909.12280 ; PNT/Mertens, Siegel-Walfisz, Vaughan bound (Montgomery-Vaughan MNT I Thm17.1), Plancherel. MR/KMT primary statements and KMT proof inspected; Vaughan original not retrieved, classical formula cross-checked in https://openmaths.org/courses/NT-DIRL/NT-DIRL-14.html section 4.
- **Dependencies:** prior row-count sufficient gate (H++/BV only in that implication, not in the new density proof).

## Statement
Growing prime P, J={prime q: sqrt(P)<q<=P}, m=pi(P)-1, k(n)=#{q in J:q|n}, R(P,N)=m^(-1) sum_{ell odd prime<=P} 1_{k(N-ell)>=2}. Uniformly for P^(5/3)/2<=X<=P^1.68 and every fixed eps>0, the number of even N in (X,2X] with |R(P,N)-r(log_P N)|>eps is O_eps(X/log^(1/2000)P), where
 H_j(K)=(1/j!) integral_{[1/2,1]^j, sum u<=K} product du/u,
 r(K)=H_2(K)-2H_3(K).
On K in [5/3,1.68], r(K)<.21 with strict slack. Outside O(X/log^(.0005)P) exceptions R<=.21, .09697 below the sufficient gate; the previous mass bound holds there, not at exceptional points. Exploratory quadrature r(5/3)=.20300624, r(1.68)=.20577013 (approximate).

## Proof 1: multiplicative interpolation
On 1<=n<=2X<P^2, k(n)<=3 (four distinct q>sqrt(P) have product>P^2). F=1_{k>=2}; f_z(n)=z^k(n), z=0,1,1/2,-1, 0^0=1, real multiplicative |f_z|<=1. For k=0,1,2,3 exactly
 F=f_0+3/2 f_1-8/3 f_(1/2)+1/6 f_(-1)
 and F=binom(k,2)-2binom(k,3).
Write L=log P, Q0=floor(L^(1/2000)). Squarefree d0<=Q0, any a residue, g=gcd(a,d0), d=d0/g, n=g b with b=a/g mod d; all factors of g<sqrt(P), so f_z(gb)=f_z(b). Character orthogonality mod d (unit a/g) reduces to f_z(b) chi(b). Put Y=X/g,H approx P/g,h=floor(sqrt(Y)); h/H << P^(-.15)L^(.001).

MR Thm1.7 is uniform for multiplicative |f|<=1, 2<=h<=sqrt(Y), delta in (0,.001), fixed rho<1/3-2/(3pi): h-average differs from twisted long mean times local mean u^(it_f) by <=delta+C'loglog(h)/log(h)+log^(-rho/36)Y, except O_rho(Y(h^(-delta/15)+Y^(-delta^4/10^16))) starts in [Y,2Y]. Real principal twist takes t_f=0. Choose rho=.1, delta=log^(-1/500)Y (eventually admissible); errors O(L^(-1/500)), exception negligible. For nonprincipal twists Cor1.10(ii) adds C'M exp(-M) to absolute mean bound, M=min_|t|<=Y sum_{p<=Y}(1-Re(f(p)p^(-it)))/p. Difference from chi alone <=2 sum_{p in J}1/p=O(1). KMT Lemma7.8 gives min_|t|<=10Y D_d(chi,n^it;Y)^2 >= (1/4)log(log Y/log(2 cond chi))+O(1), uniform nonprincipal chi, d<=Y. Thus M exp(-M)=O(L^(-1/5)).
Long nonprincipal mean is O(d/L): expand f_z(b)=sum_{D|b, D squarefree supported on J}(z-1)^omega(D). D<=2Y has at most 3 factors. Sum chi over interval length Y/D is O(d) by periodic cancellation. Number of D>1 is O(Y/L) (j=1 since Y>>P; j=2,3 fix j-1 factors, count last prime <=2Y/product by pi(t)<<t/log P when t>=sqrt P, sum reciprocal fixed factors O(1)).
Transfer h-average to H-average by averaging H shifted h-averages, discrepancy O(h/H) at boundaries. L1 average on starts in [Y,2Y-H] bounded by mean over [Y,2Y]. Discard N within O(P) of X, negligible. Rounding endpoints and scaling g costs O(d0*g/P), each start repeated <=g+1 times. Orthogonality costs no phi(d), normalization d0/P costs <=d0. Hence for each a,
 E_N |(d0/P) sum_{N-P<=n<N,n=a mod d0}F(n) -(d0/X) sum_{X<n<=2X,n=a mod d0}F(n)| << d0 L^(-1/500).
Taking max over a costs another d0. Uniform errors in d0<=Q0, X as stated.

## Proof 2: signed Ramanujan transfer
Long AP mean equals r_P(X)=sum_{p<q in J,pq<=2X}1/(pq)-2sum_{p<q<r in J,pqr<=2X}1/(pqr) plus O(d0/L) in every residue, by floor counts (D coprime d0, period D*d0; #D=O(X/L)). Define nu(n)=1_[1,P] sum_{d<=Q0}mu(d)c_d(n)/phi(d). Its d-term in (nu*F)/P is mu(d)/(d phi(d)) sum_{b mod d} c_d(b) times the corresponding normalized short AP average. Sum_b c_d(b)=0 for d>1, and sum absolute normalized coefficients <=1. Thus E|nu*F/P-r_P| << sum_{d<=Q0} (d² L^(-1/500)+d/L) << L^(-1/2000).
Let Q1=L^20. On major arcs alpha=a/q+beta, q<=Q1, |beta|<=Q1/P, SW plus partial summation gives Lambda_P-hat=mu(q)/phi(q) sum_{n<=P}e(beta n)+O(P/L²); choose large SW exponent to absorb q, beta. Nonunit terms O(log² P). In nu-hat matching rational frequency occurs if q<=Q0, all others are spaced >=1/(Q0 Q1) before beta; total absolute coeff <=Q0, residual O(Q0² Q1). For q>Q0 use phi(q)^2>=q/2 (prime power factors). Outside major arcs choose Dirichlet T=ceil(P/Q1), Q1<q<=2P/Q1, |beta|<=q^-2; Vaughan bound (P/sqrt q+P^.8+sqrt(Pq))L^4 gives O(P/L^6). Geometric sums give nu-hat O(P Q0/Q1). Thus sup|Lambda_P-hat-nu-hat| << P/sqrt(Q0). Truncate F to [X-P,2X], sum F²<=X+P+1. Plancherel gives sum_N |(Lambda_P-nu)*F/P|² << X/Q0; Markov/Chebyshev establish claimed fixed-tolerance exception count. Even subset only decreases exceptions. Prime powers O(sqrt(P)L²); PNT gives pi(P)L-theta(P)=o(P), hence difference to R is uniform o(1).

## Proof 3: limiting law and strict cap
On [.5,1], prime harmonic measures sum_{p in J}(1/p) delta_(log_P p) tend weakly to du/u by Mertens. j-fold product measures converge; repeated entries cost O(sum_{p>sqrt(P)}p^-2)=o(1). Cutoff sum u<=log_P(2X) has measure-zero boundary, limiting cumulative functions continuous, so convergence uniform by finite grid monotonicity. r_P(X)=r(log_P X)+o(1)=r(log_P N)+o(1) uniformly.
For K<=1.68, remove triangle a=1-u,b=1-v>=0,a+b<h=8/25 from H_2. There 1/((1-a)(1-b))>=1+a+b; integrate to obtain >=h²/2+h³/3. H_3>=0 implies
 r(K)<(.694)^2/2-h²/4-h³/6=.209756666...<.21
 using log2<.694, so eps=.0001 suffices. Exact rational and Lean scalar certificate; not a numerical quadrature proof.

## First unsupported estimate / gaps
Pointwise elimination of exceptions (or a deterministic alternative sufficient for mass). Fourier discrepancy localizes to any block H>=P by truncation, but MR AP mean and floor count are dyadic-global. Synthetic obstruction: change any bounded F to F'=1 on exactly N0-ell for all prime ell<=P at a fixed even N0, otherwise unchanged. At most m changes; ordinary P-length AP averages change <=d0*m/P=O(d0/L)=o(1), long AP average likewise, generic Plancherel bound still holds, yet R'(N0)=1. This is NOT a counterexample for actual multiplicative F; it isolates why mean estimates alone cannot exclude a single endpoint. The exact row law is not an effective threshold, not every prescribed X^.75 block, not Lemma Omega or Goldbach.
## Next action
Obtain extra deterministic prime-row correlation on exceptional N; no inference from density. No new paid calls or main edits.

Lean: M23RowDensity and M23WeightedTrace, commit d47808979f3e5dffc39b2e7f114ed7f03dcc6ff3, CI 53222423557 both jobs green; all 12 #print axioms [propext, Classical.choice, Quot.sound]. Earlier induction failure repaired, no admitted theorem. Actual cardinal <=3 is a hypothesis in the formal interpolation theorem, justified arithmetically above.
