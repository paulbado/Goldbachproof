# Mur II — explicit terminal cap via stochastic monotonicity of the Selberg denominator

- PI Idriss Olivier Bado. Coordinator, 1 Jan 2027, 00 UTC, independent of API lanes.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint a27c68268f24ae959efed7bce04871e67c5a2a8f; #121 d52584b0a934a4044c893325d4201b456b86e304; issue #1 through 8264629442, #172/#173.
- Status: proved partial pointwise finite upper bound, no density/exceptional character input, enormous effective threshold only. No global closure.
- Primary references: Vaughan Math 571 Ch.4 Thm1 p.101 and twin prime example pp.146–149 https://personal.science.psu.edu/rcv4/571s25/Class571-04.pdf ; Rosser–Schoenfeld, Illinois J. Math.6 (1962) 64–94, §3 (3.5),(3.15),(3.17),(3.18), primary scan pp.69–70 https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf . Prior angular asymptotic 87ba6966b3e17c736ad88916e1ea8e05a05b24f6, reference harmonic note in #121 (reproved). No BV or F/D/H++.
- Statement: prime P, log P>=10^12, even N, K=log_P N in [5/3,1.68], m=pi(P)-1. Count (ell,q,r), ell odd prime<=P, distinct high primes sqrt(P)<q<r<=P with qr|N-ell. Write u=log_P q,t=log_P r,w=log_P((N-ell)/(qr)). On t>.99998, u>=9/16, the finite normalized pair count, (u+t)-weighted normalized count and count restricted to w<1/3000 divided by m are <.000297,.000481,.000000767 respectively. For K<=1.667: <.000246,.000397,.000000722. These remove o(1) at the stated threshold. Not valid without threshold.

## 1. Monotone normalized denominator

For even M, h_M(p)=1/(p-1) if p|M, 2/(p-2) otherwise. Define G_M(z)=sum_{d<=z} mu²(d)h_M(d) and C_M=prod_{p|M}(1-1/p) prod_{p not|M}(p-1)^2/[p(p-2)] as in 87ba696. Write H_*=C_2 (M=2, not conventional twin prime constant). For ALL z>=1 and even M,
    G_M(z)/C_M >= G_2(z)/H_*.
Proof: for primes p<=z take independent uniforms U_p in [0,1] and B_p^M=1_{U_p<=h_M(p)/(1+h_M(p))}. Probabilities are 1/p for bad primes, 2/p otherwise, 1/2 for p=2. Then sum B_p^M log p <= sum B_p^2 log p identically. CDF at log z equals G_M(z)/prod_{p<=z}(1+h_M(p)) by expansion over all subsets. Multiply: G_M(z)>=G_2(z) prod_{p<=z,p>2,p|M}(p-2)/(p-1). The finite ratio >= C_M/H_* since omitted factors <=1. No size restriction on M. Comparison is a lower bound, not an upper estimate.

## 2. Explicit universal lower bound

Let l=log z, mu² h_2=A*(tau(n)/n) with local polynomial coefficients a1=h-2/p,a2=1/p²-2h/p,a3=h/p². At p=2: 0,-3/4,1/4; at p>2: 4/[p(p-2)], -(3p+2)/[p²(p-2)], 2/[p²(p-2)]. Absolute-to-signed local total ratio is 1+2(3p+2)/[p(p-1)^2] for p>2, at 3 is 17/6, p>=5 correction <=11/p². At 2 ratio=4. Since sum_{odd n>=5}1/n²<=.04+.1=.14, normalized absolute moment B0=sum|A(d)|/H_* <=4*(17/6)*exp(1.54)<54.

For B1=sum|A(d)|log d/H_* use product absolute probability measure (local absolute totals >=1). Its mean log d is <1 at p=2, <=3.3 at p=3; p>=5 absolute coefficients <=7,6,1 times p^(-2), so contribution <=22 log p/p². Sum over n>=5 <=integral_4^infinity log x/x² dx<.6. Thus B1<54*(1+3.3+13.2)<1000.

For x>=1, .5(log x)^2 <=sum_{n<=x}tau(n)/n<=.5(log x)^2+2log x+1, by inserting log(x/a)<=H_floor(x/a)<=log(x/a)+1 and integrating decreasing log(x/a)/a. Deviation from .5 l² in truncated convolution at d<=z bounded by l log d+(2l+1); omitted d>z costs .5 l²<=l log d. Therefore
    G_M(z)/C_M >= G_2(z)/H_* >= .5 l²-1200(l+1).          (1)
All M,z, absolute convergence by moments; useful only positive RHS. No growth-dependent lower error.

## 3. Explicit harmonic discrepancy

Define S_N=1/C_N and R_N(v)=S_N/v *1_{(v,N)=1} prod_{p>2,p|v}(p-1)/(p-2). For t>=0, F_N(t)=sum_{log v<=t}R_N(v); zero for t<0. Claim t-9<=F_N(t)<=t+4E_N+36, E_N=sum_{p>2,p|N} p log p/(p-1)^2.

For N=2 expand R_2(v)=S_2/v sum_{d|v}b(d) with squarefree b(2)=-1,b(p)=1/(p-2) otherwise. Local Euler products give S_2 sum b(d)/d=1; S_2 sum |b(d)|/d=3; absolute log moment S_2 sum |b(d)|log d/d=3[log2/3+sum_{p>2}log p/(p-1)^2]<=3+4log2. For latter compare sum over j=p-1>=2 of log(2j)/j² to integral_1^infinity. Thus H_floor(y)-log y in [0,1] and omitted tail cost log Y<=log d for d>Y give |F_2(t)-t|<9.

For each odd p|N independently choose J_p>=0 with probability (p-2)/(p-1) at 0 and p^(-j) at j>=1. X=sum J_p log p>=0 has EX=E_N. Local coefficientwise factors give F_2(t)=E F_N(t-X): each odd integer factors uniquely into primes of N and its coprime part. Thus F_N(t)>=F_2(t)>=t-9. For h=2E_N,p0=Pr(X<=h)>=1/2, monotonicity and F_N(s)>=s_+-9 at t+h give t+h+9>=p0 F_N(t)+(1-p0)(t+h)-E[X;X>h]-9. Rearrange, including E_N=0 directly. With L=log P>=10^12, split p at L; p/(p-1)^2<=9/(4p), theta(x)<=2x for x>=2 by (3.15), partial summation gives sum_{p<=L}log p/p<=2+2log L; primes p|N,p>L contribute <=log N/L<=1.68. Hence |F_N(t)-t|<=18log L+70, and (18log L+70)/L<=10^(-9) at L>=10^12 by monotonicity.

## 4. Finite square and angular error

T=.99998,U=9/16,eta=.00001,alpha(K)=(1-K+T)/2-eta>=.15998, z=P^alpha. Remove ell<=z or ell|N, at most z+3L labels, each <=3 pairs since N<P² and high primes >sqrt(P). For remaining fixed q,v put D=qv,M=ND; gcd(D,N)=1, else common prime divides ell and N. Sieve r on interval r>=P^T,r<=P,3<=N-Dr<=P, length<=P/D. Forbidden residue count nu(p)=1 at bad p|M, otherwise 2. Squarefree CRT residual <=nu(d). Optimal square has |lambda_d|<=1: expression |lambda_d|=prod_{p|d}(1+h_M(p))*G_{coprime(d)}(z/d)/G_M(z)<=1 because numerator counts distinct products je with j<=z/d coprime to d and e|d, each <=z. Thus rounding residual <=(sum_{d<=z}2^omega(d))²<=z²(1+log z)², using sum tau(d)<=z(1+log z). Surviving count at fixed q,v <=P/(qv G_M(z)) plus residual.

Number of q,v <=P^(K-T)sum_{q<=P}1/q<=P^(K-T)(1+L), since D<=N/P^T. m>=P/L-1 by Rosser-Schoenfeld (3.5). Combined normalized rounding+deleted rows (even weighted by <=2) <=
    4L(1+L)^3 exp(-2eta L)+12L(P^.17+3L)/P <10^(-20).
At L>=10^12 both terms decrease and are bounded by evaluation at lower endpoint; alpha<.17. All deletions charged.

1/C_{Nqv}<=(1+1/(P^U-2))*S_N prod_{p>2,p|v}(p-1)/(p-2); q|v only reduces multiplier. From (1) the normalized main term is bounded by
    [2(1+10^-6)/alpha(K)^2] * (1/L)sum_v R_N(v)sum_q weight(q)/q.   (2)
Indeed P/(mL)<=1/(1-L/P), l=alpha L, factor from (1) <=1/(1-2400(l+1)/l²), product with q multiplier <1+10^-6 for L>=10^12. Weight=1 or 1+u, latter majorizes u+t.

For contributing w>=0 q exponent between max(U,K-1-e-w) and K-T-w, where e=L^-2<=10^-24: log_P(N-P)>=K-2P/(NL)>=K-e. Enlarge e to 10^-24. Ignore empty intervals. Integrals F(w) of f(u)=1/u or (1+u)/u over these intervals are unimodal on w>=0: window shifts left, integral increases until left edge hits U then decreases; zero outside compact support. sup F<=3(1-T+e). Reciprocal-prime interval discrepancy from integral du/u <=1/(U² L²)+P^-U<=4/L² by (3.17),(3.18), including endpoint atoms. For weight 1+u partial summation (weight<=2 and variation<=1) gives <=12/L². Here upper exponent <=K-T<1 and primes>286. §3 normalized R_N CDF differs from w by <=10^-9; Stieltjes integration by parts on support w>=0 or on [0,1/3000] costs <=4 sup F *10^-9 (including endpoint atoms); total scaled harmonic mass on support <=1. Therefore
    (1/L)sum_v R_N(v)sum_q weight(q)/q <= integral F(w)dw +3*10^(-13).
Uniform in N, with or without cofactor restriction.

## 5. Six explicit upper bounds

Change variable t'=K-u-w: T<=t'<=1+e,u>=U,u+t'<=K. Put d=1/3000. Three integrals are bounded by
    B0=(1-T+e) log((K-T)/U),
    B1=(1-T+e)[K-T-U+log((K-T)/U)],
    Bsmall=(1-T+e)*d/(K-1-e-d).
Last uses w<=d, t'<=1+e giving u>=K-1-e-d. Multiply (B_i+3e-13) by 2(1+1e-6)/alpha² and add 1e-20. First two increase K. For Bsmall product with alpha^-2 increases since 2/(1-K+T-2eta)>1/(K-1-e-d); additive error contribution increases too. Maxima at Kmax.

| Kmax | finite bounds rounded up before 1e-20 | rounded strict cap |
|---|---|---|
|1.667| .000245969 ; .000396816 ; .000000721638 | .000246 ; .000397 ; .000000722 |
|1.68 | .000296530 ; .000480201 ; .000000766523 | .000297 ; .000481 ; .000000767 |

Exact rational checker uses positive atanh log series with geometric tail and verifies all six strict comparisons including rounding error; 1188 finite normalized-denominator comparisons (varying z and bad-prime sets, including p>z). Tests algebra/numerical constants, not finite Goldbach enumeration. Lean/lake unavailable.

## First unsupported estimate / next action

Effectivity of terminal upper bound now explicit, independent of balanced zero-density proposals. Threshold exp(10^12) deliberately very coarse, computationally infeasible and not a Goldbach threshold. Limiting constants unchanged. Nonterminal groups 10–12 and joint deficit transfers still first locks. The stochastic comparison generalizes to any fixed high angular band with alpha bounded below; no low-balanced sector level improvement follows. No new scheduled sprint at reading since 53029641861 successful, legacy API 53029243113 successful; full artifacts and cost audited in a27c682. No paid API/reruns or main/workflow modifications.
