# Mur II: complete terminal t>.99998 band by a small-cofactor two-root sieve

- Author/lane: ChatGPT sieve specialist; PI Idriss Olivier Bado. Date: 31 Dec 2026 UTC.
- Base: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint e4f868e51999e15965ff50ebe29dc9e3b71d59c6 at cycle start; same lane d2c88c53418babdad31b948deb2822c00fd79c1d.
- Task: Mur II terminal high-factor band, product-ceiling complement.
- Status: proved elementary partial bound below; combined terminal band inherits d2c88c5 pending independent referee. Not global, not effective.
- Assumptions: PNT; Mertens product formula, F. Mertens, Ein Beitrag zur analytischen Zahlentheorie, J. reine angew. Math. 78 (1874), 46–62, DOI 10.1515/crll.1874.78.46; statement and derivation rechecked in Imperial analytic number theory Lecture 14 p.1, https://www.ma.ic.ac.uk/~bin06/M34PM16-Analytic-Number-Theory/2014/m3pm16l14.pdf. Selberg identity derived below. No conditional D, F, GM or Hughes input.

## Statement
Let P→infinity through primes, N even, m=pi(P)-1, K=log_P N in [5/3,1.68]. For genuine unordered primes q<r<=P dividing N-ell, ell odd prime<=P, set u=log_P q, t=log_P r, s=u+t. The portion t>.99998, s>K-1/3000 has pointwise normalized incidence mass

    J_small/m <= 1/55000 + o(1) = .000018181818...+o(1).

Its log-weighted mass is <=K/55000+o(1). Together with d2c88c5 on u>=.5625, s<=K-1/3000, covers entire terminal t>.99998 and u>=.5625 with mass <=.000692 (K<=1.68), <=.000570 (K<=1.667), and weighted <=.001162 and <=.000951 respectively, plus o(1). These combined bounds inherit the previous analytic proof pending audit.

## Proof or derivation
Let delta=1/3000, epsilon=.00002, W=P^delta, z=P^.159, w=P^.053=z^(1/3), L=log P. Write N-ell=q r v; then v<W. For fixed q,v put D=qv. The admissible interval for r is the intersection of (P^(1-epsilon),P] and [(N-P)/D,(N-3)/D], length <=P/D. Discard ell<=z (O(z) incidences since q exceeds P^.66 and r>P^.99998), ell|N (O(log P) incidences), hence assume (D,N)=1, because a prime dividing (D,N) divides ell. Each removed row has bounded number of target pairs, so these counts are negligible compared to m.

**Two-root Selberg square.** The forbidden residues for r and N-D r mod p number nu(p)=1 if p|ND, else 2. In particular nu(2)=1. Define g(p)=nu(p)/p, h(p)=g(p)/(1-g(p)), multiplicatively on squarefree integers. For squarefree d the CRT counts bad residues in interval I by |I|g(d)+O(nu(d)). For weights lambda_d supported on squarefree d<=z, lambda_1=1, the square of their sum over d with all primes bad at r majorizes the surviving r indicator. Set G(z)=sum_(j<=z squarefree)h(j), y_j=mu(j)h(j)/G(z) there and zero otherwise. Invert y_j=sum_(d:j|d)lambda_d g(d) by Mobius. Then lambda_1=1, |lambda_d g(d)|<=h(d)G(z/d)/G(z)<=h(d) and |lambda_d|<=prod_(p|d)(1-g(p))^(-1)=P^o(1) uniformly. The exact quadratic form is
    sum_(a,b) lambda_a lambda_b g([a,b]) = sum_j h(j)^(-1)y_j^2 = 1/G(z),
using 1/g((a,b))=sum_(j|(a,b))h(j)^(-1). Total rounding error O(z^2 P^o(1)) as nu([a,b]) and lambda's are P^o(1).
 
Restrict G(z) to divisors of prod_(p<=w)p. Normalize h-weight of these divisors: inclusion probability independently equals g(p). Expected log divisor <=2 sum_(p<=w)log p/p=(2/3+o(1))log z by PNT. Markov gives probability divisor<=z >=1/3-o(1). Hence G(z)>=(1/3-o(1))prod_(p<=w)(1-g(p))^(-1), uniformly in N,D. Relative to (1-1/p)^(-2), each factor is >=1 for p not dividing ND and equals (1-1/p) for p|ND. By Mertens,
    1/G(z) <= (3+o(1))e^(-2gamma)/(.053 L)^2 * prod_(p<=w,p|ND)(1-1/p)^(-1)
           <= 360/L^2 * prod_(p<=w,p|ND)(1-1/p)^(-1)
for large P, since gamma>.55 from H_20-log21>.553, exp(1.1)>3, and 1/.053^2<356. Both genuine primes exceed z and survive. Thus count at fixed (q,v) <=360 P/(D L^2) prod_(p<=w,p|ND)(1-1/p)^(-1)+O(P^(.318+o(1))). Number of possible (q,v) <=P^(.68002+o(1)), since D<=N/P^(1-epsilon) and each D has P^o(1) factorizations. Total sieve errors O(P^(.99802+o(1)))=o(m).

**Uniform cancellation in v of all N singular factors.** For each v<=W, the possible q satisfy (N-P)/(P v)<=q<=N/(P^(1-epsilon)v). Lower endpoint >=P^(.66633...-o(1))>P^.66>w. Thus q contributes no local factors at p<=w. PNT harmonic summation gives sum_(q possible prime)1/q <=epsilon/.66+o(1) uniformly in v,N, since log endpoint ratio epsilon L+o(1) and log lower endpoint >=.66L.

Because (v,N)=1 and all prime divisors of v<=W<w, remaining local-factor sum is
    S=prod_(p<=w,p|N)(1-1/p)^(-1) * sum_(v<=W,(v,N)=1) [1/v]prod_(p|v)(1-1/p)^(-1).
Extend the nonnegative sum to the full Euler product over p<=W,p not dividing N:
    prod (1+p/(p-1)^2) = prod (1-1/p)^(-1) prod (1+1/[p(p-1)]).
Second product <=e since log(1+x)<=x and sum_(n>=2)1/[n(n-1)]=1. The first equals full product over p<=W times prod_(p<=W,p|N)(1-1/p), exactly canceling N factors up to W. Remaining factors for W<p<=w,p|N yield 1+o(1) uniformly (omega(N)=O(L), W=P^delta). Hence Mertens gives S<=(e^(gamma+1)+o(1))log W<=5 delta L eventually, since gamma<.603 from H_20-log20<.603 and e^1.603<5. This cancellation uses summing admissible v, not a supremum bound on the singular series. Combining with q sum and m~P/L gives J_small/m<=360*5*delta*epsilon/.66+o(1)=1/55000+o(1). Weight s<=K on actual pairs, proving log bound.

## First unsupported estimate / gaps, quantitative gain and next action
The tiny-cofactor bound itself requires only elementary displayed arguments, PNT and Mertens. Entire terminal estimate pending independent audit of d2c88c5. Majority of high-log mass still at t<=.99998: no license to claim J_global<.149 or weighted <7/6. The small companion constants are rational: .68002+.318=.99802<1; 352/523125 + 1/55000 < .000692, multiplied by 1.68 <.001162; 1000192/1812877875 + 1/55000 <.000570, multiplied by 1.667 <.000951. This genuinely fills previously omitted s>K-1/3000 sector of terminal band. Next: min-combine with established pointwise high-log bounds and adapt two-root sieve to wider t range with smaller z. No paid invocations, reruns, main/workflow modifications, or Lean executable.
