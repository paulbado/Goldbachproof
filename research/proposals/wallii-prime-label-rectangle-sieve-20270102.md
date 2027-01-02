# Mur II — full-band genuine prime-label cofactor rectangles
- **Author (lane):** ChatGPT sieve specialist, PI Idriss Olivier Bado.
- **Date/source:** 2027-01-02 UTC, PR121 7adcb2a8e52bcdaf23af43b725db8ba55c81870c and companion completed two-form sieve note.
- **Base commit (main):** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** unconditional paper proof, not Lean-verified. Further log saving on genuine prime labels; not a pointwise saturation contradiction.
- **Dependency:** elementary Selberg algebra as in companion note, Kevin Ford, Sieve Methods Lecture Notes §4 p.43 https://ford126.web.illinois.edu/sieve2023.pdf#page=43. No black-box distribution theorem.

For prime P≥67, even P^(5/3)≤N≤P^(2−ε), 0<ε≤1/3, A={N−ell: ell odd prime≤P}, count ordered quadruples (r,s,x,y) with r,s distinct odd primes, x,y distinct positive integers, rx,sx,ry,sy all in A. Then

    C_PR ≪_ε (N/φ(N))^4 P³/(N log^5 P).

Explicit constants below. This does not count rectangles whose r or s is composite.

## Uniform triple-prime sieve
For distinct positive integers x,y, interval length L≤X, X>1, require u,N−xu,N−yu all positive primes. Define H(n)=∏_{p|n,p>3}(p−2)/(p−3) and F3=H(N)^2 H(x)H(y)H(|x−y|). The count is ≤6,000,000 F3 X/log³X.

Use identical Selberg weights, diagonalization, CRT remainder and |λ_d|≤1 from the companion two-root proof, now primes p>3 up to z=X^(1/4). If N−xu or N−yu is identically zero mod a sieve prime, its output must equal that prime; at most two u survive. Otherwise ν(p)∈{1,2,3}, since u provides one root. For p|N, at most two roots are lost from three distinct generic roots; H(N)^2 pays for them. If p∤N, root u=0 is distinct from both other roots; a zero coefficient x or y removes one root, each; otherwise coincidence of the other roots forces p|x−y, losing one root. This justifies F3: changing ν=3 to ν=2 costs ratio (p−2)/(p−3); ν=1 costs (p−1)/(p−3)≤[(p−2)/(p−3)]².

For G=∑_{d≤z}1/k(d) over supported squarefree d, choose v=z^(1/12). As in companion proof, weight by ∏ν(p)/(p−ν(p)) over p≤v. Expected log d≤3∑ log p/p≤6 log v=(1/2)log z; hence half mass retained. Euler product lower bound by ∏_{p≤v}(1−1/p)^−3, omitting p=2,3 costs at most 27; F3 controls remaining factors. Therefore

    G ≥ log³ v/(54 F3) = log³ z/(93312 F3).

Main term X/G≤5,971,968 F3 X/log³X. Error ≤(∑_{d≤z}τ_3(d))²≤z²(1+log z)^4 by elementary triple-divisor summation. At most 3z small prime outputs (each affine function injective). After multiplying by t³/X, t=log X, errors bound is e^(−t/2)t³(1+t/4)^4+3t³e^(−3t/4)<1200 by expanding and maximizing separately (sum <1187). Thus the finite bound holds.

## Full-band count
Use F(n)=∏_{p|n,p>2}(p−1)/(p−2) and Cε=18752/ε² from the companion two-form sieve. Let C3ε=48,000,000/ε³ from the triple sieve on X≥P^(ε/2). Define A3=∏_{p>2}(1+(F(p)^3−1)/p)≤e^(7/2), A6H=∏_{p>3}(1+(H(p)^6−1)/p)≤e^(63·13/36). Positive divisor expansion gives ∑_{n≤Y}F(n)^3≤A3 Y and ∑_{n≤Y}H(n)^6≤A6H Y. The second bound uses (1+u)^6−1≤63u for 0≤u≤1 and ∑_{n≥5}1/[n(n−3)]=(1/3)(1/2+1/3+1/4)=13/36.

Case I: M=max(r,s)≤sqrt N. Set d=|r−s|, T≤M<2T dyadic, D=floor(2PT/(N−P)). By rectangle geometry X=P/M≥P^(ε/2), 1≤d≤D, M≥(N−P)/P. Apply two-root sieve to N−rx,N−sx and square; r,s odd prime implies F(r),F(s)≤2. Hence each ordered pair (r,s) contributes ≤16 Cε² F(N)^2 F(d)^2 P²/(T² log^4P). Fix d and count both M,M−d prime on [T,2T): companion sieve algebra applies with ν=2 except p|d where ν=1, loss F(d), and injective affine forms. Since T≥P^(2/3)/4, log T≥(1/3)log P for P≥64. Thus ≤4688 F(d)T/log²T ≤42192 F(d)T/log²P. Two orderings and ∑_{d≤D}F(d)^3≤A3 D yield dyad cost

    64·42192 Cε² A3 F(N)^2 P³/[(N−P)log^6P].

Case II: M>sqrt N. Then max(x,y)=C≤N/M<sqrt N, since all four products <N. Fix x,y, d=|x−y|≥1; their geometry gives d≤PC/(N−P) and intersection interval for both r,s of length X=P/C≥P^(ε/2). On dyad T≤C<2T apply triple-prime sieve and square

    C3ε H(N)^2 H(x)H(y)H(d) P/(T log³P).

With D as above, Hölder gives ∑_{T≤C<2T,1≤d≤D,d<C}H(C)^2H(C−d)^2H(d)^2≤2 A6H TD (sixth-power sums ≤2,2,1 times A6H TD). Two orderings x,y then give dyad cost

    8 C3ε² A6H H(N)^4 P³/[(N−P)log^6P].

Each case has at most 2 log P/log2 dyads. F(N)^2≤e(N/φ(N))², H(N)≤exp(13/18) N/φ(N) from local ratio (p−1)(p−2)/[p(p−3)]=1+2/[p(p−3)]. Since N−P≥N/2 and N/φ(N)≥1, explicit total constant is

    (4/log2) [64·42192 Cε² A3 e + 8 C3ε² A6H exp(26/9)].

No further numerical tests in this extension; companion sieve algebra did have exact tests. This is pointwise in N, finite, effective, constants huge. First remaining lock: a saturation-dependent lower bound exceeding the genuine rectangle upper bound, or complementary arithmetic constraints. At N≈P^(5/3), upper is still P^(4/3+o(1)), above linear row count. No Goldbach/Mur II closure, no paid API or workflow changes.
