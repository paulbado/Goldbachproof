# Signed Type II — primitive cofactor covariance and the N-common divisor obstruction
- Author: ChatGPT harmonic/transfer, PI Idriss Olivier Bado, 2027-01-02 cycle21.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; research source PR121 3a8f96275981a9b48dd6ff72e4f7f5e2b23076d7.
- Task: issue #1; analytic sprint run 53340432659 §§12–13 eqs (46),(47),(50).
- Status: proved finite primitive-cofactor reduction and uniform asymptotic exceptional-set removal; counter-obstruction to fixed-polylog removal of the entire common gcd by bare counting. Not a Type II cancellation theorem or closure.
- Dependencies: wallii-transfer-cycle20-20270102.md (Cauchy energy, divisor fourth moments, exclusion of high primes dividing N), elementary gcd/CRT, Mertens. Primary: Tao, 254A Notes 1, theorem 15 and proof after (25), https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/ ; reciprocal-prime asymptotic reopened, not a distribution result. PNT for primorial size (or elementary Chebyshev upper bound with a smaller absolute cutoff).

## Statement
Use cycle20 dyads H>=Z, Z>=P^.0275/2, HZ<=P, N even in [P^(5/3),P^1.68], f(h,z)=1_(hz<=P) a_z B(N-hz)(F*(hz)-b*) after high primes dividing N are removed on both sides. Write L=1+log P, E=sum_h |sum_z f(h,z)|². Cycle20 gives an absolute fourth-moment bound sum_(h,z)|f|⁴ << HZ L^C for fixed C and permits any fixed log-saving exceptional contribution. Preserve all four signed terms and common truncations.

For h,z1≠z2 put g=gcd(h,N), h'=h/g, N'=N/g, c=gcd(N'-h'z1,N'-h'z2). The precise identity is

    gcd(N-hz1,N-hz2)=g c,
    c=gcd(N'-h'z1,|z1-z2|),  gcd(c,h')=1.                 (A)

In particular 1<=c<=Z, irrespective of N's factorization. For each fixed A>0 choose M>=C+2A+10, G=L^M, V=exp(M(log L)^2). The sum of all covariance terms with z1≠z2 and c>G or g>V, measured in absolute value of f(h,z1) conjugate(f(h,z2)), is O(HZ² L^-A), uniformly in N. Thus, together with cycle20, the residual signed covariance can be restricted to

    z1!=z2, gcd(z1,z2)<=G, c<=G, g<=V.                     (B)

If the longer variable h is the Lambda variable reduced to primes (cycle20), g=1 after deleting the O(1) possible h|N. Then the whole common gcd is <=G. Otherwise it is <=GV=P^{o(1)}, with the explicit quasi-polylog bound above. The N-common part must not simply be assumed fixed-polylog.

In the FF term write N-hz_i=A_i v_i, where A_i is the product of the two high primes for that incidence. The high prime pairs are disjoint by cycle20, and no high prime in either pair can divide both rows because q>sqrt P>=Z>=|z1-z2| and q does not divide N. In particular gcd(g,A_i)=1, and g divides both v_i. By (A),

    gcd(v1/g,v2/g)=c,   gcd(A1 v1/(gc), A2 v2/(gc))=1.    (C)

Let z0 be the unique residue modulo c with h'z0=N' mod c (c=1 allowed); z_i=z0+c t_i, nu=(N'-h'z0)/c integer. The exact primitive common-line problem is

    A_i u_i = nu-h't_i, u_i=v_i/(gc),
    gcd(A1 u1,A2 u2)=1, 0<|t1-t2|<=Z/c.                 (D)

After this normalization every residual pair of products in the FF term is coprime, not merely the four high primes. This isolates the common low-cofactor factor without assuming it absent. No positive-versus-negative term is dropped on retained entries.

## Proof of exceptional bounds
(A) follows after extracting g: gcd(N',h')=1 and hence gcd(N'-h'z1,h')=1; subtract the rows then cancel h'. For fixed h and d<=Z with d|c, gcd(d,h')=1 so both z_i lie in one residue class mod d. Their number is <=(Z/d+1)^2<=4Z²/d². Sum d>G to get O(HZ²/(G-1)). For g>V the number of h is <=H sum_(d|N,d>V) 1/d + tau(N) (count multiples in dyad). Set theta=1/log L, eventually <=1/4. Rankin yields

    sum_(d|N,d>V)1/d <= V^-theta prod_(p|N)(1-p^{-1+theta})^-1.

For p<=L² one has p^theta<=e²; for p>=2e² use -log(1-x)<=2x and Mertens to get a product O((log L)^15); finitely many small primes are bounded uniformly since theta<=1/4. For p>L² each term is O(L^-1.5) and there are O(L) primes dividing N, yielding a bounded product. Thus the tail is O(L^-M (log L)^15), and tau(N)=P^{o(1)} negligible versus H. Multiplying by O(Z²) gives the exceptional unweighted tuple count. Cauchy–Schwarz over tuples using cycle20 fourth moment gives weighted cost O(HZ² L^{C/2} [L^-M(log L)^15+P^{-.0275+o(1)}]^{1/2}), small as claimed. If h is prime and h|N then each such h>=P^.0275/2 and N<=P^1.68, so O(1); the same Cauchy argument removes them. Since c<=Z lacks shared high primes, (C) and (D) follow exactly. No ineffective limit in M: M fixed once A,C fixed.

## Precise negative result: cannot replace V by L^M by bare counting
For any fixed M>0 take fixed integer k>2M, primes S={L^.5<p<=L/10}, and choose N=2D ceil(P^(5/3)/(2D)), with D=prod_(p in S)p. PNT gives D<=P^.2 for large P; thus N is eligible and every p in S divides N. For h uniform in a dyad H>=P^.0275/2, let W(h) count the k-subsets of S all of whose primes divide h. Summing multiples of their products gives

    E_h W=(log 2)^k/k!+o(1),
    E_h W² <= C_k+o(1),
    C_k=sum_(j=0)^k (log 2)^(2k-j)/(j! (k-j)!²).

Indeed the reciprocal mass of S tends log 2 by theorem 15; repeated primes in the first ordered tuple are o(1) since max 1/p=o(1). In W² classify by overlap j, count reciprocal products of the union, and drop distinctness for upper bound. Total dyadic rounding O(L^(2k)/H)=o(1). Cauchy implies a fixed positive density >= (log 2)^(2k)/(8(k!)² C_k) of h with W>0. Every such h has gcd(h,N)>L^(k/2)>L^M. All z1,z2 then share this divisor in their two reflected values. This disproves any uniform O(H L^-A) estimate for the count of such h with A>0 at fixed M. It is a bare-counting obstruction, NOT a lower bound on actual FF incidences, nor does it say alpha_U(h) is nonzero there. In particular it does not refute signed Type II itself. In the orientation with h prime, the preceding g=1 deletion still works.

## First remaining lock
Bound the retained signed covariance of primitive common-line products (D), with gcd of normalized cofactors equal to one, not by separate upper bounds of FF, Fb, bF, bb. This reduction does not bound that residual or certify (46),(47). No Lean executable; finite diagnostic supplied separately. No paid calls or remote changes.
