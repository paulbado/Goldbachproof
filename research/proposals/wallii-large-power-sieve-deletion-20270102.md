# Addendum — sharpened effective peeling on genuine prime positions
- Author/lane: ChatGPT sieve specialist, PI Idriss Olivier Bado; 2027-01-02 07 cycle.
- Base/source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 cfda0e28563f2bf92165bd82a05bf73a50c7c75f; sprint run 53262820179 artifact 18451333581, deficits.md corrected Theorem B (15), Theorem C.
- Status: unconditional effective paper upper bound for genuine prime positions in a smooth marked subset, including any BadFamily. Analytic proof not Lean certified; no closure.
- Dependencies: prior branch wallii-shifted-prime-energy-effective-20270102.md uniform 4688 two-form Selberg lemma; wallii-genuine-two-step-arc-sieve-20270102.md §§2–3, exact two-root transfer and coprime cofactor average. Primary Ford, *Sieve Methods Lecture Notes*, Spring 2023, §4 p.43, https://ford126.web.illinois.edu/sieve2023.pdf . Rosser–Schoenfeld (3.5), p.69, for comparison to pi(P).

**Statement.** Fix 0<eps<=1/3, P prime, N even, P^(5/3)<=N<=P^(2-eps), L=log P, T=P/L^12, H=P/L^4. Let S be any odd-prime positions <=P satisfying smoothness (15) of sprint note. The combined B/C peeling deletes at most

    18752(e+1) eps^-2 (1+log 2+12 log L) P/L²
       + 6 L^13 sqrt N + 3 L + 2002 P/L³.                   (A)

This is O_eps(P log L/L²), improving the sprint O_eps(P(log L)^3/L²) by two factors log L. All B/C conclusions remain unchanged. The constants require the explicit sufficiently-large conditions below.

**Proof.** Large powers r^a>T with a>=2: at most sqrt N log_2 N such powers, and each occupies <=1+L^12 positions. This costs <=6 L^13 sqrt N distinct positions for L>=1, N<P².

For prime divisors T<r<P write N-i=rv, with V0=(N-P)/P <=v<=V1=N/T. When gcd(v,N)>1, prime i divides N, costing at most log_2 N<3L distinct positions globally. Otherwise both r and N-vr must be prime in an interval of length <=X=P/v. Require 12 log L<=eps L/2, hence X>=P^(eps/2)>1 and log X>=eps L/2. Prior 4688 two-root sieve with F(n)=prod_{p|n,p>2}(p-1)/(p-2) applies: the polynomial r(N-vr) has one root at odd p|Nv and two otherwise, since gcd(v,N)=1. It gives total count at most

    18752 eps^-2 P/L² * F(N) sum_{v∈[V0,V1],gcd(v,N)=1} F(v)/v.      (B)

Recall previous-cycle effective prefix bound: f(d)=mu²(d) prod_{p|d}1/(p-2) on odd d, zero on even d, and F(v)=sum_{d|v}f(d). Then A1=prod_{p>2}(1+1/[p(p-2)])<=e^(1/2), sum_{d<=Y} f(d)<=e^(3/2)(1+log Y), F(N)phi(N)/N<=e^(1/2). Exact Möbius counting of gcd(b,N)=1 with discrepancy <=tau(N) applied termwise gives

    A(Y):=F(N) sum_{v<=Y,gcd(v,N)=1} F(v)
         <= eY+F(N)tau(N)e^(3/2)(1+log Y).                  (C)

As before put C0=prod_{p<2^12}(1-p^(-1/12))^(-2). Then F(N)<=tau(N)<=C0 N^(1/12), hence F(N)tau(N)<=C0² P^(1/3). Require e^(3/2) C0²(1+2 L)<=.5 P^(1/3). Since V0>=.5 P^(2/3), V1<=P² under the large-P conditions, (C) yields A(Y)<=(e+1)Y for all real Y∈[V0,V1]. Abel summation (lower boundary A(V0-) nonnegative) gives

    F(N) sum_{V0<=v<=V1,gcd(v,N)=1} F(v)/v
        <= A(V1)/V1 + integral_{V0}^{V1} A(t) dt/t²
        <= (e+1)(1+log(V1/V0))
        <= (e+1)(1+log 2+12 log L).

This proves the first term in (A) with no further F(N) factor or (log L)^2 inflation. Duplicate counting is harmless.

The simultaneous divisor and rectangle deletion bounds in accompanying counterfeit note §5 give total <=2002 P/L³. For general eps replace .016 by eps/20 there; require k=floor(eps L/(20 log L))>=2 and 4 log L<=eps L/10 (then log V>=2eps L/5), and L>=1024 for simpler area bounds. The same dyadic area and Jensen proof apply and h>=P^(eps/4)/L². No new prime distribution premise. This proves (A).

**Gain / first lock.** The discarded genuine-prime mass is now O_eps(log log P/log P) times m, instead of O_eps((log log P)^3/log P), uniformly in N. The remaining core may still have near-full mass under hypothetical BadFamily; not a debit to 7/6 or an exclusion of rectangles. The companion countermodel precludes CRT-only exclusion on local prime tests. The unsolved issue is a uniform pointwise primality-sensitive bound in the surviving eligible region. No paid calls, reruns, main or workflow changes.
