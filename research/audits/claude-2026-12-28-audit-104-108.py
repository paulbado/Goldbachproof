"""Independent checks for PRs #104-#108 (Claude Code audit, 2026-12-28).

Run:  python3 -I claude-2026-12-28-audit-104-108.py [path/to/certificate-32-15.json.gz.b64]
Standard library only. Prints PASS/FAIL lines. Methods deliberately differ
from the authors' companions (triangular Bernstein instead of tensor
Bernstein, set-partition moments instead of the cumulant recurrence,
numerical integration of the exact regions instead of closed-form bounds,
falling factorials instead of binomials, a log-sieve instead of division).
"""
import sys, math, random, base64, gzip, json, pathlib
from fractions import Fraction as Fr
from math import log, comb, factorial, prod
from collections import Counter
from itertools import product as iproduct

RESULTS = []
def check(name, ok, info=""):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + ("  [" + info + "]" if info else ""))

GAMMA = 0.5772156649015329

# ---------------------------------------------------------------- #104
mon = [(0,0),(0,1),(0,2),(1,0),(1,1),(2,0),(2,1),(3,0),(4,0)]
coeffs = {
 "1.69":[".01422",".37993","-2.53649","-4.96331","31.05311","29.22653","-87.93033","-3.11109","-58.73943"],
 "1.71":[".0067",".23726","-2.09807","-4.4137","26.64764","22.00515","-68.178","6.64645","-50.62635"],
 "1.73":[".00122",".08169","-1.35795","-3.46766","20.1234","15.22356","-45.95332","6.44471","-30.37439"],
 "1.75":[".00035",".03374","-.79752","-2.44355","12.94564","9.87432","-25.03617","2.99897","-13.51583"]}
for k in coeffs:  # constant terms are negative in the certificate
    coeffs[k][0] = "-" + coeffs[k][0]

def set_partitions(n):
    if n == 0:
        yield []
        return
    for p in set_partitions(n-1):
        for i in range(len(p)):
            yield p[:i] + [p[i]+1] + p[i+1:]
        yield p + [1]

def moment(n, a, b):
    """E X^n for X = sum of a Poisson process with intensity dt/t on (a,b]:
    sum over set partitions of products of cumulants (b^k-a^k)/k."""
    return sum(prod((b**k - a**k)/k for k in blocks) for blocks in set_partitions(n))

def poly_eval(co, x, y):
    return sum(w * x**i * y**j for w,(i,j) in zip(co, mon))

def tri_bernstein(co, V, deg=4):
    """Bernstein coefficients of sum co*x^i*y^j on triangle V (barycentric)."""
    def mul(p, q):
        r = {}
        for a, ca in p.items():
            for b, cb in q.items():
                k = (a[0]+b[0], a[1]+b[1], a[2]+b[2]); r[k] = r.get(k, 0) + ca*cb
        return r
    Lx = {(1,0,0): V[0][0], (0,1,0): V[1][0], (0,0,1): V[2][0]}
    Ly = {(1,0,0): V[0][1], (0,1,0): V[1][1], (0,0,1): V[2][1]}
    L1 = {(1,0,0): Fr(1), (0,1,0): Fr(1), (0,0,1): Fr(1)}
    tot = {}
    for w,(i,j) in zip(co, mon):
        p = {(0,0,0): Fr(1)}
        for _ in range(i): p = mul(p, Lx)
        for _ in range(j): p = mul(p, Ly)
        for _ in range(deg-i-j): p = mul(p, L1)
        for k, c in p.items(): tot[k] = tot.get(k, 0) + w*c
    return [c * factorial(k[0])*factorial(k[1])*factorial(k[2]) / factorial(deg) for k, c in tot.items()]

def certify_tri(co, V, cap, depth=0, stats=None):
    if max(tri_bernstein(co, V)) <= cap:
        stats[0] += 1; return True
    if depth > 16 or any(poly_eval(co, *v) > cap for v in V):
        return False
    m01 = ((V[0][0]+V[1][0])/2, (V[0][1]+V[1][1])/2)
    m12 = ((V[1][0]+V[2][0])/2, (V[1][1]+V[2][1])/2)
    m02 = ((V[0][0]+V[2][0])/2, (V[0][1]+V[2][1])/2)
    return all(certify_tri(co, T, cap, depth+1, stats) for T in
               [(V[0],m01,m02),(m01,V[1],m12),(m02,m12,V[2]),(m01,m12,m02)])

v, g, h104 = Fr("0.1248"), Fr("0.2495"), Fr("0.99999")
mx = [moment(i, Fr(0), v) for i in range(5)]
my = [moment(j, v, g) for j in range(3)]
check("#104 E x^2 y = 1.5 v^2 (g-v)", mx[2]*my[1] == Fr(3,2)*v*v*(g-v))
check("#104 all moduli < P^.5", max(i*v + j*g for i,j in mon) < Fr(1,2),
      "max %.4f" % float(max(i*v+j*g for i,j in mon)))
smooth = Fr("0.099")**5 / prod(Fr("0.666") - i*Fr("0.099") for i in range(5))
check("#103/#104/#106 smooth-side constant < .000541", smooth < Fr("0.000541"), "%.7f" % float(smooth))
def Tstrip(B, h):
    return 8/h*(1/(1+h-B) - 1/(2-B))
def direct106(B, h, V=Fr("0.005")):
    r, v0 = 2*h-B, B-h
    charge = (log(0.5/float(r)) + 2*log(float(v0)/(1-float(v0))))/3
    return 1 - float(V) - float(Tstrip(B,h)) - float(smooth) - charge
lowers = {"1.69":".1168","1.71":".0786","1.73":".0463","1.75":".0220"}
claims = {"1.69":".1099","1.71":".0716","1.73":".0391","1.75":".0146"}
for Bs, row in coeffs.items():
    B = Fr(Bs); c = B - Fr(3,2)*h104
    co = [Fr(s) for s in row]; co[0] -= Fr("0.0008")
    E = sum(w*mx[i]*my[j] for w,(i,j) in zip(co, mon))
    st = [0]
    ok1 = certify_tri(co, ((Fr(0),Fr(0)),(c,Fr(0)),(Fr(0),c)), 0, 0, st)
    ok2 = certify_tri(co, ((c,Fr(0)),(B,Fr(0)),(Fr(0),B)), 1, 0, st) and \
          certify_tri(co, ((c,Fr(0)),(Fr(0),B),(Fr(0),c)), 1, 0, st)
    check("#104 B=%s triangular-Bernstein certificate F<=1_{x+y>c}" % Bs, ok1 and ok2, "%d leaf triangles" % st[0])
    T = Tstrip(B, h104)
    final = E - T - Fr("0.000541") - Fr("0.0005") - Fr("0.005")
    check("#104 B=%s moment E > %s and anchor bound > %s" % (Bs, lowers[Bs], claims[Bs]),
          E > Fr(lowers[Bs]) and final > Fr(claims[Bs]),
          "E=%.5f T=%.6f final=%.5f" % (float(E), float(T), float(final)))
    # Context: Poisson/Dickman model value of P(S_g > c) and the elementary #106 bound
    theta = float(c/g)
    model = 1 - theta*math.exp(-GAMMA) if theta <= 1 else None
    d106 = direct106(B, h104)
    print("   info B=%s: model P(S_g>c)=%s; #106-direct bound with h=.99999: %.4f vs #104 %s"
          % (Bs, "%.4f" % model if model else ">0.43", d106, claims[Bs]))
    check("#104 B=%s dominated by elementary #106 first-moment bound (same h)" % Bs,
          d106 > float(Fr(claims[Bs])), "%.4f > %s" % (d106, claims[Bs]))
# packing preconditions of #104 section 3
check("#104 K+g<2h, g<h/2 at B=1.75", Fr("1.75")+g < 2*h104 and g < h104/2)

# ---------------------------------------------------------------- #105
gg, cc = 0.2495, 0.251
def f2(s):
    return math.log((s-gg)/gg)/s if s > 2*gg else 0.0
def integ(fn, a, b, n=2000):
    hh = (b-a)/n
    return hh*sum(fn(a+(i+0.5)*hh) for i in range(n))
def I3_exact(w, n=300):
    # (1/6) int over t_i>=g, w-c<=t1+t2+t3<=w of prod 1/t_i
    tot = 0.0; lo = gg; hi = w - 2*gg
    if hi <= lo: return 0.0
    ht = (hi-lo)/n
    for i in range(n):
        t1 = lo + (i+0.5)*ht
        rem_hi = w - t1; rem_lo = w - cc - t1
        hu_hi = rem_hi - gg
        if hu_hi <= gg: continue
        hu = (hu_hi - gg)/n
        for k in range(n):
            t2 = gg + (k+0.5)*hu
            a3 = max(gg, rem_lo - t2); b3 = rem_hi - t2
            if b3 > a3: tot += ht*hu*math.log(b3/a3)/(t1*t2)
    return tot/6
worst_bound = 0; worst_true = 0
for i in range(133, 200):
    vv, bb = i/200, (i+1)/200
    one = math.log(vv/(vv-cc))
    two = integ(f2, bb-cc, bb)
    D = max(0, bb-3*gg)
    three = D**3/(36*gg**3)*(1/8 + (7/8)/(1+D/(2*gg)))
    four = max(0, bb-4*gg)**4/(576*gg**4)
    worst_bound = max(worst_bound, one+two+three+four)
for w in [0.67, 0.75, 0.80, 0.835, 0.84, 0.9, 0.95, 0.999]:
    true = math.log(w/(w-cc)) + integ(f2, w-cc, w) + I3_exact(w)
    worst_true = max(worst_true, true)
check("#105 cofactor complement bound < .574 on [.665,1] (cellwise, exact I2)",
      worst_bound < 0.574 - 1e-6, "max %.6f; true I1+I2+I3 at sample w <= %.4f" % (worst_bound, worst_true))
pairs_const = (1 - 0.574 - 0.000541)*math.log(0.999/0.751)
check("#105 pair constant > .1214", pairs_const > 0.1214, "%.6f" % pairs_const)
check("#105 uniqueness 2(.751)+.2503>7/4 ; witness mass .601*5/3>1 ; 1%% deduction",
      2*0.751+0.2503 > 1.75 and 0.601*5/3 > 1 and 0.121 > 0.110 + 0.01*1.01)
# relative error in the transfer: L^(5/2) P / sqrt(X R) with R = P^2 L^12 / X  ->  L^(5/2-6)
check("#105 transfer error exponent of L is negative", 2.5 - 6 < 0, "L^-3.5")
def sieve(n):
    s = bytearray([1])*(n+1); s[0:2] = b"\x00\x00"
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return s
def isprime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
P, p, N = 1000003, 999983, 10000829994
prev_ok = isprime(P) and isprime(p) and not any(isprime(x) for x in range(p+1, P))
ax = [177533, 177539, 56327, 56329]
labs = sorted(N - q*y for q in ax[:2] for y in ax[2:])
check("#105 finite example: previous prime, residues, 4 prime labels",
      prev_ok and N % p == 11 and N % P == 799994 and all(isprime(l) and l <= P for l in labs),
      str(labs))
S = sieve(P); lg = [0.0]*(P+1)
for r in range(2, P+1):
    if not S[r]: continue
    rk = r
    while rk <= N:
        start = N % rk          # l == N (mod r^k)
        for l in range(start, P+1, rk): lg[l] += math.log(r)
        rk *= r
Vc = sum(1 for l in range(3, P+1, 2) if S[l] and lg[l] < math.log(N-l) - 1e-7)
check("#105 finite example witness count by log-sieve = 45287", Vc == 45287, "V=%d, VL/P=%.4f" % (Vc, Vc*math.log(P)/P))

# ---------------------------------------------------------------- #106
def tri_integral(B, h, tmin, n=1500):
    """int over t<=u<=z, t+u>h, t+u+z<=B, t>tmin of dt du dz/(tuz)."""
    tot = 0.0; lo = max(tmin, 2*h-B); hi = B/3
    ht = (hi-lo)/n
    for i in range(n):
        t = lo + (i+0.5)*ht
        ulo = max(t, h-t); uhi = (B-t)/2
        if uhi <= ulo: continue
        hu = (uhi-ulo)/200
        for k in range(200):
            u = ulo + (k+0.5)*hu
            tot += ht*hu*math.log((B-t-u)/u)/(t*u)
    return tot
h6 = Fr("0.999999")
table = [("1.667",".395",".951"),("1.67",".383",".930"),("1.69",".301",".789"),
         ("1.71",".215",".640"),("12/7",".196",".607"),("1.73",".125",".481")]
for Bs, bs, es in table:
    B = Fr(Bs); r = 2*h6-B; a = B - Fr(4,3) + Fr("0.00001")
    direct = direct106(B, h6)
    s = B - Fr(3,2)*h6
    verts = [(h6/2,)*3, (B/3,)*3, (h6/2,h6/2,B-h6), (2*h6-B,B-h6,B-h6)]
    Dvert = float(s**3/(9*(2-B))*sum(1/prod(q) for q in verts))
    Dnum = 4/(2-float(B))*tri_integral(float(B), float(h6), 0.0)
    Dnum_a = 4/(2-float(B))*tri_integral(float(B), float(h6), float(a))
    ext = 1 - 0.005 - float(Tstrip(B,h6)) - float(smooth) - math.log(float(a/r)) - Dvert
    check("#106 B=%s direct > %s, extended > %s, vertex bound >= true integral" % (Bs, bs, es),
          direct > float(Fr(bs)) and ext > float(Fr(es)) and Dvert >= Dnum,
          "direct %.4f ext %.4f D_vert %.5f D_num %.5f (with t>a: %.5f)" % (direct, ext, Dvert, Dnum, Dnum_a))
# exact real packing tests (integer units of 1e-6)
def packable(items, cap, tot):
    sums = {0}
    for x in items: sums |= {s+x for s in sums}
    return any(tot-cap <= s <= cap for s in sums)
rng = random.Random(20261228)
Bi, hi_ = 1667000, 999999; ri, vi = 2*hi_-Bi, Bi-hi_; ai = Bi - 1333333 + 10
bad = 0; viol1 = viol2 = 0
for _ in range(60000):
    k = rng.randint(3, 9)
    tot = rng.randint(1600000, Bi)
    cuts = sorted(rng.sample(range(1, tot), k-1))
    items = [b-a for a,b in zip([0]+cuts, cuts+[tot])]
    if rng.random() < 0.5:  # bias toward medium items
        items = [rng.randint(ri-2000, vi+2000) for _ in range(rng.randint(3,5))]
        tot = sum(items)
        if tot > Bi: continue
    if max(items) > hi_ or packable(items, hi_, tot): continue
    bad += 1
    med = [x for x in items if ri < x < vi]
    if len(med) < 3: viol1 += 1
    if not any(ri < x <= ai for x in items):
        big = sorted([x for x in items if x > ai], reverse=True)
        z_, u_, t_ = big[0], big[1], big[2]
        if not (t_ + u_ > hi_ and t_+u_+z_ <= tot): viol2 += 1
check("#106 packing lemma: failure => 3 items in (r,v0); and => region (1)",
      bad > 100 and viol1 == 0 and viol2 == 0, "%d unpackable samples" % bad)
check("#106 five items .34 do not pack into .999999", not packable([340000]*5, 999999, 1700000))

# ---------------------------------------------------------------- #107
B7, b7, e7 = 1.667, 0.9975, 0.0023
r7, v7, s7 = 2*b7-B7, B7-b7, 0.499-e7
T0 = (8/b7)*integ(lambda u: 1/(1-u)**2, B7-1, B7-b7, 20000)
C0 = (integ(lambda t: 1/t, r7, s7, 20000) + integ(lambda t: 2/(t*(1-e7-t)), s7, v7, 20000))/3
check("#107 T0 < .182181, C0 < .620452, total loss < .953 (numerical quadrature)",
      T0 < 0.182181 and C0 < 0.620452 and T0+C0+0.15 < 0.953,
      "T0=%.6f C0=%.6f total=%.6f" % (T0, C0, T0+C0+0.15))
check("#107 side constants: 5/3-b>.669, 5/3-b-e-.002>.66, .04e>=.00009, 1728=27*64, b+T0<4/3, .099/.84<.13",
      5/3-b7 > 0.669 and 5/3-b7-e7-0.002 > 0.66 and 0.04*e7 >= 0.00009 and 27*64 == 1728
      and b7+T0 < 1.18 < 0.8*5/3 and 0.099/0.84 < 0.13)
ok = True
for _ in range(2000):
    Nn = 2*rng.randint(10**6, 10**7); x1,x2,y1,y2 = (rng.randint(2,3000) for _ in range(4))
    l = lambda x,y: Nn - x*y
    D_ = l(x1,y2)+l(x2,y1)-l(x1,y1)-l(x2,y2)
    ok &= D_ == (x2-x1)*(y2-y1) and (l(x1,y2)-l(x1,y1))*(l(x2,y1)-l(x1,y1)) == (Nn-l(x1,y1))*D_
check("#107 rectangle identities", ok)
# weighted singular-series identity  sum_{u<=t, d|u, (u,N)=1} S_N(u) ~ t/phi(d)
C2 = 0.66016181584686957
def Sfac(n):
    out = 1.0; m = n; q = 3
    if m % 2 == 0:
        while m % 2 == 0: m//=2
    while q*q <= m:
        if m % q == 0:
            out *= (q-1)/(q-2)
            while m % q == 0: m//=q
        q += 2
    if m > 2: out *= (m-1)/(m-2)
    return out
Nn = 2*3*5*7*11*13; d = 17*19; t = 400000
SN = Sfac(Nn)
# S_N(u) = 2 C2 prod_{p>2, p|Nu} (p-1)/(p-2): handle overlap by using rad(N*u)
tot = 0.0
for u in range(d, t+1, d):
    if math.gcd(u, Nn) != 1: continue
    tot += 2*C2*SN*Sfac(u)
phi_d = 16*18
check("#107 weighted mean of S_N(u) over d|u equals t/phi(d)", abs(tot/(t/phi_d) - 1) < 0.02,
      "ratio %.4f" % (tot/(t/phi_d)))

# ---------------------------------------------------------------- #108
def exp_dec(x, prec=60):
    from decimal import Decimal, getcontext
    getcontext().prec = prec
    X = Decimal(x.numerator)/Decimal(x.denominator); s = Decimal(1); term = Decimal(1)
    for k in range(1, 200):
        term = term*X/k; s += term
    return s
path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None
if path is None or not path.exists():
    check("#108 certificate path supplied", False, "pass the .json.gz.b64 path")
else:
    from decimal import Decimal
    data = json.loads(gzip.decompress(base64.b64decode(path.read_text())))
    n, m, Den = data["n"], data["m"], int(data["denominator"])
    ps = [(tuple(q), Counter(q), int(w)) for q, w in data["partitions"]]
    check("#108 support 1020, distinct, positive, sum n=32, parts<=19, weights sum to D",
          len(ps) == 1020 and len({q for q,_,_ in ps}) == 1020 and all(w > 0 for *_, w in ps)
          and all(sum(q) == 32 and max(q) <= 19 for q,_,_ in ps) and sum(w for *_, w in ps) == Den)
    # all multiplicity vectors a with sum j a_j <= 15, generated independently
    def vecs(s, maxpart):
        if s == 0: yield {}; return
        for j in range(min(s, maxpart), 0, -1):
            for rest in vecs(s-j, j):
                r = dict(rest); r[j] = r.get(j, 0) + 1; yield r
    def ff(x, k):
        return prod(range(x-k+1, x+1)) if k <= x else 0
    nid = 0; bad = 0
    for s in range(16):
        for a in vecs(s, s):
            lhs = sum(w*prod(ff(c[j], aj) for j, aj in a.items()) for _, c, w in ps)
            rhs = Fr(Den) / prod(Fr(j)**aj for j, aj in a.items())
            bad += lhs != rhs; nid += 1
    check("#108 all falling-factorial identities E prod (C_j)_a = prod j^-a, sum j a_j<=15",
          bad == 0 and nid == 684, "%d identities" % nid)
    # beyond the certified range: first failing order (information)
    fails16 = 0
    for a in vecs(16, 16):
        lhs = sum(w*prod(ff(c[j], aj) for j, aj in a.items()) for _, c, w in ps)
        fails16 += lhs != Fr(Den)/prod(Fr(j)**aj for j, aj in a.items())
    print("   info #108: identities at index 16 that fail: %d of 231" % fails16)
    Delta = Fr(5,96); beta = Fr(561459,1000000)*Delta; eps = Fr(1,100000)
    H = Fr(0); ends = [Decimal(beta.numerator)/Decimal(beta.denominator)]
    for j in range(1, 20):
        H += Fr(1, j); ends.append(ends[0]*exp_dec(H))
    D = lambda q: Decimal(q.numerator)/Decimal(q.denominator)
    okc = all(ends[j-1] + D(beta/2 + eps) < D(j*Delta) < ends[j] - D(eps) for j in range(1, 20))
    check("#108 log-cell containment x_{j-1}+beta/2+eps < j*Delta < x_j-eps, j<=19 (60-digit exp)", okc)
    # clean packing, large parts, central pair
    fail_clean = two = three = central = 0
    for q, c, w in ps:
        states = {(0, 0)}
        for j in q: states |= {(sa+j, sb+(j >= 3)) for sa, sb in states}
        nb = sum(j >= 3 for j in q)
        if not any(13 <= sa <= 19 for sa, _ in states): fail_clean = None; break
        if not any(13 <= sa <= 19 and 1 <= sb <= nb-1 for sa, sb in states): fail_clean += w
        big = sum(j >= 10 for j in q)
        two += w*(big == 2); three += w*(big >= 3)
        if c[12] >= 2: central += w
    check("#108 every partition packs (sides in [13,19]); clean fraction > .999982",
          fail_clean is not None and 1 - Fr(fail_clean, Den) > Fr("0.999982"),
          "%.7f" % float(1 - Fr(fail_clean, Den)))
    check("#108 P(two parts >1/2) > .47517, P(three) = 0",
          Fr(two, Den) > Fr("0.47517") and three == 0, "%.6f; two-12s mass %.6f" % (float(Fr(two,Den)), float(Fr(central,Den))))
    hm = Fr(5,3) - 9*Delta - beta - 32*eps
    check("#108 expected high mass lower bound > 7/6 and geometry margins",
          hm > Fr(7,6) and 10*Delta-beta/2-eps > Fr(1,2) and 9*Delta+eps < Fr(1,2)
          and 11*Delta+eps < Fr("0.615") and 13*Delta-beta/2-eps > Fr("0.635")
          and 12*Delta-beta/2+eps < Fr("0.615") and 19*Delta+32*eps < Fr("0.9998")
          and Fr(5,6)+beta/2+32*eps < Fr("0.9998") and 3*Delta-beta/2-eps > Fr("0.099"),
          "%.10f" % float(hm))
    # caps: my own rigorous lower bound for int 12/(t1..tr) over box ∩ {sum<=K},
    # using a refined sub-box Riemann lower sum (integrand bounded below by 12/prod(upper)).
    K = Fr(5,3)
    def simplex_box_vol(a, b, Kv):
        r = len(a); tot = Fr(0)
        for bits in iproduct((0,1), repeat=r):
            sgn = (-1)**sum(bits)
            x = Kv - sum(ai if bi == 0 else bj for ai, bj, bi in zip(a, b, bits))
            if x > 0: tot += sgn * x**r
        return tot / factorial(r)
    def cap_lower(a, b, sub=4):
        r = len(a); tot = Fr(0)
        grids = [[a[i] + (b[i]-a[i])*Fr(k, sub) for k in range(sub+1)] for i in range(r)]
        for idx in iproduct(range(sub), repeat=r):
            lo = [grids[i][idx[i]] for i in range(r)]; hi = [grids[i][idx[i]+1] for i in range(r)]
            vol = simplex_box_vol(lo, hi, K)
            if vol > 0: tot += 12*vol/prod(hi)
        return tot
    def rup(x): return Fr(math.ceil(x*10**12), 10**12)
    def rdn(x): return Fr(math.floor(x*10**12), 10**12)
    lo_cell = lambda j: rup(ends[j-1]); hi_cell = lambda j: rdn(ends[j])
    worst = {1: 0, 2: 0, 3: 0}; okcap = True; ncap = 0
    for j in range(1, 20):
        if j*Delta >= Fr(2,3):
            a_ = max(Fr(2,3), lo_cell(j)); b_ = min(Fr(1), hi_cell(j))
            # F(t)/t >= 1296/169 on [2/3,1]; integral lower bound
            cap = (b_-a_)*Fr(1296,169)
            mass = Fr(sum(w*c[j] for _, c, w in ps), Den)
            okcap &= mass <= cap; worst[1] = max(worst[1], mass/cap); ncap += 1
    from itertools import combinations_with_replacement as cwr
    for rr in (2, 3):
        for q in cwr(range(1, 20), rr):
            if min(q)*Delta <= Fr(1,2) or sum(q) > 32: continue
            a_ = [max(Fr(1,2), lo_cell(j)) for j in q]; b_ = [min(Fr(1), hi_cell(j)) for j in q]
            cq = Counter(q)
            cap = cap_lower(a_, b_, 4 if rr == 2 else 2) / prod(factorial(x) for x in cq.values())
            mass = Fr(sum(w*prod(comb(c[j], aj) for j, aj in cq.items()) for _, c, w in ps), Den)
            ncap += 1
            if cap == 0:
                okcap &= mass == 0
            else:
                okcap &= mass <= cap; worst[rr] = max(worst[rr], mass/cap)
    check("#108 F/AP2/AP3 caps on log cells (my refined lower bound for the cap integrals)",
          okcap and ncap == 54, "%d caps; peak ratios %.4f %.4f %.4f" % (ncap, worst[1], worst[2], worst[3]))

print("SUMMARY: %d PASS, %d FAIL" % (sum(RESULTS), len(RESULTS)-sum(RESULTS)))
