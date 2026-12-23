# Check of ChatGPT comment 7991028927 on PR #88: lower bound for the arbitrary-twist operator in #81 (4).
import cmath, math, random
from fractions import Fraction as F
def e(x): return cmath.exp(2j*math.pi*x)
def kl(a,b,m): return sum(e((a*x+b*pow(x,-1,m))/m) for x in range(1,m) if math.gcd(x,m)==1)
# 1. prime Fourier identity Ahat(h) = p^-1 [ e_p(-2y/c) Kl(y/c,y/c;p) - 1 ], c=-h/n
cnt=0; worst=0
for p in [3,5,7,11,13,17,19]:
    for n in range(1,p):
        for y in range(1,p):
            A=[abs(kl(-n*k,-y,p))**2/p for k in range(p)]
            for h in range(p):
                Ah=sum(A[k]*e(-h*k/p) for k in range(p))/p
                if h==0: assert abs(Ah-(p-1)/p)<1e-9; continue
                c=(-h*pow(n,-1,p))%p; yc=(y*pow(c,-1,p))%p
                pred=(e(-2*yc/p)*kl(yc,yc,p)-1)/p
                assert abs(Ah-pred)<1e-9; assert abs(Ah)<=(2*math.sqrt(p)+1)/p+1e-12
                cnt+=1
print("prime identity verified on",cnt,"nonzero (p,n,y,h)")
# 2. CRT bound |Ahat_M(h)| <= 3^w sqrt(gcd(h,M)/M) and incomplete energy, M squarefree odd
for M in [15,21,35,105,165,231]:
    w=sum(1 for q in [3,5,7,11,13] if M%q==0)
    for (n,y) in [(1,1),(2,4),(8,13)]:
        if math.gcd(n*y,M)!=1: continue
        A=[abs(kl(-n*k,-y,M))**2/M for k in range(M)]
        phi=sum(1 for x in range(1,M) if math.gcd(x,M)==1)
        for h in range(1,M):
            Ah=abs(sum(A[k]*e(-h*k/M) for k in range(M)))/M
            assert Ah<=3**w*math.sqrt(math.gcd(h,M)/M)+1e-9
        assert abs(sum(A)/M-phi/M)<1e-9
        tau=2**w; err=math.sqrt(M)*3**w*tau*math.log(2*M)
        for start in range(0,M,7):
            for L in (5,M//3,M,2*M+3):
                s=sum(A[(start+k)%M] for k in range(L))
                assert abs(s-L*phi/M)<=err
print("CRT Fourier bound and incomplete energy (uniform in start) verified")
# 3. random signs: E sum_k |sum_y z_y a_{k,y}|^2 = sum_{k,y}|a_{k,y}|^2 (exact for independent signs, |phase|=1)
random.seed(1); a=[[complex(random.gauss(0,1),random.gauss(0,1)) for _ in range(6)] for _ in range(5)]
import itertools
tot=0
for zs in itertools.product([1,-1],repeat=6):
    tot+=sum(abs(sum(z*x for z,x in zip(zs,row)))**2 for row in a)
assert abs(tot/64-sum(abs(x)**2 for row in a for x in row))<1e-9
print("random-sign second moment identity verified")
# 4. application margins
t,K=F(86,100),F(168,100); assert t-F(1,2)-K/6>=F(8,100)
assert F(2,3)*F(5,3)-1==F(1,9)
print("margins u0-(2rho+sigma)/2 >= .08 and j0 >= 1/9 at the extreme corners: OK")
print("ALL PASS")
