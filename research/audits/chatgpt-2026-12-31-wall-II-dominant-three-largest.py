"""Exact disjoint three-largest canonical mark event.
Run beside only the Python standard library. Integer grid + exact log bounds.
No floating integration. Printed decimals are cosmetic.
"""
from fractions import Fraction as F
from math import floor
from itertools import combinations
K0,K1=F(5,3),F(42,25)
L=F('.682'); U=F('.99'); b0=L-F('.5'); W0=F('.01'); eps=F('.015')
lam=F('.1599')
Q=2000; SCALE=10**12
def ceil(x):return -floor(-x)

rec=[SCALE//(i+1) for i in range(Q)]
prefix=[0]
for a in rec:prefix.append(prefix[-1]+a)

def log_bounds(z):
    assert z>=1
    h=(z-1)/(z+1)
    a=2*sum(h**(2*i+1)/F(2*i+1) for i in range(30))
    return a,a+2*h**61/(F(61)*(1-h*h))

def union_weight(inters):
    # Returns sum rec[k] over union, exactly; avoid group-choice duplication
    if not inters:return 0,0
    inters.sort()
    l,h=inters[0]; out=0; n=0
    for a,b in inters[1:]:
        if a<=h+1:h=max(h,b)
        else:
            out+=prefix[h+1]-prefix[l]; n+=h-l+1
            l,h=a,b
    return out+prefix[h+1]-prefix[l], n+h-l+1

def mass(a,b):
    assert a>K1-F('.5')
    assert b-F('.5')<U
    assert min(b/2,b-L)+K0-b-W0<U
    both=a>=F('1.364')
    if both:assert a/2>=L
    # Mark cells [i/Q,(i+1)/Q] etc. Require for all points:
    # x+y+z>=b0, x+y+z<=K0-b-W0, x+y+2z>K1-a,
    # x+2y<=K1-a (disjoint from prior largest-pair class).
    min_sum=ceil(Q*b0)
    max_sum=floor(Q*(K0-b-W0))-3
    dom=floor(Q*(K1-a))+1
    nontwo=floor(Q*(K1-a))-3
    lo=ceil(Q*eps)
    hi=floor(Q*min(F('.5'),b0 if both else F('.5')))-1
    rlo=ceil(Q*(L-a/2)); qlo=ceil(Q*(2*L-a))
    rhi=floor(Q*(U-L)); qhi=floor(Q*(U-b/2))
    # Only one of q,r receives mark z; each of six nontrivial subsets
    # corresponds to a partition of the 3 distinct marks.
    split=[]
    for mask in range(1,7):
        groups=[]
        for m,Lb,Ub in ((mask,qlo,qhi),(7-mask,rlo,rhi)):
            groups.append((bool(m&1),bool(m&2),bool(m&4),Lb,Ub-m.bit_count()))
        split.append(groups)
    num=0; count=0
    for i in range(lo+2,min(hi,max_sum-2*lo-1)+1):
        jmax=min(i-1,(nontwo-i)//2,max_sum-i-lo)
        for j in range(lo+1,jmax+1):
            k0=max(lo, min_sum-i-j,ceil(F(dom-i-j,2)))
            k1=min(j-1,max_sum-i-j)
            if k0>k1:continue
            # x+y+2z > wmax and x+2y <= wmax hold identically
            assert i+j+2*k0>=dom and i+2*j<=nontwo
            if both:
                ww=prefix[k1+1]-prefix[k0]; nn=k1-k0+1
            else:
                inters=[]
                for groups in split:
                    l,h=k0,k1
                    for xi,yj,zk,Lb,Ub in groups:
                        base=xi*i+yj*j
                        if zk:
                            l=max(l,Lb-base);h=min(h,Ub-base)
                        elif not Lb<=base<=Ub:
                            l,h=1,0;break
                    if l<=h:inters.append((l,h))
                ww,nn=union_weight(inters)
            # Each rec coordinate <= SCALE/(index+1), product lower
            num+=rec[i]*rec[j]*ww
            count+=nn
    return F(num,SCALE**3),count

def compute(a,b):
    m,c=mass(a,b)
    E=2/(b+F('.5')-K0)
    D=2/lam*log_bounds(2*b-1)[1]/b
    assert E>D and m>0
    G=F(floor((E-D)*m*10000),10000)
    assert G>0
    return G,m,c
edges=[F(x) for x in ('1.181','1.19','1.2','1.21','1.22','1.23','1.24','1.25','1.26','1.27','1.28','1.29','1.291','1.30','1.31','1.32','1.33','1.34','1.35','1.36','1.364','1.37','1.38','1.39','1.40','1.41','1.414')]
Inew=F(0);lownew=F(0)
for a,b in zip(edges,edges[1:]):
    G,m,c=compute(a,b)
    print(a,b,c,float(m),float(G))
    w=G*(b*b-a*a)/2
    if a>=F('1.291'):Inew+=w
    else:lownew+=w
print('I additional',Inew,float(Inew),'I combined',Inew+F('.35861323365'),float(Inew+F('.35861323365')))
print('low additional',lownew,float(lownew),'low combined',lownew+F('1.24505519515'),float(lownew+F('1.24505519515')))
assert Inew==F(295627801,5000000000)
assert lownew==F(3468665573,10000000000)

# Finite deterministic check of canonical uniqueness for k=3. Also, if a
# dominant 2-tuple has p_x p_y^2>P^wmax>=v, a 3-tuple satisfying
# p_x p_y^2<=P^wmax is incompatible. Verify via integer thresholds v..2v.
primes=[[] for _ in range(20001)]
for p in range(2,20001):
    if not primes[p]:
        for n in range(p,20001,p):primes[n].append(p)
cnt=0
for v in range(1,20001):
    triples=[(p,q,r) for p,q,r in combinations(primes[v],3) if v//(p*q*r)<p]
    assert len(triples)<=1
    if triples:
        assert tuple(primes[v][-3:])==triples[0]
        cnt+=1
        p,q,r=triples[0]
        for bound in {v,2*v,r*q*q}:
            if bound<v or r*q*p*p<=bound:continue
            if r*q*q<=bound:
                pairs=[(a,b) for a,b in combinations(primes[v],2) if v//(a*b)<a and b*a*a>bound]
                assert not pairs
print('triple uniqueness positive checks',cnt)
