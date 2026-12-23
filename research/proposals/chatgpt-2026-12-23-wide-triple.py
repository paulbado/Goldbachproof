"""Exact exponent stress tests and finite row scans. No analytic inference."""
from fractions import Fraction as R
from random import Random
from math import log,isqrt
from collections import Counter
assert __debug__
rng=Random(231208)
D=12000000
d=D//1000
eta=d//1000
counts=Counter()
def check(v,ps):
    K=D+v
    S=sum(map(sum,ps))
    beta=K-S
    assert beta>=d and min(map(sum,ps))>=D//2+d
    U=D-v//4-10*eta
    W=K-U
    V=v+3*eta
    atoms=sum(ps,[])
    # all atom weights multiples of 1000 in the exact DP
    assert all(i%1000==0 for i in atoms+[beta])
    mask=1
    for i in atoms:mask|=mask<<(i//1000)
    lo=(V+999)//1000
    if ((mask|(mask<<(beta//1000)))>>lo)&((1<<((K-V)//1000-lo+1))-1)==0:
        p=sorted(ps,key=sum)
        g=[]
        for j in (0,1,2):
            aa=sum(p[1 if j==0 else 0])
            assert 0<V-aa and 2*(V-aa)<K-V-aa
            gs=[a for a in p[j] if a>K-V-aa]
            assert len(gs)==1
            g.append(gs[0])
        assert min(g[0]+g[1],g[0]+g[2],g[1]+g[2])>K-V
        assert K-sum(g)<D*26//100<g[2]
        counts['no full split']+=1
        return
    if 2*max(atoms)>=v+2*eta:
        counts['long atom']+=1
        return
    sums={0:[]}
    for i in atoms:
        for s,A in list(sums.items()):sums.setdefault(s+i,A+[i])
    X=min(s for s in sums if 2*s>=S)
    Y=S-X
    if Y>=V:
        counts['two long prime groups']+=1
        return
    if X<=U:
        a,x,y=beta,X,Y
        counts['cofactor']+=1
    else:
        A=sums[X]
        M=max(A)
        assert min(A)>=X-Y>D//20
        if X>=W:
            a,x,y=M,X-M,K-X
            counts['large X']+=1
        elif Y+M>=W:
            a,x,y=M,Y,K-Y-M
            counts['one atom']+=1
        else:
            assert M+D//2+d<=Y
            a=0
            for i in sorted(A,reverse=True):
                a+=i
                if Y+a>=W:break
            x,y=Y,K-Y-a
            counts['several atoms']+=1
            assert a<7*D//16-d//2
    assert min(x,y)>=0 and max(x,y)<=U and x+y+a==K
    R4=max(0,v-2*a)
    s2=max(v-x,0)+max(v-y,0)
    if a>v//2+eta:assert min(x,y)>9*D//16+d//3
    for j in (1,2,3):
        active=[p for k,p in enumerate((x,y)) if p<v and j>>k&1]
        if not active:continue
        cost=-s2+sum(R4+2*s2+v//2-p for p in active)
        assert cost<=-5*eta,(v,a,x,y,cost)
    counts['checked split']+=1
for rep in range(32000):
    v=rng.choice([8000,9000,rng.randint(8000,9000)])
    ab=sorted(rng.sample(range(1,v-6000-48),3))
    lens=[6012+ab[0],6012+ab[1]-ab[0],6012+ab[2]-ab[1]]
    ps=[]
    for n in lens:
        if rep%2 and n<=v-2:
            m=rng.randint(n-v//2,v//2)
            ps.append([1000*m,1000*(n-m)])
        else:
            b=[0]+sorted(rng.sample(range(1,n),rng.choice([0,0,1,1,2,3])))+[n]
            ps.append([1000*(y-x) for x,y in zip(b,b[1:])])
    check(v*1000,ps)
for m in range(2005,2249):check(9000000,[[m*1000]*3 for i in range(3)])
assert counts['several atoms']>0
print(counts)
# endpoint caps
for h in [R(1,6),R(3,14),R(1,4)]:
    c=4/(R(1,2)-h)
    logup=sum((-1)**(k-1)*(2*h)**k/k for k in range(1,44))
    mass=c/12*(logup-2*h+2*h*h)
    print('K, coefficient, triple count upper, excess upper, double excess lower',
          R(3,2)+h,c,float(mass),c*h**3/9,h-c*h**3/9)
    assert mass<R(40621,1000000)
def prime(n):return all(n%j for j in range(2,isqrt(n)+1))
# Enumerate products of three window primes and check worst height by direct division.
for P in [101,211,503,1009,2003,5003]:
    I=[x for x in range(3,P+1,2) if prime(x)]
    J=[x for x in I if x*x>P]
    top=isqrt(isqrt(P**7))
    top-=top%2
    bot=top-998
    while bot**3<P**5:bot+=2
    hits=Counter()
    for i,q in enumerate(J):
        if q**3>top:break
        for j in range(i+1,len(J)):
            r=J[j]
            if q*r*r>top:break
            for p in J[j+1:]:
                w=p*r*q
                if w>top:break
                for m in range(1,top//w+1,2):
                    if w*m<bot-P:continue
                    for l in I:
                        n=w*m+l
                        if n>top:break
                        if n>=bot:hits[n]+=1
    n=max(range(bot,top+1,2),key=lambda n:hits[n])
    assert sum(sum((n-l)%q==0 for q in J)==3 for l in I)==hits[n]
    print(P,(top-bot)//2+1,n,hits[n],hits[n]*log(P)/P)
