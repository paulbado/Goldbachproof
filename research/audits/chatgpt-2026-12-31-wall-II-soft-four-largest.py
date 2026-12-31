"""Exact four-largest mark masses and smooth-residual gain certificate."""
from fractions import Fraction as F
from math import floor
K0,K1=F(5,3),F(42,25)
L,U,eps=F('.682'),F('.99'),F('.015')
lam=F('.1599')
Q=500; SCALE=10**12
rho=F(5,4)
def ceil(x):return -floor(-x)
def log_bounds(z):
    assert z>=1
    h=(z-1)/(z+1)
    a=2*sum(h**(2*i+1)/F(2*i+1) for i in range(30))
    return a,a+2*h**61/(F(61)*(1-h*h))
rec=[SCALE//(i+1) for i in range(Q)]
prefix=[0]
for a in rec:prefix.append(prefix[-1]+a)
def union_weight(inters):
    if not inters:return 0,0
    inters.sort()
    l,h=inters[0]; out=0; n=0
    for a,b in inters[1:]:
        if a<=h+1:h=max(h,b)
        else:
            out+=prefix[h+1]-prefix[l];n+=h-l+1
            l,h=a,b
    return out+prefix[h+1]-prefix[l],n+h-l+1

def mass(a,b):
    both=a>=F('1.364')
    min_sum=ceil(Q*F('.182'));max_sum=floor(Q*(K0-b-F('.01')))-4
    w=Q*(K1-a);wf=floor(w);w10=floor(4*w)
    dom=wf+1
    lo=ceil(Q*eps)
    hi=floor(Q*(F('.182') if both else F('.5')))-1
    rlo=ceil(Q*(L-a/2));qlo=ceil(Q*(2*L-a))
    rhi=floor(Q*(U-L));qhi=floor(Q*(U-b/2))
    splits=[]
    for mask in range(1,15):
        groups=[]
        for m,A,B in ((mask,qlo,qhi),(15-mask,rlo,rhi)):
            groups.append((bool(m&1),bool(m&2),bool(m&4),bool(m&8),A,B-m.bit_count()))
        splits.append(groups)
    num=[0,0];cnt=[0,0]
    for i in range(lo+3,min(hi,max_sum-3*lo-3)+1):
        for j in range(lo+2,min(i-1,(wf-i-3)//2,max_sum-i-2*lo-1)+1):
            for k in range(lo+1,min(j-1,(wf-i-j-4)//2,max_sum-i-j-lo)+1):
                total=i+j+k
                l0=max(lo,min_sum-total)
                l1=min(k-1,max_sum-total)
                if l0>l1:continue
                e0=max(l0,(dom-total+1)//2)
                s0=max(l0,(w10-4*total)//9+1)
                s1=min(l1,(wf-total-5)//2)
                intervals=[(e0,l1),(s0,s1)]
                if all(l>h for l,h in intervals):continue
                if both:
                    allgroups=[(l0,l1)]
                else:
                    allgroups=[]
                    for groups in splits:
                        l,h=l0,l1
                        for ii,jj,kk,ll,A,B in groups:
                            x=ii*i+jj*j+kk*k
                            if ll:l=max(l,A-x);h=min(h,B-x)
                            elif not A<=x<=B:
                                l,h=1,0;break
                        if l<=h:allgroups.append((l,h))
                for mode,(l,h) in enumerate(intervals):
                    inters=[(max(l,x),min(h,y)) for x,y in allgroups if max(l,x)<=min(h,y)]
                    ww,nn=union_weight(inters)
                    num[mode]+=rec[i]*rec[j]*rec[k]*ww
                    cnt[mode]+=nn
    return [F(n,SCALE**4) for n in num],cnt

edges=list(map(F,['1.181','1.19','1.2','1.21','1.22','1.23','1.24','1.25','1.26','1.27','1.28','1.29','1.291','1.30','1.31','1.32','1.33','1.34','1.35','1.36','1.364','1.37','1.38','1.39','1.40','1.41','1.414']))
I=[F(0),F(0)];low=[F(0),F(0)]
smooth=1-log_bounds(rho)[1]
for a,b in zip(edges,edges[1:]):
    m,c=mass(a,b)
    E=2/(b+F('.5')-K0);D=2/lam*log_bounds(2*b-1)[1]/b
    gains=[max(F(0),F(floor(10000*x*y),10000)) for x,y in zip(m,[E-D,E*smooth-D])]
    print(str(a),str(b),c,[round(float(x),9) for x in m],[float(x) for x in gains],flush=True)
    for j,g in enumerate(gains):
        (I if a>=F('1.291') else low)[j]+=g*(b*b-a*a)/2
print('I gains',I,list(map(float,I)), 'new total',float(sum(I)+F('.41773879385')))
print('low gains',low,list(map(float,low)), 'new total',float(sum(low)+F('1.59192175245')))
assert I==[F(4881993,1250000000),F(6908533,10000000000)]
assert low==[F(1143713391,20000000000),F(245745859,20000000000)]
# Finite diagnostic: every candidate tuple with residual prime factors
# below its smallest mark must be the top four distinct primes, and a
# first-crossing certificate cannot hold for any earlier prefix.
from itertools import combinations
from math import prod
ps=[[] for _ in range(50001)]
for p in range(2,len(ps)):
    if not ps[p]:
        for v in range(p,len(ps),p):ps[v].append(p)
checks=0
for v in range(1,len(ps)):
    good=[]
    for marks in combinations(ps[v],4):
        rem=v//prod(marks)
        if any(q>=marks[0] for q in ps[rem]):continue
        assert tuple(ps[v][-4:])==marks
        good.append(marks)
        x,y,z,w=reversed(marks)
        U=x*y*z*w
        for B in (v,2*v,max(v,x*y*y),max(v,x*y*z*z),max(v,U*w)):
            prior=(x*y*y<=B and x*y*z*z<=B)
            exact=U*w>B
            soft=U*w<=B and U**4*w**5>B**4
            assert not(exact and soft)
            if prior and (exact or soft):
                assert x*y*y<=B and x*y*z*z<=B
                checks+=1
    assert len(good)<=1
print('finite canonical first-crossing checks',checks)
