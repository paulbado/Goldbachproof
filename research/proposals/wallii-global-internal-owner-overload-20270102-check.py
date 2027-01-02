"""Finite checks only; no asymptotic or Lean verification of analytical inputs."""
from fractions import Fraction as F
from math import log, sqrt, ceil
from collections import Counter
from random import Random

K=F(5,3); a=F(347,500)
def G(c):return a-F(11,200)*(1+c/2)*a*a+F(121,60000)*c*a**3
def base(c):return K-F(1,2)-c/2-G(c)
c=F(101,100)
assert base(c)==F(5139948044017,750000000000000)
assert base(F(51,50))==F(742114928167,375000000000000)
assert base(c)>F('.0068')
assert base(F('1.02'))>F('.0019')
assert F('.0019')/F('1.68')>F('.0011')
u=F('.0001')
eps=2/F('.116')*(u+u*u/(2*(1-u)))
assert eps<F('.001724225')
assert base(c)-F('1.68')*eps>F('.0039')
h=F('.502'); u=2*(h-F(1,2))
lowcap=2*(u+u*u/(2*(1-u)))-c*(h-F(1,2))
assert lowcap<F('.005996065')
assert base(c)-lowcap>F('.00084')
assert (base(c)-lowcap)/F('1.68')>F('.0005')
assert F('.00084')/(2*h/(1-h))>F('.0004')
assert 4/F('.0068')**2<90000
assert 4/F('.00084')**2<6000000
# Grid transfer constants
assert F('1.005')*F('1.002')<F('1.01')
assert F('.0068')/F('1.002')**2>F('.0067')
print("all exact rational constant assertions passed")

def primes(n):
    a=bytearray(b'\1')*(n+1); a[:2]=b'\0\0'
    for i in range(2,int(sqrt(n))+1):
        if a[i]:a[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(2,n+1) if a[i]]
rng=Random(12027); checked=Counter()
for P in [101,503,1009,2003,4001,10007]:
    I=primes(P)[1:]; m=len(I)
    Q=[q for q in I if q*q>P and 4*q<=3*P]
    t={q:F(round(10**6*log(q)/log(P)),10**6) for q in Q} # rational proxy; finite lemma arbitrary weights
    residues={q:Counter(i%q for i in I) for q in Q}
    Eq=sum(sum((F(residues[q][a])-F(m,q))**2 for a in range(q)) for q in Q)
    full={}
    lo=ceil(P**(5/3)); hi=int(P**1.68)
    Ns=rng.sample(list(range((lo+1)//2*2,hi+1,2)),min(30,len(range((lo+1)//2*2,hi+1,2))))
    for N in Ns:
        full[N]=sum(t[q]*max(F(0),residues[q][N%q]-c*F(m,q)) for q in Q)
        for trial in range(4):
            C=[i for i in I if trial==0 or rng.random()<(trial+1)/5]
            owners={q:[i for i in C if (N-i)%q==0] for q in Q}
            rows={i:[] for i in C}
            for q,jj in owners.items():
                for i in jj:rows[i].append(q)
            x={q:F(q*len(jj),m) for q,jj in owners.items() if jj}
            T=sum(t[q] for qq in rows.values() for q in qq)
            S=sum(t[qq[0]] for qq in rows.values() if len(qq)==1)
            Vs=sum(t[qq[0]]/x[qq[0]] for qq in rows.values() if len(qq)==1)
            V=sum(t[q]/x[q] for qq in rows.values() for q in qq)
            O=sum(t[q]*max(F(0),1-c/x[q]) for qq in rows.values() if len(qq)>=2 for q in qq)
            assert V==m*sum(t[q]/q for q in x)
            assert O>=T-c*V-(S-c*Vs)
            assert O<=full[N]
            checked['finite owner subsets']+=1
            checked['actual incidences']+=sum(map(len,rows.values()))
    candidates=[N for N in Ns if full[N]>0]
    for trial in range(20):
        e=min(len(candidates),trial+1)
        E=rng.sample(candidates,e)
        if not E:continue
        d=min(full[N] for N in E)/m
        A={q:Counter(N%q for N in E) for q in Q}
        second=sum(sum(v*v for v in A[q].values()) for q in Q)
        cross=sum(sum((N-M)%q==0 for q in Q) for N in E for M in E)
        assert second==cross
        assert cross<=e*len(Q)+3*e*(e-1)
        first=sum(sum(max(F(0),F(residues[q][a])-F(m,q))*n for a,n in A[q].items()) for q in Q)
        assert d*m*e<=first
        assert first**2<=Eq*second
        assert d*d*m*m*e*e<=Eq*(e*len(Q)+3*e*(e-1))
        checked['nonlinear sparse-set tests']+=1
        checked['height differences']+=e*(e-1)
print(dict(checked))
