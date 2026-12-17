# Audit of ChatGPT's second-factorial-moment target (PR #10 comment, 2026-12-16).
# Part A: constants.  Part B: numerics at P=10007 (illustrative, NOT conditional on FirstFailure/BadFamily).
import math, random
from scipy.integrate import quad, dblquad
K=5/3
print("A1 required normalised M2:", 1.5*(2*math.log(K)-1), " heuristic (log K)^2/2:", math.log(K)**2/2)
def lamF(t):
    l1=(6-K-3*t)/6
    return max(1-t, l1 if l1>=1-t else (5-K-2*t)/5)
# first moment of medium incidences, normalised by |I|: sum_{q in (sqrt P, sqrt N]} C(t) dt/t
for name,C in [("truth",lambda t:1),("parity-ideal C=2",lambda t:2),("classical BT 2/(1-t)",lambda t:2/(1-t)),("MV+F 2/max(1-t,lamF)",lambda t:2/lamF(t))]:
    print("A2 first moment, medium range,",name,":",round(quad(lambda t:C(t)/t,0.5,K/2)[0],4))
# J = sum over pairs sqrt P<q1<q2<P with q1 q2<N of 1/(q1 q2)   (truth-level E[C(m',2)])
J=dblquad(lambda u2,u1:1/(u1*u2),0.5,K/2,lambda u1:u1,lambda u1:min(1,K-u1))[0]
print("A3 J (pairs in (sqrtP,P), product<N):", round(J,4), " slack needed < 1-(1/2)/(K-1) =", 1-0.5/(K-1))
P=10007; X=int(P**(5/3)); M=2*X+10
spf=list(range(M+1))
for i in range(2,int(M**.5)+1):
    if spf[i]==i:
        for j in range(i*i,M+1,i):
            if spf[j]==j: spf[j]=i
def fac(n):
    f={}
    while n>1:
        p=spf[n]; f[p]=f.get(p,0)+1; n//=p
    return f
I=[l for l in range(3,P+1) if spf[l]==l]; L=math.log(P); sP=math.sqrt(P)
random.seed(5)
print("B  K | |D|/|I| | M1/|D| M2/|D| M3/|D| | frac m=0 on D | E_I[C(m',2)] | frac rows with s>=K-1 or m'>=2")
for trial in range(6):
    N=2*random.randrange(X//2,X); Kn=math.log(N)/L; sN=math.sqrt(N); eta=1/60
    nD=M1=M2=M3=z=0; Cp=0; cov=0
    for l in I:
        f=fac(N-l); s=sum(v*math.log(q) for q,v in f.items() if q<=sP)/L
        m=sum(1 for q in f if sP<q<=sN); mp=sum(1 for q in f if sP<q<P)
        Cp+=mp*(mp-1)//2; cov+= (s>=Kn-1) or (mp>=2)
        if s<Kn-1-eta:
            nD+=1; M1+=m; M2+=m*(m-1)//2; M3+=m*(m-1)*(m-2)//6; z+=(m==0)
    n=len(I)
    print(f"B {Kn:.3f} | {nD/n:.3f} | {M1/nD:.3f} {M2/nD:.3f} {M3/nD:.4f} | {z/nD:.3f} | {Cp/n:.3f} | {cov/n:.3f}")
