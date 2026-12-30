"""Claude Code #158 Addendum 16: independent checks of the closed-form optimal multigap matrix R* (comment 8219609702).
(a) Schur complements over k log-spaced subgap partitions converge to R* from above (Loewner).
(b) The Schur complement over the five marks {S_1G, S_rhoG, S_rho2G, Y S_1G, Y S_rhoG}, with the Gram computed from Poisson
    cumulants (set-partition sums of nu-integrals), equals R* to machine precision."""
import numpy as np
eta=.04;A,Bg=.02,.05946;lam=np.log(Bg/A);s=.5
j=(eta-A)/eta;k=(eta**2-A**2)/(2*eta**2);H=(lam-j*j/(s+k))/s
M=np.array([[1,-j],[-j,j*j]])/(1+lam)+np.diag([0,s-k]);Rs=M-np.outer(M[:,1],M[1,:])/(M[1,1]+1/H)
def Rpart(cuts):
    I=list(zip(cuts[:-1],cuts[1:]));n=len(I);la=np.log(cuts[1:]/cuts[:-1])
    J1=np.array([(min(b,eta)-min(a,eta))/eta for a,b in I]);J2=np.array([(min(b,eta)**2-min(a,eta)**2)/(2*eta**2) for a,b in I])
    B=np.zeros((2,2*n));C=np.zeros((2*n,2*n))
    for i in range(n):B[:,2*i:2*i+2]=[[la[i],J1[i]],[J1[i],la[i]/2+J2[i]]]
    L1=np.outer(la,la);X=np.outer(J1,la)+np.outer(la,J1);W=L1/2+np.outer(J2,la)+np.outer(la,J2)+2*np.outer(J1,J1)
    C[0::2,0::2]=L1;C[0::2,1::2]=X;C[1::2,0::2]=X;C[1::2,1::2]=W
    for i in range(n):C[2*i:2*i+2,2*i:2*i+2]+=B[:,2*i:2*i+2]
    return np.diag([1,.5])-B@np.linalg.solve(C,B.T)
for n in (3,10,40,160,640):
    cuts=np.unique(np.concatenate([np.geomspace(A,eta,n+1),np.geomspace(eta,Bg,n+1)]))
    print(n,'min/max eig(R_part - R*)',np.linalg.eigvalsh(Rpart(cuts)-Rs))
def integ(a,b):
    if b==0:return 1.0/a
    if a==0:return lam
    return (1-(A/eta)**a)/a
def parts(l):
    if not l:yield [];return
    for p in parts(l[1:]):
        for i in range(len(p)):yield p[:i]+[[l[0]]+p[i]]+p[i+1:]
        yield [[l[0]]]+p
def mom(f):
    t=0.
    for p in parts(list(range(len(f)))):
        v=1.
        for blk in p:v*=integ(sum(f[i][0] for i in blk),1 if any(f[i][1] for i in blk) else 0)
        t+=v
    return t
def mul(P,Q):
    R={}
    for a,x in P.items():
        for b,y in Q.items():kk=tuple(sorted(a+b));R[kk]=R.get(kk,0)+x*y
    return R
E=lambda P:sum(v*(mom(list(kk)) if kk else 1.) for kk,v in P.items())
one={():1.};Y={((1,0),):1.,():-1.};Wm=[{((0,1),):1.},{((1,1),):1.},{((2,1),):1.}]
V=Wm+[mul(Y,Wm[0]),mul(Y,Wm[1])];v0=[one,Y]
A0=np.array([[E(mul(p,q)) for q in v0] for p in v0]);B=np.array([[E(mul(p,q)) for q in V] for p in v0]);C=np.array([[E(mul(p,q)) for q in V] for p in V])
R5=A0-B@np.linalg.solve(C,B.T);print('R* =',Rs.tolist());print('five-mark Schur =',R5.tolist(),'max diff',np.abs(R5-Rs).max())
m,D=.413,-.1708;R3=Rpart(np.array([.02,.03,.04,.05946]));print('3-gap slack',R3[1,1]-D*D/m-(R3[0,1]-D)**2/(R3[0,0]-m),'R*00',Rs[0,0])
