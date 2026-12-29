"""Exact exponent/bridge certificate and finite floor identity diagnostics.
All finite prime ratios are exploratory only (no numerical proof of asymptotics).
"""
from fractions import Fraction as F
from math import isqrt, gcd, log, ceil
from random import Random

def cert():
    eta=F(1,1000);smax=F(101,100);tmin=F(1,2)
    for Kmin,Kmax,lam in [(F(5,3),F(42,25),F(21,200)),
                         (F(5,3),F(7,4),F(19,200)),
                         (F(5,3),F(2),F(3,50))]:
        # t,u >= 1/2, t+u<=1.01, and d<=P^lambda.
        fmin=Kmin-smax-lam
        fmax=Kmax-1+eta
        sigma=min((tmin-lam)/2,tmin/4,fmin/2,(3*tmin-fmax-lam)/6)
        margin=1+sigma-smax-lam
        # conditions H(second derivative) >> 1 and << R/d
        assert 3*tmin-fmax-lam>0
        assert fmin>2*(smax-1)+2*lam
        # first derivative H >> 1
        assert 2*tmin-fmax-lam>0 or Kmax==2
        # For Kmax=2 first-regime Fd/R<=sqrt(Q) ensures H>>1.
        assert margin>=F(3,1000)
        cap=2/lam
        v=(cap-1)**2*F(1,5000)
        print('Kmax',float(Kmax),'lambda',float(lam),'sigma',float(sigma),
              'margin',float(margin),'cap',float(cap),'V upper',float(v))
    for sm,Km,lam in [(F(105,100),F(42,25),F(75,1000)),
                       (F(105,100),F(7,4),F(7,100)),
                       (F(105,100),F(2),F(35,1000)),
                       (F(110,100),F(7,4),F(3,100)),
                       (F(110,100),F(2),F(5,1000))]:
        margin=min(1-sm-lam+(F(1,2)-lam)/2,
                   1-F(7,8)*sm-lam,
                   1-sm-lam+(F(5,3)-sm-lam)/2,
                   (7-Km-F(9,2)*sm-7*lam-eta)/6)
        assert F(5,3)-sm-lam>2*(sm-1)+2*lam
        assert F(3,2)-(Km-1+eta)-lam>0
        assert margin>F(2,1000)
        print('wider strip',float(sm),'Kmax',float(Km),'lambda',float(lam),
              'min margin',margin,'cap',float(2/lam))
    # Margin for rest-only thresholds c-.01, old D>.11 and old gap>.00018.
    # alpha=sqrt(1-.01/c), alpha>.98, 1-alpha>=.01/(2c)>=1/120.
    for c in (F(60,100),F(48,100),F(54,100)):
        assert 1-F(1,100)/c>F(98,100)**2
        assert F(1,100)/(2*c)>=F(1,120)
    model=F(1,5000); cap=F(100,3); weight=F(26,100)
    debit=(cap-1)*model*weight/2
    gap=F(11,100)/120+F(98,100)*F(18,100000)-debit
    assert gap>F(18,100000)
    print('direct debit',float(debit),'remaining uniform gap',float(gap))

def primes(P):
    a=bytearray(b'\1')*(P+1);a[:2]=b'\0\0'
    for q in range(2,isqrt(P)+1):
        if a[q]:a[q*q::q]=b'\0'*((P-q*q)//q+1)
    return [q for q in range(2,P+1) if a[q]]

def check_floor():
    rng=Random(269)
    tests=0
    for _ in range(10000):
        P=rng.randrange(100,3000)
        N=rng.randrange(P+1,5*P**2)
        q,r=rng.randrange(11,100),rng.randrange(11,100)
        d=rng.randrange(1,50)
        if gcd(q*r,d)!=1:continue
        b=(N*pow(q*r,-1,d))%d if d>1 else 0
        hi=(2*N-1-2*q*r*b)//(2*d*q*r)
        lo=(2*(N-P)-1-2*q*r*b)//(2*d*q*r)
        brute=sum(1 for v in range((N-P+q*r-1)//(q*r),(N-1)//(q*r)+1)
                  if (N-q*r*v)%d==0)
        assert hi-lo==brute
        # Rational phase cancels for r and r+d when in same residue mod d
        if d>1:
            assert pow(r,-1,d)==pow(r+d,-1,d)
        tests+=1
    print('floor identity and inverse residue checks:',tests)

def test_actual(P):
    # First dyad is the dominant finite low-product box.  At this P its
    # exponent mesh is coarse, so use exact same lower-edge cut as theorem.
    ps=primes(P); labels=ps[1:];m=len(labels)
    bins=[]
    for q in ps:
        if q*q<=P:continue
        i=0
        while q*q>P*4**(i+1):i+=1
        while len(bins)<=i:bins.append([])
        bins[i].append(q)
    A=[sum(1/q for q in b) for b in bins]
    low={(i,j) for i in range(len(A)) for j in range(len(A))
         if 2**(100*(i+j))<=P} # Q_i Q_j=P*2^(i+j) <=P^1.01
    assert low
    rng=Random(P);mx=0.;where=None;count=0
    for K in (5/3,1.74,1.9):
        X=int(P**K)//2*2
        for _ in range(100):
            N=X+2*rng.randrange(P)
            for i,j in low:
                J=0
                for q in bins[i]:
                    for r in bins[j]:
                        if q!=r and (ell:=N%(q*r)) in labels:J+=1
                ratio=J/(m*A[i]*A[j]) if A[i]*A[j] else 0
                if ratio>mx:mx=ratio;where=(N,i,j,J)
                count+=1
    print('P',P,'box-height tests',count,'max J/H',mx,'at',where)
if __name__=='__main__':
    cert();check_floor()
    for P in (101,503,2003,10007):test_actual(P)
