"""Integer upper sums on the two endpoint domains, then exact chord tests."""
from fractions import Fraction as F
assert __debug__
k0,k1=F(5,3),F(12,7)
a,d=F(912,1000),F(18,1000)
R=10**13
def upperJ(K):
    D=21000
    S=int((K-1-d)*D)
    A=int(a*D)
    H=int((1+d)*D)
    assert S==(K-1-d)*D and A==a*D and H==(1+d)*D
    acc=0
    for i in range((H-S)//2+1):
        for j in range(max(S+i,A-i-1),min(D,H-i)):
            y=i+1+min(0,j+1-A)
            if y>0:acc+=(y*R)//((S+i)*j)+1
    return F(acc,D*R)
def upperH(K):
    D=1050000
    A=int(a*D)
    B=int((5-K)*D)
    assert A==a*D and B==(5-K)*D
    return F(sum((R*12*D*(i-A))//(i*(B-2*i))+1 for i in range(A+1,D+1)),D*R)
J0,J1=F(1124,10**6),F(867,10**6)
for K,J,H,T in [(k0,J0,F(34413,10**6),F(9905,10**6)),
                (k1,J1,F(35634,10**6),F(23265,10**6))]:
    h=K-F(3,2)
    C=4/(2-K)
    l=sum((-1)**(i+1)*(2*h)**i/i for i in range(1,32))
    assert C*(l-2*h+2*h*h)/12<T
    uj=upperJ(K)
    uh=upperH(K)
    print('J,H',K,float(uj),float(uh))
    assert uj<J and uh<H
    s=K-1-d
    F0=K-F(1,2)-a-H-(1-a)*T-C*h**3/9-(K-a)/200
    margin=F0-C*J-s*(F(302,1000)+F(68,100)*(K-k0))
    print('margin',float(margin))
    assert margin>F(45,10**6)
assert 2*(J0-J1)<F(68,100)*(k1-k0)**2
