from math import gcd
from random import Random
r=Random(21)
checks=0
for _ in range(20000):
    h=r.randrange(1,1000);z1,z2=r.sample(range(1,100),2)
    N=r.randrange(h*max(z1,z2)+1, h*max(z1,z2)+10000)
    g=gcd(N,h);a=N//g;b=h//g
    x=a-b*z1;y=a-b*z2;c=gcd(x,y)
    assert gcd(N-h*z1,N-h*z2)==g*c
    assert c==gcd(x,abs(z1-z2)) and gcd(c,b)==1
    z0=0 if c==1 else a*pow(b,-1,c)%c
    assert (z1-z0)%c==(z2-z0)%c==0
    nu=(a-b*z0)//c
    assert nu-b*((z1-z0)//c)==x//c
    assert nu-b*((z2-z0)//c)==y//c
    assert gcd(x//c,y//c)==1
    checks+=1
for Z in range(2,50):
    for d in range(1,Z+1):
        for residue in range(d):
            n=sum(z%d==residue for z in range(Z+1,2*Z+1))
            assert n*d<=Z+d
print('PASS',checks,'primitive gcd/common-line tests and all finite residue-count tests')
