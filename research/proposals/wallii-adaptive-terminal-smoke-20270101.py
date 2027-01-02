from math import log
import random
rng=random.Random(1)
def sieve(n):
 p=bytearray(b'\x01')*(n+1);p[:2]=b'\x00\x00'
 for i in range(2,int(n**.5)+1):
  if p[i]:p[i*i:n+1:i]=b'\x00'*((n-i*i)//i+1)
 return p
for Y in [1000,5000,20000,100000]:
 ps=sieve(2*Y);m=sum(ps[3:Y+1]);L=log(Y)
 for K in [5/3,1.70,1.76]:
  eta=.161*(2-K-1/6);Q=Y**(1-eta);qs=[q for q in range(int(Q)+1,2*Y) if ps[q]]
  mx=0
  for _ in range(50):
   N=2*(int(Y**K/2)+rng.randrange(Y))
   M=0
   for q in qs:
    i=N%q
    while i<=Y:
     if i>2 and ps[i]:M+=log(q)
     i+=q
   mx=max(mx,M/(m*L))
  print(Y,round(K,5),round(mx,5),len(qs),m)
