#!/usr/bin/env python3
"""Exact obstruction to arbitrarily many full reciprocal moments on bounded rows."""
from fractions import Fraction as F
from math import comb
M=[F(1)]
for k in range(1,62):
    M.append(sum(F(comb(k-1,j-1),j)*M[k-j] for j in range(1,k+1)))
K=F('1.6687')
for c,off,n,margin in [
    (F('.068'),0,30,F('4.75e-32')),
    (F('.069'),1,29,F('1.77e-31')),
    (F('.071'),1,28,F('1.77e-30')),
    (F('.074'),0,27,F('2.04e-29')),
]:
    B=K/c
    LL=[];D=[]
    for i in range(n+1):
        Li=[]
        for j in range(i):
            Li.append((B*M[i+j+off]-M[i+j+off+1]-sum(Li[k]*LL[j][k]*D[k] for k in range(j)))/D[j])
        Di=B*M[2*i+off]-M[2*i+off+1]-sum(x*x*v for x,v in zip(Li,D))
        LL.append(Li+[F(1)]);D.append(Di)
    assert all(x>0 for x in D[:-1]) and D[-1]<0
    # Last-column vector solving L^t u=e_n, LDL factorization gives negative certificate.
    u=[F(0)]*(n+1);u[n]=1
    for j in range(n-1,-1,-1):
        u[j]=-sum(LL[k][j]*u[k] for k in range(j+1,n+1))
    q=[F(0)]*(2*n+off+2)
    for i,x in enumerate(u):
        for j,y in enumerate(u):
            q[i+j+off]+=B*x*y
            q[i+j+off+1]-=x*y
    obj=sum(qi*Mi for qi,Mi in zip(q,M))
    err=sum(abs(qi)*Mi for qi,Mi in zip(q,M))
    assert obj==D[-1] and -obj/err>margin
    # q(y)=y^off (B-y) (sum u_i y^i)^2, exactly nonnegative on [0,B].
    print("c,degree,pivot,relative margin",float(c),len(q)-1,float(obj),float(-obj/err),flush=True)
