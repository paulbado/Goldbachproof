#!/usr/bin/env python3
"""Exact constants and finite diagnostics for mark-parity packing."""
from fractions import Fraction as F
from itertools import product
from math import ceil, prod
from random import Random

eps = F(1, 10**6)
beta_min = F(4,15000)
assert beta_min < F(9,10000)
kmax = 1+ceil((F(42,25)-1+F(5,1000))/(beta_min-2*eps))
assert kmax == 2590
# log((2k-1)!! * 4^(k-1)) < 11 k, using log 5180<9, log 4<2.
# e^9 > 5180 via finite Taylor lower bound; e^2>4 trivially.
def exp_lo(x,n):
    t=s=F(1)
    for i in range(1,n+1):
        t=t*x/i
        s+=t
    return s
assert exp_lo(9,15)>5180
assert exp_lo(2,3)>4
# At P>=2^10^7, logP>(2/3)*10^7; log2>2/3 via atanh series.
assert F(4499,10**6)*F(2,3)*10**7 > 11*kmax
# Exact grid checks of adaptive exponents; W>=1/3000, t0<=.9991.
count=0
for k_num in range(50000,50401,8): # height exponent /30000
    K=F(k_num,30000)
    for w_num in range(10,5650,37):
        W=F(w_num,30000); s0=K-W
        if s0< F(149,100): continue
        for t_num in range(8400,9992,137):
            t0=F(t_num,10000)
            if not (s0/2<=t0 and s0-t0>F(499,1000)): continue
            beta=min(F(4,5)*W,1-t0)
            k=1+max(1,ceil((s0-1+F(5,1000))/(beta-2*eps)))
            assert 2<=k<=kmax
            E_exp=s0-1-beta*(k-1)+(2*k-1)*eps
            assert E_exp <= -F(4999,10**6)
            # crude variance moment cannot close on automatically balanced cycles.
            J=(K-1)//W
            if J>=2 and J*W<K-1:
                assert s0-1-(J-1)*beta > 0
            count+=1
# PD(A) region lower bound from verified high-groups-spanner proof.
mass=F(21850566349422,10**14)
L=2*sum((F(1,9)**(2*i+1))/F(2*i+1) for i in range(4))
assert mass*L>F(4875,100000)

# Tiny exact colored graph computations.
def mm(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def mp(A,k):
    n=len(A)
    R=[[int(i==j) for j in range(n)] for i in range(n)]
    for _ in range(k): R=mm(R,A)
    return R
def tr(A): return sum(A[i][i] for i in range(len(A)))
def moments(n,edges,colors,k):
    adj=[[] for _ in range(n)]
    mats=[[[0]*n for _ in range(n)] for _ in range(colors)]
    for u,v,c in edges:
        adj[u].append((v,c)); adj[v].append((u,c))
        mats[c][u][v]=mats[c][v][u]=1
    mut=0
    for start in range(n):
        walks={(start,0):1}
        for _ in range(2*k):
            new={}
            for (v,m),val in walks.items():
                for w,c in adj[v]:
                    pair=(w,m^(1<<c))
                    new[pair]=new.get(pair,0)+val
            walks=new
        mut+=walks.get((start,0),0)
    sign_trace=0
    for signs in product((-1,1),repeat=colors):
        S=[[sum(signs[c]*mats[c][i][j] for c in range(colors)) for j in range(n)] for i in range(n)]
        sign_trace+=tr(mp(S,2*k))
    assert sign_trace==mut*(2**colors)
    squares=[mm(M,M) for M in mats]
    V=[[sum(M[i][j] for M in squares) for j in range(n)] for i in range(n)]
    Vnorm=max(map(sum,V),default=0)
    assert tr(V)==2*len(edges)
    bound=prod(range(1,2*k,2))*Vnorm**(k-1)*tr(V)
    assert mut<=bound
    ordinary=tr(mp([[sum(M[i][j] for M in mats) for j in range(n)] for i in range(n)],2*k))
    assert mut<=ordinary
    return mut,ordinary

rng=Random(20261231)
cases=0
for _ in range(100):
    L0,R0=rng.randint(2,4),rng.randint(2,4)
    edges=[(i,L0+j,rng.randrange(3)) for i in range(L0) for j in range(R0) if rng.randrange(3)!=0]
    for k in range(2,5):
        moments(L0+R0,edges,3,k)
        cases+=1
# Mark parity-even does NOT imply equality of full cofactor products.
v=(101,101,303,101)
assert 101**5>303**4
assert (v[0]*v[2])!=(v[1]*v[3])
assert all(x%101==0 and x%(101**2)!=0 for x in v)
print("kmax",kmax,"rational exponent checks",count)
print("marked PD(A) mass lower",float(mass*L),"> .04875")
print("exact sign trace/closed-walk checks",cases,"success")
print("finite parity-even but unbalanced cofactor tuple verified")
