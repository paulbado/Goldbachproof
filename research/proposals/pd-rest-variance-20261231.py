"""Certified grid bounds for the PD(A) law at K=5/3, no float arithmetic."""
from fractions import Fraction as F
D=2400
Q=10**14
h=93*D//100
assert D%300==0
G=(10,11,12)
H={g:0 for g in G}; J={g:0 for g in G}
WI=0
for i in range(D//2,D):
    for j in range(i,D):
        # closed-cell upper H: possibly intersects unordered rest core
        if 3000*(i+j)> (5000-1)*D: break
        # integer endpoints of clipped base weight times D
        w0=min(i,h)+min(j,h)-h
        w1=min(i+1,h)+min(j+1,h)-h
        for g in G:
            if 16*w1 > (g-1)*D and 16*w0 <= g*D:
                H[g]+=(Q+i*j-1)//(i*j)
            # entire cell inside region, strict group lower, inclusive upper
            if (j>i and 3000*(i+j+2)<=(5000-1)*D
                and 16*w0>(g-1)*D and 16*w1<=g*D):
                J[g]+=3*Q*(3*i>=2*D)//(D*(j+1))
                J[g]+=3*Q*(3*j>=2*D)//(D*(i+1))
        # upper integral s*Jdensity inside I inclusive
        if 1000*(i+j)<=1414*D and 1000*(i+j+2)>=1291*D:
            # u or t may belong to [2/3,1]
            for a,b in [(i,j),(j,i)]:
                if 3*(a+1)>=2*D:
                    num=3*Q*(i+j+2)
                    den=D*D*b
                    WI+=(num+den-1)//den
v=F(0)
for g in G:
    A=F(H[g],Q); B=F(J[g],Q)
    assert B>A
    z=2*(B-A)**2/A
    v+=z
    if g==11: assert z>F(395,1000)
    print(g, 'H upper',float(A),'J lower',float(B),'V lower',float(z),
          'exact H,J integers',H[g],J[g])
print('sum lower',float(v),'W_I upper',float(F(WI,Q)), 'WI integer',WI)
assert v>F(97,100)
assert F(WI,Q)<F(16,100)
# every counted group disjoint from I
assert F(93,100)+F(9,16)>F(1414,1000)
Htot=F(sum(H.values()),Q); Jtot=F(sum(J.values()),Q)
# If V_rest<=.296, Cauchy implies Jtot <= Htot_actual + sqrt(.148 Htot_actual).
C=F(149,1000)
assert C>Htot and (C-Htot)**2>F(148,1000)*Htot
assert Jtot>F(221,1000)
print('Htot upper',float(Htot),'Jtot lower',float(Jtot),'required Jtot < .149, gap > .072')
