"""Exact pointwise-only I certificate from the two joint-zero kernel proposals."""
from fractions import Fraction as F
from math import floor
D=4000; B=10**12
M=F(20000,1599); C=F(4000,119)
def ceil(x):return -floor(-x)
def bound():
    high=low=0
    for j in range(5164,5656): # s in [1.291,1.414]
        for i in range(D//2,(5656+1)//2):
            if 2*i>=j+1:continue
            # whole cell in high-t strip iff min(t)=(j-i-1)/D>=.6801;
            # otherwise its portion below .6801 uses C and the rest also <=C.
            den=min(i*(j-i),(i+1)*(j-i-1))
            assert den>0
            coeff=M if 10000*(j-i-1)>=6801*D else C
            # u,s area D^-2, s <=(j+1)/D, reciprocal product <=D²/den.
            mass=ceil(coeff*(j+1)*B/(D*den))
            if coeff==M:high+=mass
            else:low+=mass
    return F(high,B),F(low,B)
a,b=bound();v=a+b
print('high,low,total,margin against 7/6',a,b,v,F(7,6)-v)
print(list(map(float,[a,b,v,F(7,6)-v])))
assert v<F(9,10)
assert F(7,6)-v>F(4,15)
