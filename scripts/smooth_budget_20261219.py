#!/usr/bin/env python3
"""A directed convolution bound for the smooth-row cost. No external packages."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('Run with assertions enabled')
K0, K1, R = F(5,3), F('1.68'), F('.726')
A, B, C, D, E = 74561, 115584, 69830, 7809, 9518
U = 10**5
Q = 10**14
n = 6000
h = n//4
lo, hi = int(K0*n), int(K1*n)
assert lo == K0*n and hi == K1*n and n == 4*h

def ceildiv(x,y):
    assert y > 0
    return -(-x//y)

# Pointwise polynomial inequalities. Upper bounds are used for K.
def check():
    assert U-D>4*E
    assert 4*C*(A-U*R) > (U-D-B)**2
    assert K1-F('.5') < F(5,4)
    for j in range(5):
        z=min(F(B,2*C), K1-F(1,2)-F(j,4))
        assert A-B*z+C*z*z-D*(K1-F(1,2))-E*j>0
    assert A-B*F('.063')-D*K1-5*E>0
    assert 4*C*(A-D*K1-E)>B**2
    assert K1 < F(7,4)
    margin = F('.001')
    heavy = F('.31')
    assert K1-1 + 2*margin + heavy < 1
    small = K1-1 + margin - 2*heavy
    assert small + margin < F('.063')
    assert 4*(K1-1+margin-heavy) + small + margin < K0
    assert 6*heavy > K1
    assert 3*margin < F('.5')

def dickman():
    # Upper bound on Q*rho(k/h), using x rho(x)=int_{x-1}^x rho.
    a=[Q]*(h+1)
    total=h*Q
    for i in range(h+1,hi+1):
        a.append(ceildiv(total,i))
        total+=a[-1]-a[i-h]
    return a

def costs(step=2):
    assert (hi-lo)%step==0
    rho=dickman()
    weights=[ceildiv(Q,l) for l in range(h,2*h)]
    p=[1]
    error=[F(0)]*((hi-lo)//step)
    factorial=1
    for j in range(1,7):
        # p[r] represents lower exponent sum (j*h+r)/n.
        nxt=[0]*(len(p)+h-1)
        for i,v in enumerate(p):
            for l,w in enumerate(weights):
                nxt[i+l]+=v*w
        p=nxt
        factorial*=j
        if j<2:
            continue
        for index,k in enumerate(range(lo,hi,step)):
            acc=0
            for r,mass in enumerate(p):
                m=j*h+r
                if m>k+step:
                    break
                l=max(0,k-m-j)
                u=k+step-m
                # Upper bound for n^2 times the numerator of -Q_poly.
                if 2*C*u<=B*n:
                    quad=(B*n-C*u)*u
                elif 2*C*l>=B*n:
                    quad=(B*n-C*l)*l
                else:
                    quad=ceildiv(B*B*n*n,4*C)
                bonus=quad+D*n*(k+step)+(E*j-A)*n*n
                if bonus>0:
                    acc+=bonus*rho[l]*mass
            error[index]+=F(4*n,2*n-k-step)*F(acc,Q**(j+1)*U*n*n*factorial)
    return max(error)

def main():
    check()
    log2lo=2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(16))
    base=(A-F(B,4)+F(3*C,32)-F(D,2)-E*log2lo)/U
    extra=costs()
    print('base, smooth correction, first moment')
    print(*(float(x) for x in (base, extra, base+extra)))
    assert base < F('.41709688') and extra < F('.01456271')
    s=F('.431660')
    assert base+extra<s
    assert s-s*s/294<F('.431027')
    assert s-9*s*s/(41*294)<F('.431521')
    print('G8, G36', float(s-s*s/294),float(s-9*s*s/(41*294)))

if __name__=='__main__':
    main()
