"""Outward-rounded constants and finite controls. Python 3.9+, standard library."""
from fractions import Fraction as Q
from math import isqrt, prod


def log_bounds(t):
    assert t >= 1
    z = (Q(t)-1)/(t+1)
    s = 2*sum(z**(2*j+1)/(2*j+1) for j in range(40))
    return s, s+2*z**81/(81*(1-z*z))


def volumes(u, mesh=100000):
    """Return brackets for the ordered multiplicative simplex volumes."""
    scale = 10**14
    stop = int(u*mesh)
    assert stop == u*mesh
    lo = [scale]* (stop+1)
    hi = lo[:]
    result = [None,(Q(1), Q(1))]
    for k in range(2,int(u)+1):
        left, right = [0]*(stop+1), [0]*(stop+1)
        for i in range(k*mesh,stop):
            j = i-mesh
            left[i+1] = left[i] + lo[j]//(j+1)
            right[i+1] = right[i] + (hi[j+1]+j-1)//j
        lo, hi = left, right
        result.append((Q(lo[-1],scale),Q(hi[-1],scale)))
    return result


def certify():
    # gamma >= H_100-log(101) and log(101)=7log2-log(128/101)
    assert (sum(Q(1,i) for i in range(1,101))-7*log_bounds(2)[1]
            +log_bounds(Q(128,101))[0]) > Q(57,100)
    assert 1/logfree_exp_lower(Q(57,100)) < Q(57,100)
    assert 1/logfree_exp_lower(Q(5,4)) < Q(29,100)
    cap = Q(4003,1000)
    assert 4+4*Q(57,100)*Q(106,100000)<cap
    err = 6*Q(57,100)*Q(29,100)*Q(107,100000)
    assert 4+Q(1,16)+err<Q(4064,1000)
    for u in (Q(13,2),Q(8)):
        c = volumes(u)
        for k,(l,r) in enumerate(c[1:],1):
            print(u,k, float(l),float(r))
        floor = 4*log_bounds(u/2-1)[0] - err
        for j in ([3,4] if u==Q(13,2) else [4]):
            minimum = floor - cap*sum(r for l,r in c[j+1:])
            base = sum(r for l,r in c[2:j+1])
            print('u,k,min,base upper,ratio lower',u,j,float(minimum),
                  float(base),float(minimum/base))
            if j==3:
                assert minimum>Q(2749,1000)
                assert base<Q(2527,1000)
                assert minimum/base>Q(1088,1000)
            elif u==8:
                assert minimum>Q(4284,1000)
                assert minimum/base>Q(1236,1000)
    b=Q(27,100)
    cost=cap*(log_bounds(Q(13,11))[1]+log_bounds(2*(1-b))[1]
              - b*log_bounds((1-b)/b)[0]) + b*Q(4064,1000)
    print('weighted upper', float(cost))
    assert cost<Q(2206,1000)


def logfree_exp_lower(t):
    v = s = Q(1)
    for j in range(1,10):
        v = v*t/j
        s += v
    return s


def finite():
    # Count the unweighted open window. Use exact comparisons q^13>=N^2.
    M=3*200003+3
    spf=[0]*(M+1)
    for d in range(2,isqrt(M)+1):
        if spf[d]==0:
            for v in range(d*d,M+1,d):
                if not spf[v]:
                    spf[v]=d
    zeros=[]
    samples=0
    for p in range(3,200004,2):
        if spf[p] or (p>5000 and p not in (10007,100003,200003)):
            continue
        samples+=1
        n0=3*p+3
        hits=[0]*7
        square=0
        rough=0
        for i in range(21*n0//100+1,(24*n0+99)//100):
            if spf[i]:
                continue
            n=n0-i
            if (spf[n] or n)**13<n0*n0:
                continue
            rough+=1
            qs=[]
            while n>1:
                q=spf[n] or n
                qs.append(q)
                n//=q
            assert len(qs)<=6
            if len(qs)!=len(set(qs)):
                square+=1
            else:
                hits[len(qs)]+=1
            if len(qs)==4 and len(set(qs))==4:
                # Exact check of exp(2F) at length four.
                v=prod(qs)
                divs=[(1,1)]
                for q in qs:
                    divs += [(d*q,-s) for d,s in divs]
                val=prod((Q(v,d*d)**s for d,s in divs if d*d<v),start=Q(1))
                assert val == Q(1)/max(1,min(Q(qs[0]**4),Q(v,qs[-1]**2)**2))
        assert sum(hits)+square==rough
        if not hits[1]:
            zeros.append(p)
        if p in (233,10007,100003,200003):
            print('p,counts,non-squarefree',p,hits[1:],square)
    print('sampled,empty,last empty p',samples,len(zeros),max(zeros))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    certify()
    finite()
