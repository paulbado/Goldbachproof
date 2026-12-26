from fractions import Fraction as Q

def log_interval(x, n=48):
    assert x >= 1
    z = (x-1)/(x+1)
    s = sum((2*z**(2*j+1)/Q(2*j+1) for j in range(n)), Q(0))
    return s, s+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))

K=Q(5,3)
b3=log_interval(Q(4,3))[1]-Q(1,3)+Q(1,18)
assert b3<Q(991,100000)
for d,u,claim in [('0.593','0.8631','0.30159'),('0.6','0.8642','0.30522'),
                  ('0.7','0.8785','0.34461'),('0.76364','0.8874','0.35955'),
                  ('0.9','0.9061','0.37179')]:
    d,u,claim=map(Q,(d,u,claim))
    x=(Q(13,3)-3*u)/Q(4,3)
    J=4*log_interval(x)[1]
    H=Q(36,13)*log_interval(x/u)[0]
    bound=log_interval(2*d)[0]+(K-d-J)/u+H-1-2*b3
    assert bound>claim
    print('d=',float(d),'u=',float(u),'p2 lower=',float(bound))
for d in map(Q,('0.90705','0.90706','0.91')):
    l,h=log_interval((Q(13,3)-3*d)/Q(4,3))
    low=d+4*l-K; high=d+4*h-K
    print('d=',float(d),'capacity gap interval=',float(low),float(high))
    if d==Q('0.90705'): assert low>0
    if d==Q('0.90706'): assert high<0
    if d==Q('0.91'): assert high<-Q('0.01905')
# Coarse finite checks of the pointwise tail dual inequality and the
# p2 + 2 p3 identity on integer partitions, not arithmetic witnesses.
def partitions(n,cap):
    if n==0:
        yield ()
    for k in range(1,min(n,cap)+1):
        for r in partitions(n-k,k): yield (k,)+r
count=0
for n in (15,20,25,30):
    for row in partitions(n,3*n//5):
        ts=[K*k/n for k in row]
        r=sum(t>Q(1,2) for t in ts)
        assert r<=3
        assert r-1 <= int(r==2)+2*int(r==3)
        for d,u in [(Q('.6'),Q('.8642')),(Q('.76364'),Q('.8874'))]:
            a=sum(t for t in ts if t>d)
            rhs=a/u-sum(t/u-1 for t in ts if t>u)
            assert sum(t>d for t in ts)>=rhs
        count+=1
print('finite partition checks:',count)
