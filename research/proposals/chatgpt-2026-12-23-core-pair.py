from fractions import Fraction as F

a=F(5,3)
d=F(1,2000)
p=F(2917,10000)
assert __debug__
assert (7-p)**2>45
assert sum(F(7,10)**j/F([1,1,2,6,24][j]) for j in range(5))>2
bounds=[24*d,16*d,24*d*(a-1+d-F(1,2))/(1-d),
        12*d*(a/2-(a-1-d))/((a-1-d)*(a/2-d))]
assert all(b<=F(m,100000) for b,m in zip(bounds,[1200,800,201,181]))
for z,lim,target in [(79,3611,22),(76,11200,14)]:
    t=F(z,100)
    cost=3*(a-2*t)**2/t**2
    assert cost<F(lim,100000)
    left=p-cost-sum(bounds)-F(105,10000)
    assert left>F(target,100)
    print(t, left, float(left))
