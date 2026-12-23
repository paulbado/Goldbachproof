"""Exact scalar certification and finite tests for the mixed-box note."""
from fractions import Fraction as F
from random import Random

V = F(2,3)
xi = F(1,10000)
saving = F(15,10000)
def lines(t,u,m,s,v):
    beta = F(5,3)-t-u
    return v-t-2*s, v/2-t+max(0,v-m*beta)+(2*m-2)*s

def check_boxes():
    t,u = F(55,100),F(9,10)
    assert (V-t)/2 == F(7,120)
    a,b = lines(t,u,3,F(19,360),V)
    assert a == b == F(1,90)
    for m in range(2,101):
        assert lines(t,u,m,F(19,360),V)[1] >= b
        assert lines(t,u,m,F(7,120),V)[1] >= F(1,30)
    for t,u,m,s in [(F(56,100),F(88,100),3,F(1,18)),
                    (F(55,100),F(82,100),2,F(65,1000))]:
        for v in V,V+xi:
            assert u>v>t>v/2
            assert max(lines(t,u,m,s,v)) < -2*saving
    y = F(1999,10000)
    assert min((6*y-V-xi)/30,y/30,F(15,100)/90)>saving

def check_schur():
    # Integer complex arithmetic. The kernel is a Hermitian Gram matrix
    # with integer entries of known absolute value or bounded by l1 norm.
    rng = Random(2812)
    def z():
        return (rng.randint(-7,7),rng.randint(-7,7))
    def dot(x,y):
        return (sum(a*c+b*d for (a,b),(c,d) in zip(x,y)),
                sum(b*c-a*d for (a,b),(c,d) in zip(x,y)))
    for _ in range(2000):
        M,N = rng.randint(1,10),rng.randint(1,10)
        rows = [[z() for _ in range(N)] for _ in range(M)]
        x = [z() for _ in range(N)]
        w = [rng.randrange(9) for _ in rows]
        lhs = sum(p*sum(a*a for a in dot(row,x)) for row,p in zip(rows,w))
        bound = max(sum(p*sum(map(abs,dot(row,y))) for p,y in zip(w,rows))
                    for row in rows)
        assert lhs <= bound*dot(x,x)[0]

if __name__ == '__main__':
    assert __debug__
    check_boxes()
    check_schur()
    print('3 boxes, moment comparisons and 2000 weighted Gram tests passed')

def prime_box():
    v = V+xi
    assert -F(45,100)+v/2+(v-F(55,100))/2 < -saving
    assert F(18,100)<F(23,100) and 4*F(23,100)>F(90,100)
    assert F(90,100)-F(23,100)>v
    assert F(55,100)+F(13,60)>v
    assert xi+(v-F(87,100))/2 < -F(9,100)
    assert F(87,100)-xi > v
    for t,beta,s in ((F(58,100),F(13,60),F(52,1000)),
                     (F(60,100),F(23,100),F(5,100))):
        assert max(0,v-t)-2*s < -2*saving
        assert v/2-t+max(0,v-3*beta)+4*s < -2*saving
    print('Prime-box alternatives passed')

if __name__ == '__main__':
    prime_box()

def triangle():
    v = V+xi
    lo,hi = F(90,100),F(5,3)-F(50,100)-F(21,100)
    assert hi == F(287,300) and F(5,3)-hi>v
    assert -lo/2+v-F(25,100)<-saving
    assert lo-F(67,100)>2*F(8,100)
    assert 3*lo-4*F(67,100) == F(2,100)
    assert hi/5 < F(23,100) and hi/3 < F(32,100)
    assert v-F(58,100)-F(10,100)<-2*saving
    assert v/2-F(58,100)+(v-F(63,100))+F(20,100)<-2*saving
    assert xi+(v-F(82,100))/2 < -F(7,100)
    print('Uniform triangle margins passed')

if __name__ == '__main__':
    triangle()
