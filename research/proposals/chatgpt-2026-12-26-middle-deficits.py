"""Rational upper sums, reciprocal transfer and direct deficient-row enumeration."""
from fractions import Fraction as R
from math import isqrt
assert __debug__
def log_upper(x):
    y=(x-1)/(x+1)
    assert 0<y<1
    return 2*sum(y**j/j for j in range(1,16,2))+2*y**17/(17*(1-y*y))
for U,lower,upper in [(R(1,20),R('.37443'),R('.38630')),(R(1,10),R('.72059'),R('.74488'))]:
    v=R(1,60)
    C1=2*log_upper((249+1000*v)/249)+5*log_upper((259+400*U)/(259+400*v))
    C2=5*log_upper((249+400*U)/249)
    assert C1<lower and C2<upper
    gap=min(R(5,3)*R('.998')-R('.624')-lower,R('1.70')*R('.998')-R('.624')-upper)
    print('u, budgets, finite slack over mass target',float(U),float(C1),float(C2),float(gap-(R('.664') if U==R('.05') else R('.318'))))
    assert gap>(R('.664') if U==R('.05') else R('.318'))
    for target in [R('.662') if U==R('.05') else R('.316')]:
        assert gap - R('.00041') - R('.00041')*(R('.624')+upper)>target
assert R('1.0002')**2<R('1.00041')
assert R('.662')>2*(R('.950')-R('.624'))
# At most one label per q>P and one row with a private valuation per base.
for p in (11,17,23,31,53,97,173,251):
    ns=range(2*((int(p**(5/3))+2)//2),int(p**1.75)+1,2)
    ps=[q for q in range(3,p+1,2) if all(q%d for d in range(2,isqrt(q)+1))]
    for n in ns:
        rows=[n-l for l in ps]
        bad=set()
        for q in ps:
            s=q
            while s<=n:
                hits=[x for x in rows if x%s==0]
                if len(hits)==1:bad.add(hits[0]);break
                s*=q
        direct={x for x in rows if any(x%s==0 and sum(y%s==0 for y in rows)==1
                  for q in ps for s in (q,q*q,q**3,q**4,q**5,q**6,q**7,q**8,q**9))}
        assert n<3**10 and direct==bad
