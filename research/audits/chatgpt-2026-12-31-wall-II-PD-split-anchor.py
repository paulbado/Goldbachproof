from fractions import Fraction as F
import random
def exact():
    lo,hi=F(5,3),F(42,25); p=F(9,20)
    cmin,cmax=lo-F('.65'),hi-F('.55')
    assert (cmin,cmax)==(F(61,60),F(113,100))
    q=1+2*(cmax-1); H=q/(1-hi/2)
    assert H==F(63,8)
    R=H*(hi/2)**2
    assert R==F('5.5566') and R+F(13,2)<13
    mixed=(1-p)*F(21,4)+p*13
    assert mixed==F(699,80)<F(10000,799)
    product=(1-p)*F(35,16)+p*(2+q)
    assert product<F('2.671')<4
    added=H*(hi-F('1.55'))
    assert added==F(819,800)
    band=1-p+p*(F(15,2)+added)
    other=(1-p)*F(25,8)+p*(1+added)
    assert band==F('4.3856875')<F(40,9)<F(36,7) and other<4
    assert 2/(F(1,2)-(lo-F('1.364')))-F('1.9683')>F('8.16')
    lower=p*F(8,10)*F(2,33); slab=p*F(1,10)*F(11,666)
    assert lower==F(6,275) and slab==F(33,44400)>F('.00074')
    assert F('.57')+F('.62')>hi-F(1,2)
    assert F('.65')<lo-1 and F('.666')<lo-1
    assert F('.64')+F('.655')==F('1.295')
    assert F('.65')+F('.666')<F('1.414')
    print('pair cap',mixed,'product cap',product,'single caps',band,other,'event lowers',lower,slab)
def diagnostic(K,n=60000,seed=20261231):
    r=random.Random(seed); h=l=both=slab=edits=0
    for _ in range(n):
        B=r.random()<.45
        T=r.uniform(.55,.65) if B else r.uniform(K-1,1)
        high=[T]; low=[]; w=K-T
        while w>1e-12:
            x=w*r.random();w-=x
            (high if x>.5 else low).append(x)
        low.append(w)
        if len(high)>2 or max(high)>1:
            assert B
            S=sum(high); u=r.uniform(S-1,S/2)
            high=[u,S-u]; edits+=1
        assert len(high)<=2 and .5<min(high)<=max(high)<=1
        assert abs(sum(high)+sum(low)-K)<1e-10
        h+=sum(high);l+=sum(low)
        if len(high)==2 and max(high)<K-1:
            both+=1
            slab+=1.295<=sum(high)<=1.414
    print('K',K,'high mean',h/n,'target',K-.5,'low mean',l/n,'event',both/n,'I event',slab/n,'edits',edits/n)
if __name__=='__main__':
    exact()
    for k in (5/3,1.673,1.68):diagnostic(k)
