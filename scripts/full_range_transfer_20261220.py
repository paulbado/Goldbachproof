"""All prime moduli above the square root. Directed enclosures only."""
from contextlib import redirect_stdout
from io import StringIO

if not __debug__:
    raise RuntimeError("Run without -O")

with redirect_stdout(StringIO()):
    from residual_band_20261220 import (
        Q, K0, U, PU, L, PL, prefix, C, up, fmt, level, cuts, gains
    )

profiles = {
    4: [125,117,112,108,105,105,100,95,91,86,82,79,75,72,69],
    5: [124,115,111,106,102,102,97,92,87,83,79,75,72,69,65],
    6: [124,116,111,106,102,102,97,92,87,82,78,74,71,67,64],
}


def counts(above):
    g = 18000
    n = 16*g
    old = [0]*g+[C]*(n+1-g)
    out = {b: [Q(0),Q(1)] for row in profiles.values() for b in row}
    for j in range(2,16):
        new = [0]*(n+1)
        for i in range(j*g+1,n+1):
            r = i-g
            inc = up(old[r],r-1) if above else old[r-1]//r
            new[i] = new[i-1]+inc
        old = new
        for b in out:
            x = up(1000*g,b) if above else 1000*g//b
            out[b].append(Q(old[x],C))
    return out


low, high = counts(False), counts(True)


def pieces(k, upper):
    # Below 2/3 use just max(1-t, (6-k-3t)/6).
    split = k/3
    result = [(Q(1,2),split,Q(1),Q(1))]
    if not upper:
        return result+[(split,k/2,1-k/6,Q(1,2)),(k/2,Q(1),1-2*k/9,Q(7,18))]
    result.append((split,Q(2,3),1-k/6,Q(1,2)))
    for left,right,line in zip(cuts,cuts[1:],gains):
        l,r = max(Q(2,3),k*left), min(Q(1),k*right)
        if r>l:
            result.append((l,r,level(k,Q(0),line),Q(1,2)-Q(line[1],line[2])))
    return result


def integral(k,j,upper):
    values,totals = (U,PU) if upper else (L,PL)
    width = acc = Q(0)
    improved = not upper and k<=Q("1.80")
    for left,right,alpha,slope in pieces(k,upper or improved):
        for i in range(int(30*left),min(30,int(30*right)+1)):
            l,r=max(left,Q(i,30)),min(right,Q(i+1,30))
            if r<=l:
                continue
            b = profiles[j][i-15]
            y = Q(1000,b)
            hi,lo=y*(alpha-slope*l),y*(alpha-slope*r)
            assert 2<lo<hi<=10
            if improved:
                assert lo>3
            elif not upper and r>k/2:
                assert b<=100
            acc+=(prefix(values,totals,hi)-prefix(values,totals,lo))/slope
            width+=r-l
    assert width == Q(1,2)
    return acc


grid=3000
for j,row in profiles.items():
    rlo=sum(sum(low[b][2:j+1]) for b in row)/30
    rhi=sum(sum(high[b][2:j+1]) for b in row)/30
    tail=sum(high[min(row)][j+1:])
    print("through",j,"reference",fmt(rlo,False),fmt(rhi),"tail",fmt(tail))
    # W >= actual - loss, uniformly within each K-cell.
    loss,i=max((integral(Q(n+1,grid),j,True)-Q(n,grid)+Q(1,2),n)
               for n in range(5*grid//3,2*grid))
    assert loss/rlo < {4:Q(".82"),5:Q(".791"),6:Q(".787")}[j]
    assert rlo-loss > {4:Q(".4439"),5:Q(".5547"),6:Q(".5744")}[j]
    assert rlo > {4:Q("2.46271"),5:Q("2.65270"),6:Q("2.69070")}[j]
    assert rhi < {4:Q("2.46285"),5:Q("2.65286"),6:Q("2.69087")}[j]
    assert loss < {4:Q("2.018807028"),5:Q("2.097962596"),6:Q("2.116302127")}[j]
    if j==6:
        assert Q(".75223") < 1-Q(2,3)/rlo <= 1-Q(2,3)/rhi < Q(".75225")
        assert 2*Q(max(row),1000)<Q(23,90)
        assert Q(".8")*rlo-loss > Q(".0362")
    print("upper loss",fmt(loss),"worst cell",i,"ratio",fmt(loss/rlo),
          "min deficit at failure",fmt(rlo-loss,False))
    floors = {4:[4759,4646,3557,964], 5:[6674,6594,5817,3863],
              6:[7121,7049,6343,4532]}
    for k,minimum in zip((K0,Q('1.68'),Q('1.8'),Q(2)),floors[j]):
        mass=integral(k,j,False)-(k-Q(1,2))*(1+tail)
        assert mass/rhi > Q(minimum,10000)
        print("K <=",k,"actual lower",fmt(mass,False),"ratio",fmt(mass/rhi,False))
