import numpy as np
import random, math
rng=random.Random(20270102)
count=0
for P in (31,101,499,1009,4001):
    ip=[(i-1)//2 for i in range(3,P+1,2) if all(i%d for d in range(3,math.isqrt(i)+1,2))]
    B=(P-1)//2
    for A in (1,2,B//4,B//2,B,B+1):
        M=A+B-1
        U=np.zeros(M); U[:A]=1
        I=np.zeros(M); I[[j%M for j in ip]]=1
        Uhat=np.fft.fft(U)/A; Ihat=np.fft.fft(I)/len(ip)
        base=(abs(Uhat*Ihat)**2).sum()
        s,t=sorted((A,B))
        # compute ideal exact overlap directly, avoiding cyclic endpoint issues.
        overlap=np.convolve(np.ones(A),np.ones(B))
        ideal=M*(overlap@overlap)/(A*B)**2
        assert abs(ideal-M*(s*s*t-s**3/3+s/3)/(A*B)**2)<1e-10
        for _ in range(20):
            indices=sorted(set([0,A-1]+[j for j in range(A) if rng.random()<.25]))
            E=np.zeros(M); E[indices]=1
            Eh=np.fft.fft(E)/len(indices)
            assert max(abs(Eh[1]),abs(Eh[2]))>=1/3-1e-12
            rho=max(abs(Eh[1:]-Uhat[1:]))
            energy=(abs(Eh*Ihat)**2).sum()
            assert math.sqrt(max(0,energy-1))<=math.sqrt(max(0,base-1))+rho*math.sqrt(M/len(ip)-1)+1e-10
            count+=1
print(f"{count} clusters passed geometric obstruction, relative energy triangle bound and exact ideal comparator")
