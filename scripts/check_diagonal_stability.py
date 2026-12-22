"""Small experiments with the supported majorant in the stability note.

Uses the standard library and check_lifted_prime_pairs.py. No parity or
primality prediction is inferred from a test run.
"""
from cmath import exp
from math import ceil, isclose, log, pi, sqrt
from check_lifted_prime_pairs import primes, coefficients, integral


def trial(P,N,v,H):
    assert P**5 <= N**3 and N % 2 == 0
    L = log(P)
    left = [0.] + [float(v[n] and n>2)*log(n) for n in range(1,P+1)]
    right = [0.] + [v[N-m]*log(N-m) for m in range(1,P+1)]
    block_size = P // 2
    blocks = [(1,1+block_size),(1+block_size,P+1)]
    edited = [0.]*(P+1)
    worst = 1.
    for i,j in blocks:
        total = sum(right[i:j])
        rem = sum(right[m] for m in range(i,j) if left[m]==0)
        if rem <= 0:
            return None
        scale = total/rem
        worst = max(worst,scale)
        for m in range(i,j):
            edited[m] = 0 if left[m] else right[m]*scale
        assert isclose(total,sum(edited[i:j]),rel_tol=1e-12)
    assert all(not edited[m] or (not left[m] and v[N-m]) for m in range(1,P+1))
    q = 2*max(1,ceil(P/(2*H)))
    assert q < P
    base, alt = coefficients(P,left,right,q), coefficients(P,left,edited,q)
    D = sum(x*y for x,y in zip(left,right))/P
    assert abs(base.get(0,0)-q*D/P) < 1e-9 and alt.get(0,0)==0
    coeff = {k:base.get(k,0)-alt.get(k,0) for k in set(base)|set(alt) if k}
    edge = pi*P/q
    assert abs(integral(base,P,q,edge)-D) < 1e-9
    assert abs(integral(alt,P,q,edge)) < 1e-9
    energy = P/q*sum(x*x for x in coeff.values())
    size = 2*(P//q)+1
    sample = sum(abs(sum(c*exp(2j*pi*k*r/size) for k,c in coeff.items()))**2
                 for r in range(size))
    assert abs(P/q*sample/size-energy) < 1e-9
    if not D:
        return worst,D,0.,0.
    # Ratio of the L1 upper estimate to the exact diagonal, and the
    # normalized maximum perturbation of a nonzero shift.
    return worst,D,sqrt(P/q*energy)/D,max(map(abs,coeff.values()),default=0.)*P/q


def main():
    ok = failure = zero = large = 0
    for P in (23,47,101,211,401,1291,4201,10007):
        start = 2*int(P**(5/3)/2)+2
        v = primes(start+P+60)
        results = []
        for N in range(start,start+60,2):
            out = trial(P,N,v,log(P)**1.5)
            if out is None:
                failure += 1
                continue
            ok += 1
            zero += out[1] == 0
            large += out[2] >= 1
            results.append(out)
        print(P,len(results),tuple(round(max(x),5) for x in zip(*results)))
    print("verified, unavailable redistribution, zero diagonal, ratio >= 1:",
          ok,failure,zero,large)


if __name__ == "__main__":
    main()
