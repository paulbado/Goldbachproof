"""Independent row budgets and three direct sieve/height checks. Python >= 3.9."""
from math import isqrt, lcm, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
DRIVER = r"""
#define main unused_entry
#include "deficient_sieve_20261219.cpp"
#undef main
int main() {
    for (int H = 5; H <= 700; ++H) if (prime(H)) {
        State s{5,H,{},{}};
        for (int i = 3; i <= H; ++i) if (prime(i)) s.I.push_back(i);
        for (int i : s.I) {
            auto row = s.budget(i);
            Int d=1;
            for(auto [p,e] : row.factors) d*=power(p,e);
            cout << H << " " << i << " " << row.count << " " << d << '\n';
        }
    }
    State s{137,211,{},{}};
    for (int i = 3; i <= s.hi; ++i) if (prime(i)) s.I.push_back(i);
    for (int q = s.hi+1; s.Q.size() < 90; ++q) if (prime(q)) s.Q.push_back(q);
    for (int i : {3,5,179}) {
        auto t=search(s,s.budget(i));
        cout << i << " " << t.total << " " << t.left << " " << t.open << '\n';
    }
}
"""

def primes(n):
    a = bytearray([1])*(n+1)
    for r in range(2, isqrt(n)+1):
        if a[r]:
            a[r*r::r] = bytes(1+(n-r*r)//r)
    return [j for j in range(3,n+1) if a[j]]

def budget(i, indices):
    x = lcm(*(abs(i-j) for j in indices if j!=i))
    x //= x & -x
    m = x
    fs = []
    for r in indices:
        if m%r == 0:
            e = 0
            while m%r == 0:
                m //= r
                e += 1
            fs.append((r,e))
    assert m==1
    return x,fs

def direct(i):
    indices = primes(211)
    ranks = {p for p in indices if p>=137}
    base = {p for p in indices if p<=137}
    Q = [p for p in primes(2000) if p>211][:90]
    _,fs = budget(i,indices)
    ds = [1]
    for r,e in fs:
        ds = [d*r**j for j in range(e+1) for d in ds]
    # Compute actual N residues one by one, without modular inverses or bit masks.
    left = unresolved = 0
    for d in ds:
        n = d+i
        if any(n%r in base for r in (Q[:10] if len(ds)<250000 else Q)):
            continue
        left += 1
        candidates = {p for p in ranks if p<n}
        for j in indices:
            if not candidates or j>max(candidates):
                break
            m = n-j
            count = largest = 0
            for r in indices:
                if m==1:
                    break
                while m%r==0:
                    m //= r
                    largest = r
                    count += 1
            candidates = {p for p in candidates if p<j or
                          (m==1 and count!=1 and largest<p)}
        unresolved += bool(candidates)
    return i,len(ds),left,unresolved

def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    with TemporaryDirectory() as tmp:
        source = Path(tmp)/'test.cpp'
        source.write_text(DRIVER)
        binary = Path(tmp)/'audit'
        run(['g++','-std=c++17','-O2','-fopenmp','-fsanitize=undefined',
             '-fno-sanitize-recover=all','-I',str(ROOT),str(source),
             '-lgmpxx','-lgmp','-o',str(binary)],check=True)
        records = iter(run([str(binary)],check=True,capture_output=True,
                           text=True).stdout.splitlines())
    cnt = 0
    for h in primes(700)[1:]:
        indices = primes(h)
        for i in indices:
            x,fs = budget(i,indices)
            assert tuple(map(int,next(records).split())) == (h,i,prod(e+1 for r,e in fs),x)
            cnt += 1
    print('row budgets checked:',cnt)
    for i in (3,5,179):
        expected = direct(i)
        assert expected[-1]==0
        assert tuple(map(int,next(records).split())) == expected
        print('row, divisor count, survivors, unresolved:',*expected)
    assert next(records,None) is None

if __name__ == '__main__':
    main()
