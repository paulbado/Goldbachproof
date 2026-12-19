// Exact multiple-deficit search. Build with
// g++ -std=c++17 -O3 -march=native -fopenmp deficient_sieve_20261219.cpp -lgmpxx -lgmp -o wall
// ./wall LO HI [number_of_sieving_primes]
// Set WALL_EXTRA=1 to test only the omitted row as an additional pass.
// Does not use FirstFailure or previous-rank conditions.
// Zero exit status certifies the interval if the reported unresolved count is 0.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <omp.h>
using namespace std;
using Int = mpz_class;
using U64 = uint64_t;
using U16 = uint16_t;

static bool prime(int n) {
    if(n<2) return false;
    for(int d=2; d<=n/d; ++d) if(n%d==0) return false;
    return true;
}
static int mod(const Int& v,int p) { return mpz_fdiv_ui(v.get_mpz_t(),p); }
static int power(int c,int e) { int r=1; while(e--) r*=c; return r; }
struct Row {
    int i;
    vector<pair<int,int>> factors;
    U64 count=1;
};
struct State {
    int lo,hi;
    vector<int> I, Q;
    // Each prime divisor of d=N-i with its full exponent divides
    // some |j-i|. Keep exactly the odd part of the lcm of these gaps.
    Row budget(int i) const {
        Row row{i,{},1};
        for(int r:I) {
            int e=0;
            for(int j:I) if(i!=j) {
                int a=0;
                for(int h=abs(i-j); h%r==0; h/=r) ++a;
                e=max(e,a);
            }
            if(e) {
                if(row.count>UINT64_MAX/(e+1)) throw overflow_error("divisor count");
                row.count*=e+1;
                row.factors.emplace_back(r,e);
            }
        }
        return row;
    }
    // Necessary test for every possible P in [lo,hi].
    // Return true on any unexcluded candidate, even without checking
    // PRC or multiple deficits.
    bool possible(const Int& n) const {
        if(n<=lo) return false;
        int largest=1;
        for(int j:I) {
            if(j>=n) break;
            Int m=n-j;
            int omega=0;
            for(int r:I) {
                if(r>=hi || m==1) break;
                while(mpz_divisible_ui_p(m.get_mpz_t(),r)) {
                    mpz_divexact_ui(m.get_mpz_t(),m.get_mpz_t(),r);
                    ++omega;
                    largest=max(largest,r);
                }
            }
            if(m!=1 || omega==1) return false; // this row excludes all remaining ranks
            if(j>=lo && largest<j) {
                #pragma omp critical
                { cerr<<"unexcluded P="<<j<<" N="<<n<<'\n'; }
                return true;
            }
        }
        return false;
    }
};
static void extend_divisors(vector<Int>& a,int r,int e) {
    size_t n=a.size();
    for(int j=1;j<=e;++j) {
        Int f=power(r,j);
        for(size_t k=0;k<n;++k) a.push_back(a[k]*f);
    }
}
static vector<U16> residues(const vector<Int>& a,const vector<int>& q) {
    vector<U16> m(a.size()*q.size());
    for(size_t i=0;i<a.size();++i)
        for(size_t k=0;k<q.size();++k) m[i*q.size()+k]=mod(a[i],q[k]);
    return m;
}
struct Result { U64 total=0,left=0,open=0; };
static constexpr int W=16; // 1024 candidates per vector
struct alignas(64) Mask { U64 bits[W]; };

static Result search(const State& s,const Row& row) {
    vector<Int> a{1},b{1},c{1};
    // Place the factors with the smallest numbers of choices into b first.
    auto fs=row.factors;
    sort(fs.begin(),fs.end(),[](auto x,auto y){return x.second<y.second;});
    for(auto [r,e]:fs) {
        if(b.size()*(e+1)<=64*W) extend_divisors(b,r,e);
        else extend_divisors(a.size()<c.size()?a:c,r,e);
    }
    const int nb=b.size(), nq=s.Q.size();
    if(b.size()*a.size()*c.size()!=row.count) throw logic_error("split");
    if(row.count<250000) {
        U64 left=0,open=0;
        // Small cases do just a short modular test and the exact final test.
        for(const auto& x:a) for(const auto& y:c) for(const auto& z:b) {
            Int n=row.i+x*y*z;
            bool pass=true;
            for(int k=0;k<min(10,nq);++k) {
                int u=mod(n,s.Q[k]);
                if(3<=u && u<=s.lo && prime(u)) { pass=false; break; }
            }
            if(pass){++left;open+=s.possible(n);}
        }
        return {row.count,left,open};
    }
    auto ar=residues(a,s.Q),cr=residues(c,s.Q),br=residues(b,s.Q);
    vector<size_t> off(nq+1,0);
    for(int k=0;k<nq;++k) off[k+1]=off[k]+s.Q[k];
    vector<Mask> kill(off.back(),Mask{});
    #pragma omp parallel for schedule(static)
    for(int k=0;k<nq;++k) {
        int q=s.Q[k];
        vector<int> inv(q);
        inv[1]=1;
        for(int i=2;i<q;++i) inv[i]=q-(q/i)*inv[q%i]%q;
        for(int l=0;l<nb;++l) {
            int v=inv[br[l*nq+k]]; // q>hi implies gcd(b[l],q)=1
            U64 bit=U64(1)<<(l%64);
            for(int j:s.I) {
                if(j>s.lo) break;
                int u=((q+j-row.i)*v)%q;
                kill[off[k]+u].bits[l/64]|=bit;
            }
        }
    }
    Mask valid{};
    for(int l=0;l<nb;++l) valid.bits[l/64]|=U64(1)<<(l%64);
    U64 left=0,open=0;
    #pragma omp parallel for reduction(+:left,open) schedule(dynamic,1)
    for(size_t ia=0;ia<a.size();++ia) {
        const U16 *pa=&ar[ia*nq];
        for(size_t ic=0;ic<c.size();++ic) {
            const U16 *pc=&cr[ic*nq];
            Mask alive=valid;
            for(int k=0;k<nq;++k) {
                unsigned u=(unsigned(pa[k])*pc[k])%unsigned(s.Q[k]);
                const auto& remove=kill[off[k]+u];
                U64 any=0;
                for(int w=0;w<W;++w) {alive.bits[w]&=~remove.bits[w];any|=alive.bits[w];}
                if(any==0) break;
            }
            for(int w=0;w<W;++w) {
                U64 m=alive.bits[w];
                while(m) {
                    int l=64*w+__builtin_ctzll(m);
                    ++left;
                    open+=s.possible(row.i+a[ia]*c[ic]*b[l]);
                    m&=m-1;
                }
            }
        }
    }
    return {row.count,left,open};
}
int main(int argc,char**argv) {
    if(argc!=3 && argc!=4) return 2;
    State s{atoi(argv[1]),atoi(argv[2]),{},{}};
    int nq=argc==4?atoi(argv[3]):90;
    if(s.lo<5 || s.hi<s.lo || s.hi>700 || nq<1 || nq>250) return 2;
    for(int i=3;i<=s.hi;++i) if(prime(i)) s.I.push_back(i);
    for(int q=s.hi+1;int(s.Q.size())<nq;++q) if(prime(q)) s.Q.push_back(q);
    if(s.Q.back()>=32768) return 2;
    vector<Row> rows;
    for(int i:s.I) rows.push_back(s.budget(i));
    sort(rows.begin(),rows.end(),[](const Row& x,const Row& y){
        return x.count!=y.count?x.count>y.count:x.i<y.i;
    });
    // With at least two deficient rows, one must differ from this skipped row.
    cout<<"ranks "<<s.lo<<".."<<s.hi<<" skip "<<rows[0].i<<" sieve "<<nq<<endl;
    if(getenv("WALL_EXTRA")) {
        auto r=search(s,rows.front());
        cout<<"extra row "<<rows.front().i<<" divisors "<<r.total<<" tested exactly "<<r.left
            <<" unresolved "<<r.open<<endl;
        return r.open?1:0;
    }
    Result t;
    for(size_t j=1;j<rows.size();++j) {
        auto r=search(s,rows[j]);
        if(t.total>UINT64_MAX-r.total) throw overflow_error("total");
        t.total+=r.total; t.left+=r.left; t.open+=r.open;
        if(getenv("WALL_VERBOSE"))
            cerr<<rows[j].i<<" "<<r.total<<" "<<r.left<<" "<<r.open<<endl;
    }
    cout<<"divisors "<<t.total<<" tested exactly "<<t.left<<" unresolved "<<t.open<<endl;
    return t.open?1:0;
}
