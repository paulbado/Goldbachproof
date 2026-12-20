// Standalone finite check at the prescribed heights, h = 0.
// g++ -std=c++17 -O3 -fopenmp -Wall -Wextra point_billion.cpp -o /tmp/point_billion
// OMP_NUM_THREADS=6 /tmp/point_billion
// Without OpenMP the same calculation runs serially.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error "The checks use assertions"
#endif
using namespace std;
using u64 = uint64_t;
using u32 = uint32_t;
using u16 = uint16_t;
constexpr u64 B=2000000000, A=B*B;
constexpr u32 H=1000000000;                 // number of even heights
constexpr u64 first=A+2, last=A+2ULL*H;
constexpr u32 rightmost=400099999;
constexpr u64 low=first-rightmost, high=last-3; // both odd
constexpr u32 chunk=1U<<19;
static_assert((B+1)*(B+1)>high && low>B);
static_assert((high-low)/2<UINT32_MAX && rightmost<B);

struct Summary {
    u64 total=0;
    u32 minimum=UINT32_MAX, minpos=0; // minimum count and first occurrence
    u32 worst=0, worstpos=0;          // largest least summand and first occurrence
};

void band(const vector<bool>& small, const vector<bool>& big, u32 lo, u32 hi){
    assert(lo>=3 && (lo&1) && (hi&1) && hi<=rightmost && hi>=lo);
    const u32 w=(hi-lo)/2;
    vector<u16> offset;
    assert(w<65535);
    for(u32 j=0;j<=w;++j)
        if(small[(lo+2*j)/2]) offset.push_back(j);
    assert(!offset.empty() && offset.size()<65535);
    u32 nblocks=(H+chunk-1)/chunk;
    vector<Summary> part(nblocks);
    const u64 base=(first-hi-low)/2;
    assert(base+H+w<=big.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(u32 b=0;b<nblocks;++b){
        const u32 a=b*chunk, n=min(H-a,chunk);
        // q=first+2*a-hi+2*j, ell=lo+2*k
        // q+ell=first+2*(a+j+k-w). Retain n target positions.
        vector<u16> count(n+2*w), least(n+2*w,UINT16_MAX);
        for(u32 j=0;j<n+w;++j) if(big[base+a+j]){
            u16 *c=count.data()+j, *l=least.data()+j;
            for(u16 k:offset) {
                ++c[k];
                // The last representation for each position uses the largest q.
                l[k]=k;
            }
        }
        Summary r;
        for(u32 i=0;i<n;++i){
            u32 mass=count[i+w], k=least[i+w];
            assert(mass>0 && mass<=offset.size() && k<=w);
            r.total+=mass;
            if(mass<r.minimum){r.minimum=mass;r.minpos=a+i;}
            if(lo+2*k>r.worst){r.worst=lo+2*k;r.worstpos=a+i;}
        }
        part[b]=r;
    }
    Summary r;
    for(const Summary& s:part){
        r.total+=s.total;
        if(s.minimum<r.minimum){r.minimum=s.minimum;r.minpos=s.minpos;}
        if(s.worst>r.worst){r.worst=s.worst;r.worstpos=s.worstpos;}
    }
    // Check both extremal heights again with the summands in increasing order.
    for(u32 i:{r.minpos,r.worstpos}){
        const u64 N=first+2ULL*i;
        u32 c=0, f=0;
        for(u32 p=lo;p<=hi;p+=2) if(small[p/2] && big[(N-p-low)/2]){
            if(!f) f=p;
            ++c;
        }
        if(i==r.minpos) assert(c==r.minimum);
        if(i==r.worstpos) assert(f==r.worst);
    }
    cout<<"range "<<lo<<".."<<hi<<", prime indices "<<offset.size()
        <<", representations "<<r.total<<", min "<<r.minimum<<" at "
        <<first+2ULL*r.minpos<<", largest minimum "<<r.worst<<" at "
        <<first+2ULL*r.worstpos<<endl;
}

int main(){
    vector<bool> small(B/2,true), big((high-low)/2+1,true);
    small[0]=false;
    for(u64 p=3;p*p<=B;p+=2) if(small[p/2])
        for(u64 j=p*p/2;j<small.size();j+=p) small[j]=false;
    u64 np=1;
    for(u64 p=3;p<=B;p+=2) if(small[p/2]){
        ++np;
        u64 delta=(p-low%p)%p;
        if(delta&1) delta+=p;
        for(u64 j=delta/2;j<big.size();j+=p) big[j]=false;
    }
    cout<<"N "<<first<<".."<<last<<" step 2, count "<<H<<endl;
    cout<<"primes through "<<B<<" = "<<np<<"; primes in ["<<low<<","<<high
        <<"] = "<<count(big.begin(),big.end(),true)<<endl;
    band(small,big,3,9999);
    band(small,big,400000001,rightmost);
}
