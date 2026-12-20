// Independent direct check of seven NTT output positions.
// g++ -std=c++17 -O3 -fopenmp -Wall -Wextra check_witness_direct.cpp -o /tmp/checkdirect
// OMP_NUM_THREADS=6 /tmp/checkdirect
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using std::vector;
using u64=std::uint64_t;
using u32=std::uint32_t;
constexpr u64 bound=2000000011;
constexpr u32 cap=201326595, B=307;
constexpr u64 heights[]={
    4000000044000000122ULL,4000000044000000124ULL,4000000044022369742ULL,
    4000000044033554554ULL,4000000044067108982ULL,4000000044067108984ULL,
    4000000044033857026ULL};
constexpr u32 expected[]={1791597,1901765,1798233,1904462,1791800,1890950,1786578};

// Segment all integers into blocks of size 2^20. This sieve includes 2.
vector<u32> primes(){
    vector<u32> initial;
    for(u32 p=2;u64(p)*p<=bound;++p){
        bool is=true;
        for(u32 d:initial){
            if(d*d>p)break;
            if(!(p%d)){is=false;break;}
        }
        if(is)initial.push_back(p);
    }
    vector<u32> out;
    out.reserve(100000000);
    const u32 segment=1U<<20;
    vector<unsigned char> composite(segment);
    for(u64 a=2;a<=bound;a+=segment){
        std::fill(composite.begin(),composite.end(),0);
        for(u64 p:initial){
            for(u64 j=std::max(p*p,((a+p-1)/p)*p);j<a+segment;j+=p)
                composite[j-a]=1;
        }
        for(u32 i=0;i<segment && a+i<=bound;++i)
            if(!composite[i])out.push_back(a+i);
    }
    assert(out.size()==98222288 && out.back()==bound);
    return out;
}
u32 count(const vector<u32>& pr,u64 N){
    assert(N%2==0 && N<(bound+1)*(bound+1) && (N-cap)/B>bound);
    // For a prime index l, its odd complement m=N-l is b*q with b<=307,
    // q prime iff its <=307-smooth part is at most 307 and m is not
    // divisible by any prime in (307,bound].
    vector<unsigned char> ok(cap+1,1);
    for(u32 p:pr){
        if(p<=B)continue;
        // Traverse l directly, including even entries that will be ignored.
        for(u64 l=N%p;l<=cap;l+=p)ok[l]=0;
    }
    u32 result=0;
    for(u32 l:pr){
        if(l>cap)break;
        if(l==2 || !ok[l])continue;
        u64 m=N-l;
        u32 b=1;
        for(u32 p:pr){
            if(p>B || b>B)break;
            while(b<=B && m%p==0){m/=p;b*=p;}
        }
        if(b<=B)++result;
    }
    return result;
}
int main(){
    auto pr=primes();
    u32 actual[7]={};
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<7;++i)actual[i]=count(pr,heights[i]);
    for(int i=0;i<7;++i){
        std::printf("height %llu, witnesses %u\n",(unsigned long long)heights[i],actual[i]);
        assert(actual[i]==expected[i]);
    }
}
