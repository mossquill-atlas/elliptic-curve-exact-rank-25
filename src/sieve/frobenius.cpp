// Counts good rational prime splitting in the specified cubic field. C++17 and OpenMP.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <array>
#include <algorithm>
#include <omp.h>
#include "curve_constants.h"
using u64=uint64_t;
using u128=__uint128_t;
using i64=int64_t;
constexpr unsigned L=12, BINS=1u<<L;
constexpr u64 SEG=1u<<19;
template<size_t n> inline u64 reduce(const u64 (&x)[n],u64 p) {
    u64 v=x[0]%p;
    for(unsigned i=1;i<n;++i) v=((u128(v)<<64)|x[i])%p;
    return v;
}
static inline int jacobi(u64 a,u64 b) {
    unsigned neg=0;
    while(a) {
        unsigned s=__builtin_ctzll(a);a>>=s;
        neg ^= (s&1) & ((b^(b>>1))>>1);
        if(a<b) { neg ^= (a&b)>>1;std::swap(a,b); }
        a-=b;
    }
    return b==1 ? ((neg&1)?-1:1):0;
}
static inline u64 inverse(u64 a,u64 p) {
    i64 x=0,y=1; u64 b=p;
    while(a) {u64 q=b/a,t=b%a; b=a;a=t;i64 z=x-i64(q)*y;x=y;y=z;}
    if(b!=1)throw std::runtime_error("inverse");
    return x<0 ? u64(x+p):u64(x);
}
struct Montgomery {
    u64 p,inv,r,twice;
    explicit Montgomery(u64 n):p(n){
        u64 x=(3*n)^2;
        for(unsigned i=0;i<4;++i)x*=2-n*x;
        inv=0-x;
        r=(u64(0)-p)%p;
        twice=r+r;if(twice>=p)twice-=p;
    }
    inline u64 mul(u64 a,u64 b)const {
        u128 z=u128(a)*b;
        u128 v=u128(u64(z)*inv)*p+z;
        u64 hi=v>>64;return hi>=p?hi-p:hi;
    }
    inline u64 sub(u64 a,u64 b)const{return a>=b?a-b:a+p-b;}
};
static inline int degree_one(u64 p) {
    int sig=jacobi(reduce(disc,p),p);
    if(p%4==3)sig=-sig;
    if(sig<0)return 1;
    if(sig==0)throw std::runtime_error("ramified prime outside small range");
    u64 den=reduce(td,p);
    if(!den) {
        // A smooth prime dividing this denominator divides P. The depressed
        // cubic is Y^3-Q. Rational signs do not change cubeness.
        if(p%3==2)return 1;
        u64 q=reduce(absQ,p),e=(p-1)/3,v=1;
        while(e){if(e&1)v=u128(v)*q%p;q=u128(q)*q%p;e>>=1;}
        return v==1?3:0;
    }
    auto num=reduce(tn,p); if(tn_sign<0 && num)num=p-num;
    Montgomery m(p);
    u64 t=(u128(num)*inverse(den,p)%p)*u128(m.r)%p;
    u64 v=t,w=m.sub(m.mul(t,t),m.twice);
    u64 idx=(p%3==1?p-1:p+1)/3;
    for(u64 bit=u64(1)<<(62-__builtin_clzll(idx));bit;bit>>=1) {
        u64 mid=m.sub(m.mul(v,w),t);
        if(bit&idx) {w=m.sub(m.mul(w,w),m.twice);v=mid;}
        else {v=m.sub(m.mul(v,v),m.twice);w=mid;}
    }
    return v==m.twice?3:0;
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    u64 first=std::stoull(argv[1]),last=std::stoull(argv[2]);
    if(first<10001||last>=u64(1)<<45||last<first)throw std::runtime_error("range");
    int threads=std::stoi(argv[3]);
    unsigned high=1;while(u64(high)*high<=last)++high;
    std::vector<uint8_t> sieve(high+1,1);
    std::vector<unsigned> primes;
    for(unsigned i=2;i<=high;++i)if(sieve[i]){
        if(i!=2)primes.push_back(i);
        if(u64(i)*i<=high)for(unsigned j=i*i;j<=high;j+=i)sieve[j]=0;
    }
    using row=std::array<u64,4>;
    std::vector<std::vector<row>> all(threads,std::vector<row>(46*BINS));
    #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
    for(u64 s=first;s<=last;s+=SEG){
        const u64 lo=s|1, hi=std::min(s+SEG-1,last);
        if(lo>hi)continue;
        std::vector<uint8_t> ok((hi-lo)/2+1,1);
        for(u64 p:primes){if(p*p>hi)break;
            u64 start=std::max(p*p,((lo+p-1)/p)*p);
            if(!(start&1))start+=p;
            for(u64 i=(start-lo)/2;i<ok.size();i+=p)ok[i]=0;
        }
        auto &v=all[omp_get_thread_num()];
        for(u64 i=0;i<ok.size();++i)if(ok[i]){
            u64 p=lo+2*i;unsigned k=63-__builtin_clzll(p);
            unsigned slot=(p-(u64(1)<<k))>>(k-L);
            v[k*BINS+slot][degree_one(p)]++;
        }
    }
    std::ofstream out(argv[4]);u64 total=0;
    for(unsigned j=0;j<all[0].size();++j){
        row s={};for(auto &v:all)for(int h:{0,1,3})s[h]+=v[j][h];
        if(s[0]+s[1]+s[3]){out<<j<<' '<<s[0]<<' '<<s[1]<<' '<<s[3]<<'\n';total+=s[0]+s[1]+s[3];}
    }
    if(!out)throw std::runtime_error("output");
    std::cout<<first<<" "<<last<<" "<<total<<" primes\n";
    return 0;
}
