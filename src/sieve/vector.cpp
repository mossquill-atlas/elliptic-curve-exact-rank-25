#include <immintrin.h>
#include <omp.h>
#include <cstdint>
#include <vector>
#include <array>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <stdexcept>
#include <cmath>

#include "vector_consts.h"
using u64=uint64_t;using I=__m512i;using F=__m512d;using Mask=__mmask8;
using Row=std::array<u64,4>;constexpr unsigned bins=4096;
static inline I ci(u64 x){return _mm512_set1_epi64(x);}
static inline F cf(double x){return _mm512_set1_pd(x);}
static inline F choose(Mask m,F a,F b){return _mm512_mask_blend_pd(m,b,a);}
static inline I sel(Mask m,I a,I b){return _mm512_mask_blend_epi64(m,b,a);}
static inline F nearest(F x){return _mm512_roundscale_pd(x,_MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);}
struct Mod{
  F p,rec;I pi,inv,two,one,minus;
  Mod(I pp):p(_mm512_cvtepu64_pd(pp)),rec(cf(1.)/p),pi(pp){
    I x=_mm512_xor_si512(pp+pp+pp,ci(2));for(int i=0;i<4;++i)x=x*(ci(2)-pp*x);inv=ci(0)-x;
    F R=cf(0x1p52);F rr=_mm512_fnmadd_pd(nearest(R*rec),p,R);rr=choose(_mm512_cmplt_pd_mask(rr,cf(0)),rr+p,rr);
    one=_mm512_cvtpd_epi64(rr);two=one+one;two=sel(_mm512_cmpge_epu64_mask(two,pi),two-pi,two);minus=pi-one;
  }
  inline I mul(I a,I b)const{
    I lo=_mm512_madd52lo_epu64(ci(0),a,b);
    I hi=_mm512_madd52hi_epu64(ci(0),a,b);
    I k=_mm512_madd52lo_epu64(ci(0),lo,inv);
    I v=_mm512_madd52hi_epu64(hi,k,pi);
    v=_mm512_mask_add_epi64(v,_mm512_cmpneq_epi64_mask(lo,ci(0)),v,ci(1));
    return sel(_mm512_cmpge_epu64_mask(v,pi),v-pi,v);
  }
  inline I sub(I a,I b)const{return _mm512_mask_add_epi64(a-b,_mm512_cmplt_epu64_mask(a,b),a-b,pi);}
  inline F fm(F a,F b)const{
    F h=a*b,l=_mm512_fmsub_pd(a,b,h),q=nearest(h*rec);
    F v=_mm512_fnmadd_pd(q,p,h)+l;return choose(_mm512_cmplt_pd_mask(v,cf(0)),v+p,v);
  }
  template<size_t n>F reduce(const int (&a)[n])const{
    F z=cf(a[0]);
    for(size_t j=1;j<n;++j){
      F h=z*cf(0x1p26),v=_mm512_fnmadd_pd(nearest(h*rec),p,h)+cf(a[j]);
      v=choose(_mm512_cmplt_pd_mask(v,cf(0)),v+p,v); z=choose(_mm512_cmple_pd_mask(p,v),v-p,v);
    }
    return z;
  }
  F inverse(F a)const{
    F b=p,x=cf(1),y=cf(0);Mask m;
    while((m=_mm512_cmplt_pd_mask(cf(0),a))){
      F q=_mm512_floor_pd(_mm512_mask_div_pd(cf(0),m,b,a)),rem=_mm512_fnmadd_pd(q,a,b);
      F next=_mm512_fnmadd_pd(q,x,y);
      b=choose(m,a,b);a=choose(m,rem,a);y=choose(m,x,y);x=choose(m,next,x);
    }
    return choose(_mm512_cmplt_pd_mask(y,cf(0)),y+p,y);
  }
};
static u64 mul0(u64 x,u64 y,u64 p){return ((__uint128_t)x*y)%p;}
static u64 pow0(u64 x,u64 k,u64 p){u64 v=1;for(;k;k>>=1,x=mul0(x,x,p))if(k&1)v=mul0(v,x,p);return v;}
static std::array<int,8> classify(const u64 *pr){
  I pi=_mm512_loadu_si512(pr);Mod m(pi);F P=m.reduce(pp),Q=m.reduce(qq);
  F b=m.fm(m.fm(P,P),P),a=m.fm(Q,Q);
  F t=m.fm(a,m.inverse(b))-cf(2);t=choose(_mm512_cmplt_pd_mask(t,cf(0)),t+m.p,t);
  I T=_mm512_cvtpd_epi64(m.fm(t,_mm512_cvtepu64_pd(m.one)));
  alignas(64) u64 ns[8];
  for(unsigned i=0;i<8;++i)ns[i]=(pr[i]%3==1?pr[i]-1:pr[i]+1)/3;
  I exp=_mm512_load_si512(ns);
  // Start at V_0,V_1. Leading zero bits leave this pair fixed.
  I v=m.two,w=T;const int high=63-__builtin_clzll(ns[7]|ns[0]);
  for(int bit=high;bit>=0;--bit){
    Mask active=_mm512_test_epi64_mask(exp,ci(u64(1)<<bit));
    I middle=m.sub(m.mul(v,w),T),side=sel(active,w,v);
    side=m.sub(m.mul(side,side),m.two);v=sel(active,middle,side);w=sel(active,side,middle);
  }
  Mask sp=_mm512_cmpeq_epi64_mask(v,m.two),in=_mm512_cmpeq_epi64_mask(v,m.minus);
  Mask except=_mm512_cmpeq_pd_mask(P,cf(0))|_mm512_cmpeq_pd_mask(Q,cf(0));
  std::array<int,8> out;
  for(unsigned i=0;i<8;++i){
    out[i]=((sp>>i)&1)?3:((in>>i)&1)?0:1;
    if(except>>i&1){
      alignas(64) double pa[8],qa[8];_mm512_store_pd(pa,P);_mm512_store_pd(qa,Q);
      u64 p=pr[i],h=pa[i],q=qa[i];
      if(!h&&!q)throw std::runtime_error("ramification");
      if(!h)out[i]=p%3==2?1:(pow0(q,(p-1)/3,p)==1?3:0);
      else out[i]=pow0(3*h%p,(p-1)/2,p)==1?3:1;
    }
  }
  return out;
}
struct Sink{
  std::vector<Row>& data; alignas(64) u64 p[8];unsigned count=0;
  explicit Sink(std::vector<Row>& d):data(d){}
  inline void add(unsigned n){for(unsigned i=n;i<8;++i)p[i]=p[n-1];auto r=classify(p);
     for(unsigned i=0;i<n;++i){unsigned k=63-__builtin_clzll(p[i]);unsigned j=(p[i]-(u64(1)<<k))>>(k-12);data[k*bins+j][r[i]]++;}}
  void callback(u64 x){p[count++]=x;if(count==8){add(count);count=0;}}
  void flush(){if(count)add(count);count=0;}
};
int main(int argc,char**argv){
 if(argc!=5)return 2;
 u64 lo=std::stoull(argv[1]),hi=std::stoull(argv[2]);int threads=std::stoi(argv[3]);
 if(lo<(1u<<27)||hi>=(u64(1)<<45)||hi<lo||threads<1)throw std::runtime_error("range");
 std::vector<std::vector<Row>> tab(threads,std::vector<Row>(46*bins));
 unsigned root=1; while(u64(root)*root<=hi) ++root;
 std::vector<unsigned char> small(root+1,1);
 std::vector<unsigned> primes;
 for(unsigned p=2;p<=root;++p) if(small[p]){
   if(p!=2) primes.push_back(p);
   if(u64(p)*p<=root) for(unsigned j=p*p;j<=root;j+=p) small[j]=0;
 }
 const u64 chunk=u64(1)<<20;
 #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
 for(u64 s=lo;s<=hi;s+=chunk){
   const u64 first=s|1, last=std::min(hi,s+chunk-1);
   if(first>last) continue;
   std::vector<unsigned char> flags((last-first)/2+1,1);
   for(u64 p:primes){
     if(p*p>last)break;
     u64 m=std::max(p*p,((first+p-1)/p)*p);
     if(!(m&1))m+=p;
     for(u64 i=(m-first)/2;i<flags.size();i+=p) flags[i]=0;
   }
   Sink sink(tab[omp_get_thread_num()]);
   for(u64 i=0;i<flags.size();++i) if(flags[i]) sink.callback(first+2*i);
   sink.flush();
 }
 std::ofstream of(argv[4]);u64 total=0;
 for(size_t j=0;j<tab[0].size();++j){
   Row row={};for(auto& t:tab)for(int c:{0,1,3})row[c]+=t[j][c];
   if(row[0]+row[1]+row[3]){of<<j<<' '<<row[0]<<' '<<row[1]<<' '<<row[3]<<'\n';total+=row[0]+row[1]+row[3];}
 }
 if(!of)throw std::runtime_error("write");
 std::cout<<lo<<" "<<hi<<" "<<total<<" primes\n";
    return 0;
}
