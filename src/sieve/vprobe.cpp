#define main packed_main
#include "vector.cpp"
#undef main
int main(){
 alignas(64) u64 p[8];unsigned n=0;
 while(std::cin>>p[n]){
   if(++n==8){auto v=classify(p);for(auto t:v)std::cout<<t<<'\n';n=0;}
 }
 if(n){for(unsigned i=n;i<8;++i)p[i]=p[n-1];auto v=classify(p);for(unsigned i=0;i<n;++i)std::cout<<v[i]<<'\n';}
}
