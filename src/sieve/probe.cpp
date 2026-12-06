#define main scalar_main
#include "frobenius.cpp"
#undef main
int main(){u64 p;while(std::cin>>p)std::cout<<degree_one(p)<<'\n';}
