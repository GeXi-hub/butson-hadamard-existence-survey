#include <cstdio>
#include <string>
#include <cassert>
#include <vector>
using namespace std;
int main(){for(int p:{71,89}){
 int n=p*32; vector<unsigned char>E(n*n);FILE*f=fopen(("mat"+to_string(p)).c_str(),"rb");assert(f&&fread(E.data(),1,n*n,f)==n*n);
 for(int i=1;i<n;i++)for(int j=0;j<i;j++){
 int cnt[90]={};
 for(int k=0;k<n;k++){int d=E[i*n+k]-E[j*n+k];cnt[d+(d<0?p:0)]++;}
 for(int k=0;k<p;k++)assert(cnt[k]==32);}
 printf("%d passed %d\n",p,n*(n-1)/2);
}}
