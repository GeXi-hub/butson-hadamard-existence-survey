// g++ -O3 -std=c++17 pairs.cpp -o pairs && ./pairs
#include <array>
#include <algorithm>
#include <iostream>
#include <vector>
#include <set>
#include <map>
#include <fstream>
#include <unordered_map>
#include <stdexcept>
using namespace std;
constexpr int N=512;
using V=array<unsigned short,16>;
void check(bool b){if(!b)throw runtime_error("failed");}
V sub(const V&a,const V&b){V w;for(int i=0;i<16;i++)w[i]=(a[i]-b[i])&(N-1);return w;}
V proj(const V&a){V w;for(int i=0;i<16;i++)w[i]=(a[i]-a[i/4*4])&(N-1);return w;}
struct Hash{size_t operator()(const V&v)const{
 size_t h=0; for(auto x:v)h=h*1000003+x;return h^(h>>23);
}};
bool orth(const V&y){
 static int seen[N/2],val[N/2],epoch=0; ++epoch;

 for(int a:y){
  int b=a%(N/2);
  if(seen[b]!=epoch){seen[b]=epoch;val[b]=0;}
  val[b]+=(a<N/2?1:-1);
 }

 for(int a:y)if(val[a%(N/2)]%5)return false;
 return true;
}
bool low(const V&v){for(int a:v)if(a%(N/4))return false;return true;}
int main(){
 V R{},zero{};for(int i=0;i<16;i++)R[i]=(i%4==1||i%4==2)?N/2:0;
 ifstream f("lines.txt");
 set<V> all;
 for(int j=0;j<33;j++){
  int a[16],d[16];for(int&x:a)f>>x;for(int&x:d)f>>x;check(bool(f));
  for(int t=0;t<N;t++){
   V x;for(int k=0;k<16;k++)x[k]=(a[k]*(N/2)+d[k]*t)&(N-1);
   if(proj(x)!=R)all.insert(x);
  }
 }
 vector<V> L(all.begin(),all.end());
 check(L.size()==33*N-55);
 unordered_map<V,int,Hash> fibers;
 for(auto &x:L){check(proj(x)!=zero);check(++fibers[proj(x)]<=2);}
 // Count L-L witnesses by shift up to sign. Equal endpoints are
 // excluded. The other possible endpoints are of mixed row/line type.
 unordered_map<V,int,Hash> count;
 map<V,set<V>> small;
 long long accepted=0;
 for(int i=0;i<(int)L.size();i++)for(int j=0;j<i;j++){
  V y=sub(L[i],L[j]);
  if(!orth(y))continue;
  V ny=sub(zero,y);
  if(proj(y)==zero)continue;
  ++accepted;
  if(low(y)){small[y].insert(L[i]);small[ny].insert(L[j]);continue;}
  ++count[min(y,ny)];
 }
 cout<<"accepted "<<accepted<<" high shifts up to sign "<<count.size()<<endl;
 int mx=0;
 for(auto &p:count){
  V r=proj(p.first);int n=p.second;
  auto it=fibers.find(sub(R,r));if(it!=fibers.end())n+=it->second;
  it=fibers.find(sub(r,R));if(it!=fibers.end())n+=it->second;
  if(n>mx){mx=n;if(mx>4){cerr<<"COUNTEREXAMPLE necessary-shift count "<<mx<<": ";for(int z:p.first)cerr<<z<<" ";cerr<<endl;}}
 }
 cout<<"maximum high-shift candidates "<<mx<<endl;
 check(mx<=4);
}
