// Generate all normalized sign cubes. Compile with C++17. Redirect stdout to cubes.txt.
#include <map>
#include <functional>
#include <array>
#include <iostream>
#include <set>
#include <vector>
#include <algorithm>
#include <stdexcept>
using namespace std;
using Grid=array<int,16>;
int bits(unsigned x){return __builtin_popcount(x);}
void check(bool ok){if(!ok)throw runtime_error("certificate mismatch");}
// Every difference between rows (or columns) must consist of pairs mod 5.
bool admissible(const Grid& e){
 for(int i=0;i<4;i++)for(int j=0;j<i;j++){
  int rows=0,cols=0;
  for(int k=0;k<4;k++){
   rows^=1<<((5+e[4*i+k]-e[4*j+k])%5);
   cols^=1<<((5+e[4*k+i]-e[4*k+j])%5);
  }
  if(rows||cols)return false;
 }
 return true;
}
Grid diff(const Grid& a,const Grid& b){
 Grid d;for(int k=0;k<16;k++)d[k]=(a[k]-b[k]+16)%16;return d;
}
bool orth(const Grid& d,int modulus){
 int n[16]={};for(int i:d)n[i]++;
 for(int i=0;i<8;i++)if((n[i]-n[i+8])%modulus)return false;return true;
}
Grid dephase(Grid g){
 Grid d;for(int i=0;i<16;i++)d[i]=(g[i]-g[i/4*4]-g[i%4]+g[0]+32)%16;
 return d;
}
int main(){
 vector<Grid> cores;
 for(int n=0;n<1953125;n++){ // 5^9 dephased exponent matrices
  Grid e{};int x=n;
  for(int i=1;i<4;i++)for(int j=1;j<4;j++){e[4*i+j]=x%5;x/=5;}
  if(admissible(e))cores.push_back(e);
 }
 check(cores.size()==37);
 vector<int> ratios;
 for(int j=0;j<65536;j+=2)if((8-bits(j))%5==0)ratios.push_back(j);
 set<vector<int>> families;
 int full=0;
 long long count=0,even=0;
 for(const auto& e:cores)for(const auto& f:cores){
  Grid base{};
  for(int i=0;i<16;i++)base[i]=10+f[i]-e[i];
  for(int n=0;n<15625;n++){ // 5^6 relative row and column shifts
   count++;
   int x=n,r[4]={},c[4]={},m[20]={};
   for(int i=1;i<4;i++){r[i]=x%5;x/=5;c[i]=x%5;x/=5;}
   // Divide all exponents by the nonzero coset difference first.
   for(int i=0;i<16;i++){
    int a=i/4,b=i%4,t=base[i]+r[a]+c[b];
    m[t%5]|=1<<i;
    m[5+(t-a)%5]|=1<<i;
    m[10+(t+b)%5]|=1<<i;
    m[15+(t+a+b)%5]|=1<<i;
   }
   bool ok=true;
   for(int w:m)if(bits(w)%2){ok=false;break;}
   if(!ok)continue;
   even++;
   bool all=true;for(int w:m)if(!w)all=false;
   full+=all;
   vector<int> good;
   for(int s:ratios){
    int d=(16-2*bits(s))/5;
    if(d&&!all)continue;
    bool ok=true;
    for(int w:m)if(bits(w)-2*bits(w&s)!=d){ok=false;break;}
    if(ok)good.push_back(s);
   }
   if(!good.empty())families.insert(good);
  }
 }
 set<vector<int>> cubes;
 int maxGroups=0;
 for(auto g:families)for(int x:g){
  // Class zero contains position (0,0). Classes 1..3 may be empty.
  for(int a:g)for(int b:g)for(int c:g){
   int y=a^x,z=b^x,w=c^x;
   if((y&z)||(z&w)||(y&w))continue;
   bool ok=true;
   for(int mask:{y^z,y^w,z^w,y^z^w})
    if(!binary_search(g.begin(),g.end(),x^mask))ok=false;
   if(!ok)continue;
   if(z&&!y)continue;
   if(w&&!z)continue;
   if(z&&z<y)continue;
   if(w&&w<z)continue;
   // Four distinct sign classes are necessarily whole rows.
   if(w){
    check(y==0x00f0&&z==0x0f00&&w==0xf000);
    for(int row=0;row<4;row++){
     int b=(x>>(4*row))&15;
     check(b==6||b==9);
    }
   }
   vector<int> t;for(int u:{0,y,z,w,y^z,y^w,z^w,y^z^w})t.push_back(x^u);
   sort(t.begin(),t.end());t.erase(unique(t.begin(),t.end()),t.end());cubes.insert(t);
  }
 }
 for(auto &g:families)check(g.size()<=11);
 for(auto &t:cubes){for(int i:t)cout<<i<<" ";cout<<"\n";}
}
