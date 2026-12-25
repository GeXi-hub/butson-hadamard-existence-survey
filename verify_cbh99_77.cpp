#include <algorithm>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
#ifdef NDEBUG
#error Build with assertions enabled
#endif
using namespace std;
#ifndef MOD
#define MOD 700001149
#endif
using L=long long;
const int P=MOD;
inline int mul(int a,int b){return (L)a*b%P;}
inline int sub(int a,int b){return a>=b?a-b:a-b+P;}
inline int add(int a,int b){return a+b<P?a+b:a+b-P;}
int pw(int x,int e){int r=1;for(;e;e>>=1,x=mul(x,x))if(e&1)r=mul(x,r);return r;}
struct T{int a,b,n,i,j;};
int main(){
 static_assert(P==700001149||P==840002857);
 for (int j=2;j*j<=P;j++) assert(P%j);
 int h=77,g=(P==700001149?2:5),m=3*h;
 assert((P-1)%m==0&&(P-1)%9);
 vector<int> R(m+1);for(int i=0;i<=m;i++)R[i]=pw(g,(P-1)/m*i);
 assert(set<int>(R.begin(),R.end()).size()==m&&R[m]==1);
 int w=R[h],u=R[2*h];
 // Roots of unity are stored as their powers of R[1].
 // T stores (B, formal conjugate of B, product, two exponents).
 // Quotient triples by a common phase and cyclic rotation.
 vector<T> V;
 for(int i=0;i<h;i++)for(int j=0;j<h;j++)if(i||j){
  if(make_pair(i,j)>min(make_pair((j-i+h)%h,(h-i)%h),make_pair((h-j)%h,(i-j+h)%h)))continue;
  int a=add(1,add(mul(w,R[3*i]),mul(u,R[3*j]))),b=add(1,add(mul(u,R[m-3*i]),mul(w,R[m-3*j])));
  assert(a&&b);V.push_back({a,b,mul(a,b),i,j});
 }
 assert(V.size()==1976);
 // Open-addressed table of attainable products C * Cbar.
 int Z=1;while(Z<8*V.size())Z*=2;vector<int> H(Z,-1);
 auto slot=[&](int x){return (unsigned(x)*2654435761U)>>(32-__builtin_ctz(Z));};
 for(T t:V){int i=slot(t.n);while(H[i]!=-1&&H[i]!=t.n)i=(i+1)&(Z-1);H[i]=t.n;}
 L count=0,hit=0;
 for(auto A:V)for(auto B:V){
  // D=0 has no solution since a primitive cubic root is not a cube in this field.
  int D=sub(B.n,A.n);if(!D)continue;
  // Cramer rule for the third block and its formal conjugate.
  int d=pw(D,P-2),v=mul(sub(0,mul(mul(B.a,B.a),A.b)),d),z=mul(mul(u,mul(mul(A.a,A.a),B.b)),d);
  int vc=mul(sub(0,mul(mul(B.b,B.b),A.a)),d),zc=mul(mul(w,mul(mul(A.b,A.b),B.a)),d);
  for(int k=0;k<m;k++){
   int x=add(mul(v,R[2*k%m]),mul(z,R[m-k])),y=add(mul(vc,R[m-2*k%m]),mul(zc,R[k]));
   int n=mul(x,y),i=slot(n);while(H[i]!=-1&&H[i]!=n)i=(i+1)&(Z-1);
   if(H[i]==-1)continue;
   count++;
   for(T C:V)if(C.n==n){
    int r=mul(x,pw(C.a,P-2)); if(pw(r,m)!=1)continue;
    if(hit++<12)cout<<A.i<<' '<<A.j<<" ; "<<B.i<<' '<<B.j<<" ; "<<k<<" ; "<<C.i<<' '<<C.j<<" ; "<<find(R.begin(),R.end(),r)-R.begin()<<endl;
   }
  }
 }
 assert(hit==0);
 cout<<P<<" PASS h="<<h<<" size "<<V.size()<<" matches "<<count<<" hit "<<hit<<endl;
}
