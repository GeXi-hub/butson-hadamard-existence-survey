#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using U=__uint128_t;
U bit(int x){return U(1)<<x;}
int count(U x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
struct Field { int q,p; vector<vector<int>> add,mul;vector<int> inv,chi,neg;
 Field(int Q):q(Q),p(Q==49?7:Q),add(q,vector<int>(q)),mul(add),inv(q),chi(q,-1),neg(q){
 for(int x=0;x<q;x++)for(int y=0;y<q;y++){
 int a=x%p,b=x/p,c=y%p,d=y/p;
 add[x][y]=(a+c)%p+p*((b+d)%p);
 mul[x][y]=((a*c-b*d)%p+p)%p+p*((a*d+b*c)%p);
 if(add[x][y]==0)neg[x]=y;if(mul[x][y]==1)inv[x]=y;
 }for(int x=1;x<q;x++){assert(mul[x][inv[x]]==1);chi[mul[x][x]]=1;}chi[0]=0;}
 int sub(int x,int y){return add[x][neg[y]];}
};
using Pairs=map<U,set<pair<U,U>>>;
vector<int> points(U a,int q){vector<int>v;for(int x=0;x<q;x++)if(a&bit(x))v.push_back(x);return v;}
Pairs transitions(Field &f,const set<U>& pool,int h){Pairs res;int q=f.q;
 for(U A:pool){auto X=points(A,q);for(int b=0;b<q;b++){
 vector<int>pos,neg;for(int x:X){int s=f.chi[f.sub(x,b)];if(s>0)pos.push_back(x);if(s<0)neg.push_back(x);}if(pos.size()<h||neg.size()<h)continue;
 for(int d=1;d<q;d++)for(int c=0;c<q;c++){
 U pi=0,ni=0;for(int x:pos)pi|=bit(f.sub(c,f.mul[d][f.inv[f.sub(x,b)]]));for(int x:neg)ni|=bit(f.sub(c,f.mul[d][f.inv[f.sub(x,b)]]));
 for(U B:pool){if(count(pi&B)<h||count(ni&B)<h)continue;U L=0,R=0;for(int x:pos)if(B&bit(f.sub(c,f.mul[d][f.inv[f.sub(x,b)]])))L|=bit(x);for(int x:neg)if(B&bit(f.sub(c,f.mul[d][f.inv[f.sub(x,b)]])))R|=bit(x);res[A].insert({L,R});}
 }
 }}return res;}
int main(int argc,char**){vector<int> qs={49,53,59,61,67};if(argc>1)qs.push_back(71);for(int q:qs){Field f(q);vector<vector<U>> profiles(q);set<U> pool;int raw=0;
 for(int t=2;t<q;t++)for(int s=0;s<8;s++){
 U A=0;for(int x=0;x<q;x++){int v[3]={f.chi[x],f.chi[f.sub(x,1)],f.chi[f.sub(x,t)]};bool ok=true;for(int j=0;j<3;j++)ok &= v[j]==((s>>j&1)?1:-1);if(ok)A|=bit(x);}if(count(A)<8)continue;raw++;
 // Deliberately no projective normalization or orbit reduction.
 profiles[t].push_back(A);pool.insert(A);
 }
 auto first=transitions(f,pool,4);set<U> halves;for(auto &[A,ps]:first)for(auto [L,R]:ps){halves.insert(L);halves.insert(R);}
 auto second=transitions(f,halves,2);set<U> passed;for(auto &[A,ps]:first)for(auto [L,R]:ps)if(second.count(L)&&second.count(R)){passed.insert(A);break;}
 int maximum=0;vector<int>survivors;for(int t=2;t<q;t++){int n=0;for(U A:profiles[t])n+=passed.count(A);maximum=max(maximum,n);if(n)survivors.push_back(t);}
 cout<<q<<" raw="<<raw<<" distinct="<<pool.size()<<" first="<<first.size()<<" halves="<<halves.size()<<" second="<<second.size()<<" passed="<<passed.size()<<" max="<<maximum<<" t:";for(int t:survivors)cout<<" "<<t;cout<<endl;assert(q==71?maximum>=2:maximum<2);
 }}
