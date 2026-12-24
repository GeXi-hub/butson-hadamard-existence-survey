// A second calculation. Compile with g++ -O3 -std=c++17 rank.cpp -o rank
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using ll=long long;
using P=array<int,9>;
using V=array<int,8>; // coordinates relative to coordinate 0
using Set=array<V,9>;
int pow3[9]={1,3,9,27,81,243,729,2187,6561};
V sum(V a,const V& b,int scale=1){
    for(int i=0;i<8;i++) a[i]=(a[i]+scale*b[i])%3;
    return a;
}
V permute(const V& a,const P& p){
    V b; int d=p[0]?a[p[0]-1]:0;
    for(int i=1;i<9;i++) b[i-1]=((p[i]?a[p[i]-1]:0)+3-d)%3;
    return b;
}
struct Span{
    V rows[8]={}; int dim=0;
    bool insert(V a){
        for(int i=0;i<8;i++) if(a[i]){
            if(!rows[i][i]){
                if(a[i]==2) for(int j=i;j<8;j++) a[j]=a[j]*2%3;
                rows[i]=a;dim++;return true;
            }
            int f=3-a[i];
            for(int j=i;j<8;j++) a[j]=(a[j]+f*rows[i][j])%3;
        }
        return false;
    }
};
Set translate(Set A,V b){
    for(V& v:A) v=sum(v,b,2);
    sort(A.begin(),A.end());return A;
}
pair<Set,V> canonical(Set A){
    Set B=A;sort(B.begin(),B.end());V d={};
    for(V v:A){
        Set C=translate(A,v);
        if(C<B){B=C;d=v;}
    }
    return {B,d};
}
Set moveSet(Set A,const P& p){
    for(auto& v:A) v=permute(v,p);
    return A;
}
struct Block{
    Set A;
    int type;
    vector<V> K, basis;
};
map<Set,int> ids;
vector<Block> blocks;
int first[3], sizes[3];
void build(){
    P p; iota(p.begin(),p.end(),0);
    for(int t=0;t<3;t++){
        first[t]=blocks.size();
        auto add=[t](Set B){
            Set A=canonical(B).first;
            if(ids.count(A)){assert(blocks[ids.at(A)].type==t);return;}
            ids[A]=blocks.size();
            Block z{A,t,{},{}};
            Span W;
            for(V v:A) if(v!=V{} && translate(A,v)==A){
                z.K.push_back(v);
                if(W.insert(v)) z.basis.push_back(v);
            }
            assert(W.dim==(t==0?2:1));
            blocks.push_back(z);
        };
        Set S;
        for(int i=1;i<9;i++) for(int j=0;j<9;j++){
            int a=i/3,x=i%3,b=j/3,y=j%3;
            S[j][i-1]=(a*b+x*y+t*a*a*y*y)%3;
        }
        add(S);
        for(int i=first[t];i<(int)blocks.size();i++)for(int j=0;j<8;j++){
            swap(p[j],p[j+1]);add(moveSet(blocks[i].A,p));swap(p[j],p[j+1]);
        }
        sizes[t]=blocks.size()-first[t];
        assert(sizes[t]==(t?1120:840));
    }
}
map<int,ll> detail;
ll total, coefficient;
void count(Span W, int i,int j,int k,const vector<V>& d,ll weight){
    auto &A=blocks[i],&B=blocks[j],&C=blocks[k];
    for(const auto &v:A.K) if(find(B.K.begin(),B.K.end(),v)!=B.K.end() &&
        find(C.K.begin(),C.K.end(),v)!=C.K.end())return;
    for(auto &v:A.basis)W.insert(v);
    for(auto &v:B.basis)W.insert(v);
    for(auto &v:C.basis)W.insert(v);
    if(W.insert(sum(sum(d[i],d[j]),d[k])))return;
    int key=pow3[2*A.type]+pow3[2*B.type]+pow3[2*C.type];
    ll ans=weight*pow3[8-W.dim];
    detail[key]+=ans*coefficient;total+=ans;
}
ll sums[3]={};
void solve(vector<int> cycles){
    P p; int s=0; ll mult=362880; int repeat[10]={};
    for(int c:cycles){
        mult/=c*(++repeat[c]);
        for(int a=0;a<c;a++) p[s+a]=s+(a+1)%c;
        s+=c;
    }
    Span W;
    for(int i=0;i<8;i++){
        V e={}; e[i]=1;
        W.insert(sum(e,permute(e,p),2));
    }
    int n=blocks.size();
    vector<int> g(n),F,F2,F3;
    vector<V> d(n);
    for(int i=0;i<n;i++){
        auto z=canonical(moveSet(blocks[i].A,p));
        g[i]=ids.at(z.first);d[i]=z.second;
    }
    for(int i=0;i<n;i++){
        int j=g[i],k=g[j];
        if(j==i) F.push_back(i);
        if(k==i) F2.push_back(i);
        if(g[k]==i) F3.push_back(i);
    }
    bool identity=cycles.size()==9;
    vector<int> lead=identity?vector<int>{first[0],first[1],first[2]}:F;
    // The identity can use transitivity on the first block of each type.
    ll z[3];total=0;coefficient=mult;
    for(int i:lead)for(int j:F)for(int k:F) count(W,i,j,k,d,identity?sizes[blocks[i].type]:1);
    z[0]=total; total=0;coefficient=3*mult;
    for(int i:lead)for(int j:F2) count(W,i,j,g[j],d,identity?sizes[blocks[i].type]:1);
    z[1]=total; total=0;coefficient=2*mult;
    for(int i:F3)count(W,i,g[i],g[g[i]],d,1);
    z[2]=total;
    for(int c:cycles)cout<<c;
    cout<<" "<<mult;
    for(int k=0;k<3;k++){sums[k]+=mult*z[k];cout<<" "<<z[k];}
    cout<<endl;
}
void visit(int n,int cap,vector<int> v){
    if(!n){solve(v);return;}
    for(int i=min(n,cap);i>0;i--){
        v.push_back(i);visit(n-i,i,v);v.pop_back();
    }
}
int main(){
    build();visit(9,9,{});
    ll num=sums[0]+3*sums[1]+2*sums[2];
    assert(num%2177280==0);
    ll check=0;
    for(auto z:detail){
        int k=z.first;
        for(char symbol: {'F','+','-'}){
            cout<<string(k%9,symbol);k/=9;
        }
        assert(z.second%2177280==0);
        cout<<" "<<z.second/2177280<<endl;
        check+=z.second;
    }
    assert(check==num);
    cout<<"Total "<<num/2177280<<endl;
}
