// Exact check for the ternary projection of BH(31, 3*13^a), a >= 1.
// Build: g++ -std=c++17 -O3 repro31.cpp -o repro31
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
using namespace std;
using Mask = uint32_t;
Mask bit(int i) { return Mask(1) << i; }
bool single(Mask m) { return m && !(m & (m-1)); }
struct Column { Mask E=0, B=0; };
bool compatible(Column x, Column y) {
    Mask same=(x.E & y.E) | (x.B & y.B), a=x.E & y.B, b=x.B & y.E;
    return (single(same) && !a && !b) || (!same && single(a) && single(b));
}
array<Column,7> fixedCols;
array<int,30> pairs(Column x) {
    array<int,30> result;
    int t=0;
    Mask z=x.E|x.B;
    for(int i=0;i<31;i++) if(z & bit(i))
      for(int j=0;j<31;j++) if(i!=j && (z & bit(j)) && ((x.E & bit(i)) || (x.B & bit(j))))
        result[t++]=31*i+j;
    assert(t==30);
    return result;
}
vector<Column> cols;
vector<array<int,30>> covers;
void generate(int i, int e, int b, Column x) {
    if(!e && !b) {
        for(Column y:fixedCols) if(!compatible(x,y)) return;
        cols.push_back(x); covers.push_back(pairs(x)); return;
    }
    for(int j=i;j<=30-e-b;j++) {
        if(e) generate(j+1,e-1,b,{x.E | bit(j),x.B});
        if(b) generate(j+1,e,b-1,{x.E,x.B | bit(j)});
    }
}
bool used[31*31]={};
long long nodes[25]={};
void search(int d, const vector<int>& active) {
    nodes[d]++;
    if(d==24) return;
    if((int)active.size()<24-d) return;
    int count[31*31]={};
    for(int c:active) for(int p:covers[c]) count[p]++;
    int pivot=-1;
    for(int p=0;p<31*31;p++) if(!used[p]) {
        if(count[p]==0) return;
        if(pivot<0 || count[p]<count[pivot]) pivot=p;
    }
    assert(pivot>=0);
    for(int c:active) {
        auto &v=covers[c];
        if(find(v.begin(),v.end(),pivot)==v.end()) continue;
        vector<int> next;
        for(int j:active) if(compatible(cols[c],cols[j])) next.push_back(j);
        for(int p:v) { assert(!used[p]); used[p]=true; }
        search(d+1,next);
        for(int p:v) used[p]=false;
    }
}
int main() {
    // Row 30 is the root. First three columns are E at the root.
    for(int i=0;i<3;i++) {
        fixedCols[i].E=bit(30)|bit(2*i)|bit(2*i+1);
        for(int j=0;j<4;j++) fixedCols[i].B |= bit(18+4*i+j);
    }
    for(int j=0;j<4;j++) {
        fixedCols[3+j].B=bit(30)|bit(6+3*j)|bit(7+3*j)|bit(8+3*j);
        for(int i=0;i<3;i++) fixedCols[3+j].E |= bit(18+4*i+j);
    }
    for(int i=0;i<31;i++) used[32*i]=true;
    for(Column c:fixedCols) for(int p:pairs(c)) { assert(!used[p]); used[p]=true; }
    generate(0,3,4,{});
    printf("candidates %zu, uncovered %d\n",cols.size(),(int)count(used,used+31*31,false));
    vector<int> all;
    for(int c=0;c<(int)cols.size();c++) all.push_back(c);
    search(0,all);
    for(int i=0;i<=24;i++) printf("depth %d nodes %lld\n",i,nodes[i]);
    return nodes[24]!=0;
}
