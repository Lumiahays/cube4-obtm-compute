// Enumerate canonical words and certify equal actions by comparing all 72 entries.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using Perm = array<uint8_t,72>;
using V = array<int,3>;
struct Slot { V pos; int normal; bool operator==(const Slot&) const = default; };
Perm id;
array<Perm,27> move_map;
void init(){
    vector<Slot> slots;
    // First corners (3 stickers each), then wings, finally centres.
    for(int k:{3,2,1}) for(int x:{-3,-1,1,3}) for(int y:{-3,-1,1,3}) for(int z:{-3,-1,1,3}){
        V v{x,y,z};
        if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)!=k) continue;
        if(k==3){ for(int i=0;i<3;i++) slots.push_back({v,i}); }
        else slots.push_back({v,-1});
    }
    assert(slots.size()==72);
    for(int i=0;i<72;i++){
        id[i]=i;
        for(int m=0;m<27;m++){
            auto [v,n]=slots[i];
            int a=m/9,b=(a+1)%3,c=(a+2)%3;
            if(v[a]>=3-2*((m/3)%3)) for(int j=0;j<=m%3;j++){
                swap(v[b],v[c]); v[b]=-v[b];
                if(n==b) n=c; else if(n==c) n=b;
            }
            int dest=find(slots.begin(),slots.end(),Slot{v,n})-slots.begin();
            assert(dest<72);
            move_map[m][i]=dest;  // destination of source
        }
    }
}
Perm turn(const Perm &s, int m){
    Perm t;
    for(int i=0;i<72;i++) t[i]=s[move_map[m][i]];
    return t; // pullback of inverse turn
}
uint64_t hash_perm(const Perm& s){
    uint64_t h=1;
    for(int i=0;i<72;i+=8){
        uint64_t u;
        __builtin_memcpy(&u,&s[i],8);
        h=(h^u)*0x9e3779b97f4a7c15ULL;
    }
    return h;
}
// Start with 1 and append 5-bit move indices. Numeric order is shortlex.
struct Entry {uint64_t h; uint32_t w;
    bool operator<(const Entry &r)const{return h==r.h?w<r.w:h<r.h;}
};
vector<Entry> rows;
void gen(const Perm& s,uint32_t w,int last,int left){
    rows.push_back({hash_perm(s),w});
    if(!left) return;
    for(int m=0;m<27;m++){
        if(last>=0 && last/9==m/9 && last/3>=m/3) continue;
        gen(turn(s,m),(w<<5)|m,m,left-1);
    }
}
Perm evaluate(uint32_t w){return w==1?id:turn(evaluate(w>>5),w&31);}
string word(uint32_t w){return w==1?"":word(w>>5)+char('a'+(w&31));}
#ifndef RELATIONS_LIBRARY
int main(int argc,char **argv){
    int depth=argc==2?stoi(argv[1]):6;
    if(depth<1||depth>6) return 1;
    init();
    rows.reserve(depth==6?116000000:5600000);
    gen(id,1,-1,depth);
    cerr<<rows.size()<<" words\n";
    sort(rows.begin(),rows.end());
    size_t eq=0;
    for(size_t i=1;i<rows.size();i++){
        for(size_t j=i;j>0&&rows[j-1].h==rows[i].h;j--){
            if(evaluate(rows[j-1].w)==evaluate(rows[i].w)){
                cout<<word(rows[i].w)<<" "<<word(rows[j-1].w)<<"\n"; eq++;break;
            }
        }
    }
    cerr<<eq<<" redundant words\n";
}
#endif



