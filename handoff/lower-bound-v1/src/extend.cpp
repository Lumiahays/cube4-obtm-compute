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
array<Perm,6> iso,inv;
int letters[6][27];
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
    array<int,3> r{0,1,2};
    int k=0;
    do {
        for(int i=0;i<72;i++){
            auto [v,n]=slots[i];
            V u{};
            for(int j=0;j<3;j++) u[r[j]]=v[j];
            iso[k][i]=find(slots.begin(),slots.end(),Slot{u,n<0?-1:r[n]})-slots.begin();
            assert(iso[k][i]<72);
            inv[k][iso[k][i]]=i;
        }
        for(int m=0;m<27;m++)
            letters[k][m]=9*r[m/9]+3*((m/3)%3)+((r[0]+1)%3==r[1]?m%3:2-m%3);
        k++;
    }while(next_permutation(r.begin(),r.end()));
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
using Word=uint64_t;
Word transform(Word w,int k){return w==1?1:(transform(w>>5,k)<<5)|letters[k][w&31];}
Perm evaluate(Word w){return w==1?id:turn(evaluate(w>>5),w&31);}
string word(Word w){return w==1?"":word(w>>5)+char('a'+(w&31));}
// Sum six fingerprints so that permuting coordinate axes preserves the key.
// A hash only selects candidates. Check all equalities before emitting.
uint64_t key(const Perm& s){
    uint64_t h=0;
    for(int k=0;k<6;k++){ const auto& q=iso[k];
        uint64_t u=1;
        for(int i:{3,6,9,12,15,18,21,24,28,31,33,37,40,43,46,48,51,54,57,60,63,66,69,71})
            u=u*131+inv[k][s[q[i]]];
        // For conjugation, the input and output indices must use inverse maps.
        h+=u^(u>>23);
    }
    return h;
}
struct __attribute__((packed)) Entry {
    uint64_t h;
    uint32_t lo;
    uint8_t hi;
    Word get()const{return (Word(hi)<<32)|lo;}
    bool operator<(const Entry& other)const{return h<other.h;}
};
vector<Entry> rows;
bool stabilizers=false;
bool reducible(Word w);
void test_stabilizers(const Perm& s,Word w){
    for(int k=1;k<6;k++){
        const auto& q=iso[k];
        int i=0;
        while(i<72 && q[s[i]]==s[q[i]]) i++;
        if(i<72 || w==transform(w,k)) continue;
        for(int j=0;j<6;j++){
            Word a=transform(w,j), b=transform(transform(w,k),j);
            if(a>b && !reducible(a) && !reducible(b)){
                assert(evaluate(a)==evaluate(b));
                cout<<word(a)<<" "<<word(b)<<"\n";
            }
        }
    }
}
void gen(const Perm& s,Word w,int last,int axes,int left){
    if(stabilizers){ if(!left) test_stabilizers(s,w); }
    else rows.push_back({key(s),uint32_t(w),uint8_t(w>>32)});
    if(!left) return;
    for(int m=0;m<min(3,axes+1)*9;m++){
        if(last>=0 && last/9==m/9 && last/3>=m/3) continue;
        gen(turn(s,m),(w<<5)|m,m,max(axes,m/9+1),left-1);
    }
}
#include <unordered_set>
unordered_set<Word> banned;
bool reducible(Word w){
    for(Word v=w;v>=32768;v>>=5){
        for(Word b=32768;b<=v && b<=(1ULL<<30);b<<=5)
            if(banned.count(b|(v&(b-1)))) return true;
    }
    return false;
}
int main(int argc,char **argv){
    int depth=argc>=2?stoi(argv[1]):6;
    if(depth<1||depth>7) return 1;
    init();
    if(argc>=3){
        ifstream f(argv[2]);
        string l,r;
        while(f>>l>>r){
            Word w=1;
            for(char c:l) w=(w<<5)|(c-'a');
            banned.insert(w);
        }
    }
    stabilizers=argc==4 && string(argv[3])=="stabilizers";
    if(!stabilizers) rows.reserve(depth==7?399900000:18400000);
    gen(id,1,-1,0,depth);
    cerr<<rows.size()<<" representatives\n";
    sort(rows.begin(),rows.end());
    for(size_t i=0,j;i<rows.size();i=j){
        j=i+1;
        while(j<rows.size()&&rows[j].h==rows[i].h) j++;
        if(j==i+1) continue;
        vector<pair<Perm,Word>> eq;
        for(size_t a=i;a<j;a++){
            for(int k=0;k<6;k++){
                Word w=transform(rows[a].get(),k);
                if(!banned.empty() && reducible(w)) continue;
                eq.emplace_back(evaluate(w),w);
            }
        }
        sort(eq.begin(),eq.end());
        for(size_t a=0,b;a<eq.size();a=b){
            b=a+1;
            while(b<eq.size()&&eq[b].first==eq[a].first){
                if(eq[b].second!=eq[b-1].second)
                    cout<<word(eq[b].second)<<" "<<word(eq[a].second)<<"\n";
                b++;
            }
        }
    }
}
