// Count complete suffixes with a forbidden factor at the last six moves.
#define EXCURSIONS_LIBRARY
#include "excursions.cpp"
#include <fstream>
#include <map>
#include <string>
#include <unordered_set>
namespace rules {
#define PAIR_LIBRARY
#include "padded.cpp"
}
struct Row {int slot,bad,total;};
vector<Row> rows;
vector<U> starts,hits;
int inverseSlot[27][24],lut[27][3][256];
int turn(int a,int x){
    return lut[a][0][x&255]|lut[a][1][x>>8&255]|lut[a][2][x>>16];
}
constexpr int mask24=(1<<24)-1;
U code(int a,int b){
    int c=mask24^a^b;
    if(a>b)swap(a,b);
    if(c<b)b=c;
    if(a>b)swap(a,b);
    return (U(a)<<24)|b;
}
int from[24];
State unpack(U v){
    State s{};
    for(int i=0;i<24;i++){
        int j=from[i];
        s[j/8]+=P3[j%8]*((v>>(i+24)&1)?0:(v>>i&1)?1:2);
    }
    return s;
}
unordered_set<U> deny;
U badCount[7]={};
void visit(int d,U word,int first,int last,bool bad){
    if(!bad)for(int j=3;j<=d;j++)if(deny.count(word&((U(1)<<(5*j))-1))){bad=true;break;}
    if(bad){
        ++badCount[d];
        for(U v:starts){
            int a=v>>24,b=v&mask24;
            for(U w=word;w;w>>=5){
                int j=(w&31)-1;
                a=turn(j,a);b=turn(j,b);
            }
            hits.push_back(3*code(a,b)+first);
        }
    }
    if(d==6)return;
    for(int j=0;j<27;j++){
        if(d && last/9==j/9 && last/3>=j/3)continue;
        visit(d+1,(word<<5)|(j+1),d?first:j/9,j,bad);
    }
}
void generate(const set<State>& goal){
    rules::init();
    for(int i=0;i<24;i++){
        for(int j=0;j<4;j++)for(int l=0;l<len(j);l++)
            if(pos[j][l]==rules::pos[i])from[i]=8*j+l;
        for(int a=0;a<27;a++)inverseSlot[a][rules::moveBy[a][i]]=i;
    }
    for(int a=0;a<27;a++)for(int j=0;j<3;j++)for(int v=1;v<256;v++)
        lut[a][j][v]=lut[a][j][v&(v-1)]|(1<<inverseSlot[a][8*j+__builtin_ctz(v)]);
    set<U> seen;
    for(auto s:goal){
        int x[3]={};
        for(int i=0;i<24;i++)x[colour(s[from[i]/8],from[i]%8)]|=1<<i;
        seen.insert(code(x[0],x[1]));
    }
    starts.assign(seen.begin(),seen.end());assert(starts.size()==48);
    ifstream input("data/six.txt");string w,r;
    while(input>>w>>r){
        U x=0;
        for(char c:w)x=(x<<5)|(c-'a'+1);
        deny.insert(x);
    }
    assert(deny.size()==103154);
    hits.reserve(45000000);
    visit(0,0,0,0,false);
    for(int j=3;j<=6;j++)cout<<"bad "<<j<<" "<<badCount[j]<<endl;
    sort(hits.begin(),hits.end());
    U sum=0;
    for(size_t l=0;l<hits.size();){
        U x=hits[l]/3;
        int t[3]={};
        do{++t[hits[l++]%3];}while(l<hits.size() && hits[l]/3==x);
        auto s=unpack(x);
        for(int a=0;a<3;a++){
            int b=t[(a+1)%3]+t[(a+2)%3];
            if(!b)continue;
            int slot=indexof(a==2?s:transpose_state(s,a));
            rows.push_back({slot,b,0});sum+=b;
        }
    }
    assert(sum==2*hits.size());
    cout<<"entries "<<rows.size()<<" "<<sum<<endl;
    vector<U>().swap(hits);
    sort(rows.begin(),rows.end(),[](auto x,auto y){return x.slot<y.slot;});
    cerr<<"rows "<<elapsed()<<endl;
}
vector<U> seeds(const set<State>& initial){
    vector<U> v(blocks.size());
    set<int> s;
    for(auto x:initial)s.insert(indexof(x)/64);
    U sum=0;
    for(int t:s)for(int j=0;j<64;j++)if(initial.count(sample(t*64+j))){
        v[t]|=U(1)<<j;sum+=blocks[t].weight;
    }
    assert(sum==initial.size()*64);
    return v;
}
void reverse_counts(const vector<U>& goal,int probe){
    int n=64*blocks.size();
    vector<uint32_t> f(n),q(n),r(n),next(n);
    for(int d=1;d<=6;d++){
        observed_step(f.data(),next.data(),q.data(),r.data(),0,true,goal.data(),[](int,const U*){});
        f.swap(next);
        auto [a,b]=links[probe];
        cout<<"reverse "<<d<<" "<<(U(f[probe])+f[a]+f[b])<<endl;
    }
    for(auto& row:rows){
        auto [a,b]=links[row.slot];
        row.total=f[a]+f[b]+int(goal[row.slot/64]>>(row.slot%64)&1);
        assert(row.total>=row.bad && row.total<=180000);
    }
    cerr<<"reverse "<<elapsed()<<endl;
}
struct Bin {U count=0,words=0;Wide bad=0,total=0;};
int main(){
    init();catalogue(8);
    auto o=orbit({27,2319,6364,50});
    auto goal=seeds(o),origin=seeds(orbit(solved()));
    int p=indexof(solved()),id=indexof({27,2319,6364,50});
    generate(o);
    connect();
    reverse_counts(goal,p);
    int n=64*blocks.size();
    vector<Compact> f(n),q(n),r(n),next(n);
    for(int d=1;d<=29;d++){
        observed_step(f.data(),next.data(),q.data(),r.data(),d>13?4:0,d==1,origin.data(),[](int,const U*){},56);
        f.swap(next);
        auto [x,y]=links[id];
        cout<<"forward "<<d<<" "<<(U(f[id])+f[x]+f[y])<<endl;
        if(d>=28){
            // Split by total to locate large completion counts.
            map<pair<int,int>,Bin> table;
            for(auto row:rows){
                int j=row.bad*10000/row.total;
                auto &v=table[{int(bit_width(unsigned(row.total)))-1,j}];
                ++v.count;v.words+=row.bad;
                v.bad+=Wide(f[row.slot])*row.bad;
                v.total+=Wide(f[row.slot])*row.total;
            }
            for(auto [k,v]:table)
                cout<<"bin "<<d<<" "<<k.first<<" "<<k.second<<" "<<v.count<<" "<<v.words
                    <<" "<<decimal(v.bad)<<" "<<decimal(v.total)<<"\n";
        }
        cerr<<d<<" "<<elapsed()<<endl;
    }
}
