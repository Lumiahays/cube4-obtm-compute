// Three opposite colour pairs on 24 centres. C++20, OpenMP optional.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <vector>
#include <utility>
using namespace std;

using Point = array<int,3>;
using State = array<int,4>;             // ternary codes, from top to bottom
using U = uint64_t;
constexpr int P3[]={1,3,9,27,81,243,729,2187,6561};
constexpr int cap=6561;
constexpr int len(int i){return i==0||i==3?4:8;}
constexpr int kind(int i){return len(i)/4-1;}
Point pos[4][8];
int colour(int x,int b){return x/P3[b]%3;}
using Colours=array<int,3>;
struct Layer {
    int rot[4], shift, least, period, id, rank;
    int sym[12];                        // six colour renamings and a reflection
    Colours count;
};
Layer layers[2][cap];
vector<int> necklaces[2],bucket[9][9];
vector<int> offsets;
vector<uint32_t> directory;
struct Block {State rep; int weight;};
vector<Block> blocks;
U swapcode[2][4][cap];                  // swap z with x or y, separately per layer
auto start=chrono::steady_clock::now();
double elapsed(){return chrono::duration<double>(chrono::steady_clock::now()-start).count();}
void init(){
    for(int i=0;i<4;i++) for(int j=0;j<len(i);j++){
        int x=kind(i)?3:1,y=(j<4?1:-1);
        for(int k=0;k<j%4;k++) {swap(x,y);x=-x;}
        pos[i][j]={x,y,3-2*i};
    }
    for(int t=0;t<2;t++) for(int x=0;x<P3[len(t)];x++){
        Layer &l=layers[t][x];
        l.count={};
        for(int b=0;b<len(t);b++){
            int c=colour(x,b); l.count[c]++;
            for(int k=0;k<4;k++) l.rot[k]+=c*P3[(b/4)*4+(b+k)%4];
            Point p=pos[t][b];p[1]*=-1;
            int reflected=find(pos[t],pos[t]+len(t),p)-pos[t];
            assert(reflected<len(t));
            Colours perm{0,1,2}; int n=0;
            do {
                l.sym[n]+=perm[c]*P3[b];
                l.sym[n+6]+=perm[c]*P3[reflected];n++;
            }while(next_permutation(perm.begin(),perm.end()));
        }
        l.shift=min_element(l.rot,l.rot+4)-l.rot;
        l.least=l.rot[l.shift];
        l.period=4;
        for(int k=1;k<4;k++) if(l.rot[k]==x){l.period=k;break;}
        if(x==l.least){
            l.id=necklaces[t].size();necklaces[t].push_back(x);
            if(t){
                auto &v=bucket[l.count[0]][l.count[1]];
                l.rank=v.size(); v.push_back(x);
            }
        }
    }
    for(int a=0;a<2;a++) for(int i=0;i<4;i++) for(int b=0;b<len(i);b++){
        Point p=pos[i][b];swap(p[2],p[a]);
        int j=(3-p[2])/2;
        int k=find(pos[j],pos[j]+len(j),p)-pos[j];assert(k<len(j));
        for(int x=0;x<P3[len(i)];x++) swapcode[a][i][x]+=U(colour(x,b)*P3[k])<<(16*j);
    }
}
int address(const State &s){
    int ix=(layers[0][s[0]].id*necklaces[0].size()+layers[0][s[3]].id)
              *necklaces[1].size()+layers[1][s[1]].id;
    return offsets[ix]+layers[1][s[2]].rank;
}
void catalogue(int amount){
    // Quotient by independent layer turns, colour renamings, a vertical
    // reflection and reversal of the four layers.
    const Colours counts=amount==8?Colours{8,8,8}:Colours{8,16,0};
    auto candidates=[&](int top,int bot,int mid)->const vector<int>&{
        static const vector<int> empty;
        Colours need=counts;
        for(int j=0;j<3;j++)
            need[j]-=layers[0][top].count[j]+layers[0][bot].count[j]+layers[1][mid].count[j];
        if(*min_element(need.begin(),need.end())<0)return empty;
        return bucket[need[0]][need[1]];
    };
    int n=0;
    for(int a:necklaces[0])for(int d:necklaces[0])for(int b:necklaces[1]){
        offsets.push_back(n);n+=candidates(a,d,b).size();
    }
    directory.assign(n,UINT32_MAX);
    for(int a:necklaces[0])for(int d:necklaces[0])for(int b:necklaces[1])
    for(int c:candidates(a,d,b)){
        State s{a,b,c,d};
        if(directory[address(s)]!=UINT32_MAX)continue;
        int period=1,distinct=0;
        for(int i=0;i<4;i++) period*=layers[kind(i)][s[i]].period;
        uint32_t id=blocks.size();assert(id<(1u<<22)-1);
        for(int h=0;h<12;h++)for(int flip:{0,1}){
            // Only permutations preserving the prescribed multiplicities.
            State v{}; int rotations=0; Colours sum{};
            for(int j=0;j<4;j++){
                auto *L=layers[kind(j)];
                const auto &q=L[L[s[flip?3-j:j]].sym[h]];
                v[j]=q.least; rotations|=q.shift<<(2*j);
                for(int k=0;k<3;k++) sum[k]+=q.count[k];
            }
            if(sum!=counts)continue;
            auto &entry=directory[address(v)];
            if(entry!=UINT32_MAX){assert((entry>>10)==id);continue;}
            entry=(id<<10)|(flip<<9)|((h>=6)<<8)|rotations;distinct++;
        }
        blocks.push_back({s,period*distinct});
    }
    assert(find(directory.begin(),directory.end(),UINT32_MAX)==directory.end());
    cerr<<"necklace tuples "<<n<<" blocks "<<blocks.size()<<" seconds "<<elapsed()<<endl;
}
int indexof(const State &s){
    State v{},d{};
    for(int i=0;i<4;i++)v[i]=layers[kind(i)][s[i]].least;
    uint32_t code=directory[address(v)];
    for(int i=0;i<4;i++){
        int delta=int((code>>(2*i))&3)-layers[kind(i)][s[i]].shift;
        d[(code&512)?3-i:i]=(code&256)?-delta:delta;
    }
    int ix=(code>>10)*64;
    for(int i=0;i<3;i++)ix+=((d[i]-d[i+1]+8)%4)<<(2*i);
    return ix;
}
State sample(int i){
    State s=blocks[i/64].rep;int r=0;
    for(int j=2;j>=0;j--){
        r+=i>>(2*j)&3;
        s[j]=layers[kind(j)][s[j]].rot[r%4];
    }
    return s;
}
State transpose_state(const State& s,int a){
    U m=0;
    for(int j=0;j<4;j++) m+=swapcode[a][j][s[j]];
    return {int(m&65535),int((m>>16)&65535),int((m>>32)&65535),int(m>>48)};
}
struct Neighbour{int x,y;};
vector<Neighbour> links;
void connect(){
    int n=64*blocks.size();
    links.resize(n);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++){
        auto s=sample(i);
        links[i]={indexof(transpose_state(s,0)),indexof(transpose_state(s,1))};
    }
    vector<uint32_t>().swap(directory);
    cerr<<"mapped "<<n<<" slots, seconds "<<elapsed()<<endl;
}
using Wide=unsigned __int128;
string decimal(Wide x){return x<10?to_string((int)x):decimal(x/10)+char('0'+x%10);}
bool initial(const State &s){
    int axis[3]={-1,-1,-1};
    for(int j=0;j<4;j++)for(int b=0;b<len(j);b++){
        const auto& p=pos[j][b];
        int a=abs(p[0])==3?0:abs(p[1])==3?1:2;
        int c=colour(s[j],b);
        if(axis[a]!=-1 && axis[a]!=c)return false;
        axis[a]=c;
    }
    return true;
}
// A 4x4x4 array indexed by three cuts. The sums over Hamming shells
// of radii 1,2,3 follow from lines, planes and the full array.
template<class Observer,class Cell>
void observed_step(const Cell* f,Cell* next,Cell* q,Cell* r,int power,bool inject,const uint64_t* seeds,Observer observe, int cellBits=sizeof(Cell)==4?32:56){
    int nb=blocks.size();
    U largest=0;
    #pragma omp parallel for reduction(max:largest) schedule(static)
    for(int b=0;b<nb;b++){
        alignas(64) U g[64],L[16]={},M[16]={},J[16]={},X[4]={},Y[4]={},Z[4]={};
        U all=0;
        int off=b*64;
        for(int i=0;i<64;i++){
            auto [x,y]=links[off+i];
            g[i]=U(f[x])+f[y];
        }
        observe(b,g);
        if(inject && seeds[b]) for(int i=0;i<64;i++)g[i]+=(seeds[b]>>i)&1;
        for(int i=0;i<64;i++){
            int x=i%4,y=i/4%4,z=i/16;
            L[i/4]+=g[i];M[x+4*z]+=g[i];J[i%16]+=g[i];
        }
        for(int i=0;i<16;i++){
            X[i%4]+=J[i];Y[i/4]+=J[i];Z[i/4]+=L[i];all+=J[i];
        }
        U bound=0;
        for(int i=0;i<64;i++){
            int x=i%4,y=i/4%4,z=i/16;
            U a=L[i/4]+M[x+4*z]+J[i%16]-3*g[i];
            U d=X[x]+Y[y]+Z[z]-2*a-3*g[i];
            U e=all-a-d-g[i];
            int j=off+i;
            U nf=(q[j]+a)>>power,nq=(r[j]+d)>>power,nr=e>>power;
            next[j]=nf;q[j]=nq;r[j]=nr;
            bound|=nf|nq|nr;
        }
        largest=max(largest,bound);
    }
    // For 32-bit storage check the uncast outputs before reuse.
    // Keeping every component below 2^56 also protects next step's
    // line/plane sums, where each input is at most 2^57-1.
    assert(cellBits<=56 && largest<(U(1)<<cellBits));
}
void step(const U* f,U* next,U* q,U* r,int power,bool inject,const uint64_t* seeds){
    observed_step(f,next,q,r,power,inject,seeds,[](int,const U*){});
}
void run(int amount,int exact){
    init();catalogue(amount);
    int n=blocks.size()*64;
    vector<U> seeds(blocks.size(),0);
    U mass=0,starts=0;
    for(int b=0;b<int(blocks.size());b++){
        mass+=U(blocks[b].weight)*64;
        for(int j=0;j<64;j++)if(initial(sample(64*b+j))){
            seeds[b]|=U(1)<<j;starts+=blocks[b].weight;
        }
    }
    assert(mass==64ULL*(amount==8?9465511770ULL:735471ULL));
    assert(starts==64ULL*(amount==8?6:3));
    // A fixed witness from the first minimisation, also used for shorter suffixes.
    int witness=amount==8?indexof({27,2319,6364,50}):-1;
    connect();
    cout<<"model "<<amount<<" exact "<<exact<<" blocks "<<blocks.size()<<" mass "<<mass<<" start "<<starts<<"\n";
    vector<U> f(n),next(n),q(n),r(n);
    for(int d=1;d<=35;d++){
        step(f.data(),next.data(),q.data(),r.data(),d>exact?4:0,d<=exact+1,seeds.data());
        f.swap(next);
        Wide total=0;
        #pragma omp parallel for reduction(+:total) schedule(static)
        for(int b=0;b<int(blocks.size());b++){
            Wide sum=0;
            for(int j=0;j<64;j++)sum+=f[64*b+j];
            total+=sum*blocks[b].weight;
        }
        cout<<"layer "<<d<<" "<<decimal(total)<<endl;
        if(witness>=0){
            auto [x,y]=links[witness];
            cout<<"witness "<<d<<" "<<(f[witness]+f[x]+f[y])<<endl;
        }
        if(d==34||d==35){
            pair<U,int> best{UINT64_MAX,-1};
            #pragma omp parallel
            {
                pair<U,int> local{UINT64_MAX,-1};
                #pragma omp for schedule(static)
                for(int i=0;i<n;i++){
                    auto [x,y]=links[i];
                    local=min(local,pair<U,int>{f[i]+f[x]+f[y],i});
                }
                #pragma omp critical
                best=min(best,local);
            }
            cout<<"minimum "<<d<<" "<<best.first<<" indices";
            for(auto x:sample(best.second))cout<<" "<<x;
            cout<<endl;
        }
        cerr<<"d "<<d<<" seconds "<<elapsed()<<endl;
    }
}
#ifndef JOINT_LIBRARY
int main(int argc,char** argv){
    int amount=argc>1?stoi(argv[1]):8;
    int exact=argc>2?stoi(argv[2]):13;
    if((amount!=8 && amount!=0)||exact<1||exact>14)return 1;
    run(amount,exact);
}
#endif
