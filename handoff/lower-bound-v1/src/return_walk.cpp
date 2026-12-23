// Convolve each signed factor with all distinct short input partitions.
#define WEIGHTED_LIBRARY
#include "weighted_walk.cpp"
#include <fstream>
#include <string>
#include <unordered_map>
#define ENDPOINTS
namespace factors {
#include "boundary_pairs.cpp"
using Entry=pair<State,U>;
vector<Entry> inputs[7][3];
unordered_map<int,int64_t> hits[10];
U returns[7];
int orderSlot[24];
// Pack three colours in 48 bits, up to label renaming, plus last axis.
U recolour(U key,const Perm& perm,int a){
    int c[3]={-1,-1,-1},next=0;
    U out=a;
    for(int j=0;j<24;j++){
        int v=(key>>(2*perm[j]+2))&3;
        if(c[v]<0)c[v]=next++;
        out|=U(c[v])<<(2*j+2);
    }
    return out;
}
void makeInputs(){
    U start=3;
    for(int j=0;j<24;j++){
        start|=U(axis(pos[j]))<<(2*j+2);
        for(int i=0;i<4;i++)for(int l=0;l<len(i);l++)
            if(pos[j]==::pos[i][l])orderSlot[j]=8*i+l;
    }
    vector<pair<int,Perm>> syllables[3];
    for(int v=1;v<64;v++)for(int a=0;a<3;a++){
        auto h=unitPerm;int t=0;
        for(int i=0;i<3;i++){
            int q=(v>>(2*i))&3;
            if(q){h=compose(h,moveBy[9*a+3*i+3-q]);++t;}
        }
        syllables[a].emplace_back(t,h);
    }
    unordered_map<U,U> layer[7];
    layer[0][start]=1;
    for(int t=0;t<=6;t++){
        // Merge last axes once the forbidden next axis has been fixed.
        for(int a=0;a<3;a++){
            unordered_map<U,U> merged;
            for(auto [key,count]:layer[t])if(key%4!=a)merged[key&~U(3)]+=count;
            for(auto [key,n]:merged){
                State s{};
                for(int j=0;j<24;j++){
                    int x=orderSlot[j];s[x/8]+=P3[x%8]*int((key>>(2*j+2))&3);
                }
                if(a==2 && initial(s))returns[t]+=n;
                inputs[t][a].emplace_back(s,n);
            }
        }
        cout<<"return "<<t<<" "<<returns[t]<<" "<<inputs[t][2].size()<<endl;
        if(t<6)for(auto [key,count]:layer[t])for(int a=0;a<3;a++)if(key%4!=a)
            for(auto &[size,perm]:syllables[a])if(t+size<=6)
                layer[t+size][recolour(key,perm,a)]+=count;
        unordered_map<U,U>().swap(layer[t]);
    }
}
State turn(State s,int a){
    int axis=a/9;
    if(axis!=2)s=transpose_state(s,axis);
    int power=(axis==2?3:1)*(1+a%3)%4;
    for(int j=0;j<=a/3%3;j++)s[j]=layers[kind(j)][s[j]].rot[power];
    return s;
}
void record(Row& r,Code x,int n){
    const int sign=&r==&positive[n]?1:-1;
    ++r.count;
    for(int t=0;t+n<=9;t++)for(const auto& [state,count]:inputs[t][head(x,n)]){
        State s=state;
        for(int j=n-1;j>=0;j--){
            int a=at(x,j)-1;
            s=turn(s,a);
            if(j && a/9!=2)s=transpose_state(s,a/9);
        }
        hits[t+n][indexof(s)]+=sign*int64_t(count);
    }
}
void printRow(int i,Row& r){
    cout<<"factor "<<i<<" "<<r.count<<endl;
}
}
// indexof need not be unique when a layer tuple has a stabilizer.
// Pick the smallest slot over the entire axis-preserving orbit.
int canonical(int j){
    State s=sample(j);
    int best=j;
    for(int h=0;h<12;h++)for(int flip=0;flip<2;flip++)for(int k=0;k<4;k++){
        State v;
        for(int i=0;i<4;i++){
            auto L=layers[kind(i)];
            v[flip?3-i:i]=L[L[s[i]].sym[h]].rot[k];
        }
        best=min(best,indexof(v));
    }
    return best;
}
using Data=pair<int,U>;
int main(){
    init();prepare();catalogue(8);
    factors::setup();factors::makeInputs();factors::collect();
    for(int i=5;i<=9;i++){
        for(int a=3;a<i;a++)for(int b=3;b<i;b++)factors::joinRoots(a,b,i);
        factors::printRow(-i,factors::negative[i]);
        cerr<<i<<" negatives done "<<elapsed()<<endl;
    }
    ofstream out("build/hits.dat",ios::binary);
    for(int i=3;i<=9;i++){
        vector<Data> v;
        U total=0,score=0;
        unordered_map<int,int64_t> grouped;
        for(auto [j,m]:factors::hits[i])if(m)grouped[canonical(j)]+=m;
        for(auto [j,m]:grouped){
            assert(m>=0);
            if(!m)continue;
            v.emplace_back(j,m);total+=m;score+=weightsAt(sample(j))*m;
        }
        sort(v.begin(),v.end());
        cout<<"end "<<i<<" "<<v.size()<<" "<<total<<" "<<6*score<<endl;
        U size=v.size();
        out.write((char*)&size,8);
        for(auto [id,count]:v){
            out.write((char*)&id,4);out.write((char*)&count,8);
        }
    }
    assert(out);
}
