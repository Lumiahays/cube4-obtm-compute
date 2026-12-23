// Project the reverse completion counts onto a family of linear costs.
#ifdef _OPENMP
#error Compile without OpenMP because the observer accumulates shared totals.
#endif
#define BACKWARD_LIBRARY
#include "backward.cpp"
int edge[24][24],lookupMask[4][cap][3];
uint16_t sub[1<<24];
int weightsAt(const State& s){
    int r=0;
    for(int j=0;j<3;j++){
        int m=0;
        for(int i=0;i<4;i++)m|=lookupMask[i][s[i]][j];
        r+=sub[m];
    }
    return r;
}
void prepare(){
    vector<Point> slots;
    for(int i=0;i<4;i++)for(int j=0;j<len(i);j++)slots.push_back(pos[i][j]);
    sort(slots.begin(),slots.end());
    for(int i=0;i<24;i++)for(int j=i+1;j<24;j++){
        cin>>edge[i][j];assert(cin && 0<=edge[i][j]&&edge[i][j]<=19);
    }
    for(int i=0;i<4;i++)for(int j=0;j<len(i);j++){
        int p=find(slots.begin(),slots.end(),pos[i][j])-slots.begin();
        for(int v=0;v<P3[len(i)];v++)lookupMask[i][v][colour(v,j)]|=1<<p;
    }
    for(int m=1;m<(1<<24);m++){
        int x=__builtin_ctz(m),rest=m&(m-1),s=sub[rest];
        for(int t=rest;t;t&=t-1)s+=edge[x][__builtin_ctz(t)];
        sub[m]=s;
    }
}
constexpr int bins=32768;
#ifndef WEIGHTED_LIBRARY
int main(){
    init();prepare();catalogue(8);
    auto goal=orbit({27,2319,6364,50});
    assert(goal.size()==288);
    vector<U> seeds(blocks.size());
    set<int> marked;
    for(auto s:goal)marked.insert(indexof(s)/64);
    U mass=0;
    for(int b:marked)for(int i=0;i<64;i++)if(goal.count(sample(b*64+i))){
        seeds[b]|=U(1)<<i;
        mass+=blocks[b].weight;
    }
    assert(mass==64*goal.size());
    int id=indexof(solved());
    connect();
    const int n=64*blocks.size();
    vector<uint16_t> label(n);
    U freq[1600]={};
    for(int j=0;j<n;j++){
        label[j]=weightsAt(sample(j));
        assert(label[j]<1600);
        freq[label[j]]+=blocks[j/64].weight;
    }
    cout<<"freq";
    for(int i=0;i<1600;i++)if(freq[i]){
        assert(freq[i]%64==0);
        cout<<" "<<i<<":"<<freq[i]/64;
    }
    cout<<endl;
    vector<uint32_t> f(n),next(n),q(n),r(n);
    for(int d=0;d<=27;d++){
        U mean=0,w=0;
        if(d){cin>>mean>>w;assert(cin && mean<40000000 && w<200);}
        assert(d<9 || mean>0);
        vector<U> hist(bins);
        Wide joint=0;
        auto observe=[&](int b,const U* g){
            if(d<9)return;
            for(int j=0;j<64;j++){
                U h=label[64*b+j],weight=blocks[b].weight;
                U cost=(g[j]*8192/mean)+(h*w*8192/130000);
                hist[min<U>(cost,bins-1)]+=weight;
                joint+=Wide(g[j])*h*weight;
            }
        };
        observed_step(f.data(),next.data(),q.data(),r.data(),d>=10?4:0,
                      d<=10,seeds.data(),observe);
        if(d>=9){
            auto [x,y]=links[id];
            assert(joint%64==0);
            cout<<d<<" "<<(U(f[id])+f[x]+f[y])<<" "<<decimal(joint/64);
            U total=0;
            for(int j=0;j<bins;j++)if(hist[j]){
                assert(hist[j]%64==0);
                cout<<" "<<j<<":"<<hist[j]/64;
                total+=hist[j];
            }
            assert(total==64ULL*9465511770ULL);
            cout<<endl;
        }
        f.swap(next);
        cerr<<d<<" "<<elapsed()<<endl;
    }
}
#endif
