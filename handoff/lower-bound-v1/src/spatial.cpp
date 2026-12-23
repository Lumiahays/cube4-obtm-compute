// Refine the old reverse histogram by the count of matching labels on 72 pairs.
#define BACKWARD_LIBRARY
#include "backward.cpp"
#include <string>
#ifdef _OPENMP
#include <omp.h>
#else
int omp_get_max_threads(){return 1;}
int omp_get_thread_num(){return 0;}
#endif

// The three physical axes each contain eight positions. There are
// two diagonal pairs on each face, hence twelve in total.
int feature(const State& s){
    int counts[3][3]={}, colours[6][4]={}, size[6]={};
    for(int i=0;i<4;i++)for(int j=0;j<len(i);j++){
        auto p=pos[i][j];
        int a=abs(p[0])==3?0:abs(p[1])==3?1:2;
        int face=2*a+(p[a]>0);
        int v=colour(s[i],j);
        counts[a][v]++;
        int b=(a+1)%3,c=(a+2)%3;
        int corner=2*(p[b]>0)+(p[c]>0);
        colours[face][corner]=v;
        ++size[face];
    }
    int axis=0,diag=0;
    for(auto &row:counts)for(int x:row)axis+=x*(x-1)/2;
    for(int i=0;i<6;i++){
        assert(size[i]==4);
        for(int j=0;j<2;j++)diag+=colours[i][j]==colours[i][3-j];
    }
    assert(axis>=21 && axis<=84);
    assert(axis-diag>=12 && axis-diag<=72);
    return axis-diag;
}

constexpr int types=73;
int bin(U value){
    int shift=max(0,(value?64-__builtin_clzll(value):0)-9);
    assert(value<(U(1)<<33));
    return shift*256+int(value>>shift);
}

int main(int argc,char** argv){
    const int last=argc>1?stoi(argv[1]):27;
    assert(last>=1 && last<=27);
    init();catalogue(8);
    const auto goal=orbit({27,2319,6364,50});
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
    vector<uint8_t> label(n);
    #pragma omp parallel for schedule(static)
    for(int j=0;j<n;j++)label[j]=feature(sample(j));
    // All sums are 64-bit. Truncate by four bits at each layer after 10.
    vector<uint32_t> f(n),next(n),q(n),r(n);
    vector<vector<U>> bins(omp_get_max_threads(),vector<U>(9216*types));
    for(int d=0;d<=last;d++){
        for(auto &h:bins)fill(h.begin(),h.end(),0);
        auto observe=[&](int b,const U* g){
            auto &row=bins[omp_get_thread_num()];
            for(int j=0;j<64;j++)
                row[bin(g[j])*types+label[64*b+j]]+=blocks[b].weight;
        };
        observed_step(f.data(),next.data(),q.data(),r.data(),d>=10?4:0,
                      d<=10,seeds.data(),observe);
        if(d>=1){
            auto [x,y]=links[id];
            cout<<d<<" "<<(U(f[id])+f[x]+f[y]);
            U total=0;
            for(unsigned j=0;j<bins.front().size();j++){
                U count=0;for(const auto &h:bins)count+=h[j];
                if(count){
                    assert(count%64==0);
                    cout<<" "<<j<<":"<<count/64;
                }
                total+=count;
            }
            assert(total==64ULL*9465511770ULL);
            cout<<endl;
        }
        f.swap(next);
        cerr<<"reverse "<<d<<" "<<elapsed()<<endl;
    }
}
