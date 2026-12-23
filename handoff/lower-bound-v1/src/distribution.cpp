// Histograms of the two-axis sums *before* injection at every depth.
// Both passes use identical slot weights. Only the direction and seeds differ.
#define BACKWARD_LIBRARY
#include "backward.cpp"
#include <bit>
#include <omp.h>
#include <string>
using Histogram=array<U,64*128>;
int bin(U value){
    int shift=max(0,int(bit_width(value))-8);
    return shift*128+int(value>>shift);
}
int main(int argc,char** argv){
    assert(argc==2);
    bool reverse=string(argv[1])=="reverse";
    assert(reverse || string(argv[1])=="forward");
    constexpr int exact=13;
    init();catalogue(8);
    const auto initial_set=orbit(reverse ? State{27,2319,6364,50}:solved());
    assert(initial_set.size()==(reverse?288:6));
    vector<U> seeds(blocks.size());
    set<int> marked;
    for(auto s:initial_set)marked.insert(indexof(s)/64);
    U mass=0;
    for(int b:marked)for(int i=0;i<64;i++)if(initial_set.count(sample(b*64+i))){
        seeds[b]|=U(1)<<i;
        mass+=blocks[b].weight;
    }
    assert(mass==64*initial_set.size());
    int id=indexof(reverse?solved():State{27,2319,6364,50});
    connect();
    const int n=64*blocks.size();
    vector<U> f(n),next(n),q(n),r(n);
    vector<Histogram> bins(omp_get_max_threads());
    // The depth-zero row is handled separately by the verifier.
    for(int d=0;d<=32;d++){
        for(auto &h:bins)h.fill(0);
        auto observe=[&](int b,const U* g){
            auto &row=bins[omp_get_thread_num()];
            for(int j=0;j<64;j++)row[bin(g[j])]+=blocks[b].weight;
        };
        observed_step(f.data(),next.data(),q.data(),r.data(),d>=exact?4:0,
                      d==0||(reverse&&d<=exact),seeds.data(),observe);
        if(d){
            auto [x,y]=links[id];
            cout<<d<<" "<<(f[id]+f[x]+f[y]);
            U total=0;
            for(unsigned j=0;j<bins.front().size();j++){
                U count=0;for(const auto &h:bins)count+=h[j];
                if(count)cout<<" "<<j<<":"<<count;
                total+=count;
            }
            assert(total==64ULL*9465511770ULL);
            cout<<endl;
        }
        f.swap(next);
        cerr<<argv[1]<<" "<<d<<" "<<elapsed()<<endl;
    }
}
