// Suffix bounds for arbitrary joint centre partitions. Reuse the same
// Hamming-shell operators as the forward computation in joint.cpp.
#define JOINT_LIBRARY
#include "joint.cpp"
#include <set>

State solved(){
    State s{};
    for(int j=0;j<4;j++)for(int b=0;b<len(j);b++){
        auto p=pos[j][b];
        int a=abs(p[0])==3?0:abs(p[1])==3?1:2;
        s[j]+=P3[b]*a;
    }
    return s;
}

set<State> orbit(const State& s){
    set<State> out;
    // The z stabilizer and the three choices of distinguished axis.
    for(int a=0;a<3;a++){
        State t=a==2?s:transpose_state(s,a);
        for(int h=0;h<12;h++)for(int rev=0;rev<2;rev++)for(int k=0;k<4;k++){
            State v;
            for(int j=0;j<4;j++){
                auto *L=layers[kind(j)];
                v[rev?3-j:j]=L[L[t[j]].sym[h]].rot[k];
            }
            out.insert(v);
        }
    }
    return out;
}

#ifndef BACKWARD_LIBRARY
int main(){
    constexpr int exact=13;
    init();catalogue(8);
    const auto goal=orbit({27,2319,6364,50});
    auto root=solved();
    assert(!goal.count(root));
    set<int> marked;
    for(auto s:goal)marked.insert(indexof(s)/64);
    int n=blocks.size()*64;
    vector<U> seeds(blocks.size(),0);
    U mass=0;
    for(int b:marked)for(int i=0;i<64;i++)if(goal.count(sample(b*64+i))){
        seeds[b]|=U(1)<<i;
        mass+=blocks[b].weight;
    }
    assert(mass==64*goal.size());
    int id=indexof(root);
    connect();
    cout<<"orbit "<<goal.size()<<" exact "<<exact<<" slots "<<n<<endl;
    vector<U> f(n),next(n),q(n),r(n);
    for(int d=1;d<=35;d++){
        step(f.data(),next.data(),q.data(),r.data(),d>exact?4:0,d<=exact+1,seeds.data());
        f.swap(next);
        Wide total=0;
        U low=UINT64_MAX,high=0;
        #pragma omp parallel for reduction(+:total) reduction(min:low) reduction(max:high) schedule(static)
        for(int b=0;b<int(blocks.size());b++){
            Wide sum=0;
            for(int j=0;j<64;j++){
                int i=64*b+j;
                sum+=f[i];
                auto [x,y]=links[i];
                U available=f[x]+f[y];
                low=min(low,available);high=max(high,available);
            }
            total+=sum*blocks[b].weight;
        }
        auto [x,y]=links[id];
        assert(f[id]==f[x]&&f[id]==f[y]);
        cout<<d<<" "<<decimal(total)<<" "<<low<<" "<<high<<" "<<3*f[id]<<endl;
        cerr<<"depth "<<d<<" seconds "<<elapsed()<<endl;
    }
}
#endif
