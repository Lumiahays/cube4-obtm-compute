// Record actual endpoints of short first-bad prefixes. The remaining
// budget is evaluated using the reverse walk, before rounding into bins.
#define BACKWARD_LIBRARY
#include "backward.cpp"
#define TRACKER_LIBRARY
#include "protected.cpp"
#include <unordered_map>

constexpr int limit=7;
unordered_map<int,U> terminal[limit+1];

// Return the result with the move's axis transposed to z. One
// transposition reverses handedness. The original turns are clockwise.
State turned(State s,int a){
    int axis=a/9;
    if(axis!=2)s=transpose_state(s,axis);
    int power=(axis==2?3:1)*(1+a%3)%4;
    for(int j=0;j<=a/3%3;j++)s[j]=layers[kind(j)][s[j]].rot[power];
    return s;
}
void walk(const State& s,int depth,int last,int automaton){
    for(int a=0;a<27;a++){
        bool same=a/9==last/9;
        if((same && a/3<=last/3) || (!same && automaton<0))continue;
        int v=automaton<0?-1:go[automaton][a];
        if(v>=0 && depth+1==limit)continue;
        State t=turned(s,a);
        if(v<0)++terminal[depth+1][indexof(t)];
        if(depth+1<limit){
            if(a/9!=2)t=transpose_state(t,a/9);
            walk(t,depth+1,a,v);
        }
    }
}

#ifndef COUPLED_LIBRARY
int main(){
    init();
    catalogue(8);
    const auto goal=orbit({27,2319,6364,50});
    auto root=solved();
    assert(goal.size()==288 && !goal.count(root));
    build();
    walk(root,0,27,0);
    vector<Row>().swap(go);
    for(int k=3;k<=limit;k++){
        U total=0;
        for(auto [i,count]:terminal[k])total+=count;
        cout<<"endpoints "<<k<<" "<<total<<" "<<terminal[k].size()<<endl;
    }
    cerr<<"prefixes complete at "<<elapsed()<<endl;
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
    vector<U> f(n),next(n),q(n),r(n);
    for(int d=1;d<=32;d++){
        step(f.data(),next.data(),q.data(),r.data(),d>13?4:0,d<=14,seeds.data());
        f.swap(next);
        auto [x,y]=links[id];
        assert(f[id]==f[x] && f[id]==f[y]);
        for(int radius:{34,35}){
            int k=radius-d;
            if(k>limit || k<3)continue;
            Wide sum=0;
            for(auto [i,count]:terminal[k]){
                auto [u,v]=links[i];
                sum+=Wide(count)*(f[u]+f[v]);
            }
            cout<<"dot "<<radius<<" "<<k<<" "<<3*f[id]<<" "<<decimal(sum)<<endl;
        }
        cerr<<"suffix "<<d<<" seconds "<<elapsed()<<endl;
    }
}
#endif
