// Probe the unrestricted forward walk on the four-step ball. Downward
// quantization leaves 27 significant bits, including for small counts.
#define BACKWARD_LIBRARY
#include "backward.cpp"
#include <bit>
struct Compact {
    uint32_t code=0;
    Compact& operator=(U x){
        unsigned shift=max(0,int(bit_width(x))-27);
        code=uint32_t(x>>shift)|(shift<<27);
        return *this;
    }
    operator U()const{return U(code&((1u<<27)-1))<<(code>>27);}
};
static_assert(sizeof(Compact)==4);

#ifndef EXCURSIONS_LIBRARY
int main(){
    init();catalogue(8);
    vector<Point> order;
    for(int j=0;j<4;j++)for(int l=0;l<len(j);l++)order.push_back(pos[j][l]);
    sort(order.begin(),order.end());
    vector<int> ids;
    int a,b,c;
    while(cin>>a>>b>>c){
        assert((a|b|c)==(1<<24)-1 && !(a&b || a&c || b&c));
        State s{};
        for(int j=0;j<4;j++)for(int l=0;l<len(j);l++){
            int z=1<<(find(order.begin(),order.end(),pos[j][l])-order.begin());
            s[j]+=P3[l]*((a&z)?0:(b&z)?1:2);
        }
        ids.push_back(indexof(s));
    }
    assert(cin.eof() && ids.size()==793);
    auto start=orbit(solved());
    vector<U> seeds(blocks.size());
    set<int> marked;
    for(auto s:start)marked.insert(indexof(s)/64);
    U mass=0;
    for(int t:marked)for(int j=0;j<64;j++)if(start.count(sample(t*64+j))){
        seeds[t]|=U(1)<<j;
        mass+=blocks[t].weight;
    }
    assert(start.size()==6 && mass==64*6);
    int probe=indexof({27,2319,6364,50});
    connect();
    const int n=64*blocks.size();
    vector<Compact> f(n),next(n),q(n),r(n);
    for(int d=0;d<=23;d++){
        if(d){
            auto [x,y]=links[probe];
            cout<<d<<" "<<(U(f[probe])+f[x]+f[y]);
            for(int i:ids){
                auto [u,v]=links[i];
                cout<<" "<<(U(f[u])+f[v]);
            }
            cout<<endl;
        }
        if(d==23)break;
        observed_step(f.data(),next.data(),q.data(),r.data(),d>=13?4:0,
                      d==0,seeds.data(),[](int,const U*){},56);
        f.swap(next);
        cerr<<d<<" "<<elapsed()<<endl;
    }
}
#endif
