// Exact short-prefix dots and binned costs for the renewal inequality.
#define WEIGHTED_LIBRARY
#include "weighted_walk.cpp"
#include <fstream>
struct Hit{int id;int score;U count;};
vector<Hit> hits[10];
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
    ifstream in("build/hits.dat",ios::binary);assert(in);
    for(int k=3;k<=9;k++){
        U size=0;in.read((char*)&size,8);
        assert(size>0 && size<=U(n));
        for(U l=0;l<size;l++){
            int i;U c;
            in.read((char*)&i,4);in.read((char*)&c,8);
            assert(in && i>=0 && i<n && c>0);
            hits[k].push_back({i,weightsAt(sample(i)),c});
        }
    }
    vector<uint32_t> f(n),next(n),q(n),r(n);
    for(int d=0;d<=27;d++){
        U mean=0,w=0;
        if(d){cin>>mean>>w;assert(cin && mean<40000000 && w<200);}
        assert(d<9 || mean>0);
        if(d>=9){
            auto [x,y]=links[id];
            cout<<"depth "<<d<<" "<<(U(f[id])+f[x]+f[y])<<endl;
            for(int k=3;k<=9;k++){
                Wide total=0,empty=0;
                vector<U> histogram(bins/16);
                for(auto [j,h,m]:hits[k]){
                    auto [u,v]=links[j];
                    U g=U(f[u])+f[v];
                    total+=Wide(g)*m;
                    if(seeds[j/64]>>(j%64)&1)empty+=m;
                    U cost=min<U>(bins-1,g*8192/mean+U(h)*w*8192/130000);
                    histogram[cost/16]+=m;
                }
                cout<<"cost "<<k<<" "<<decimal(total)<<" "<<decimal(empty);
                for(int i=0;i<bins/16;i++)if(histogram[i])cout<<" "<<16*i<<":"<<histogram[i];
                cout<<endl;
            }
        }
        if(d==27)break;
        observed_step(f.data(),next.data(),q.data(),r.data(),d>=10?4:0,
                      d<=10,seeds.data(),[](int,const U*){});
        f.swap(next);
        cerr<<d<<" "<<elapsed()<<endl;
    }
}
