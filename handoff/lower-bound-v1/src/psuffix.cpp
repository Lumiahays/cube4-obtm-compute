// Cumulative nonempty continuations starting off the distinguished axis.
#define BACKWARD_LIBRARY
#include "backward.cpp"
#include <fstream>
#include <string>
int main(){
    init();catalogue(8);
    auto goal=orbit({27,2319,6364,50});
    assert(goal.size()==288);
    vector<U> seeds(blocks.size());
    set<int> marked;
    for(auto s:goal)marked.insert(indexof(s)/64);
    U mass=0;
    for(int b:marked)for(int i=0;i<64;i++)if(goal.count(sample(b*64+i))){
        seeds[b]|=U(1)<<i;mass+=blocks[b].weight;
    }
    assert(mass==64*288);
    int n=blocks.size()*64,id=indexof(solved());
    assert(n==130209920);
    connect();
    vector<uint32_t> f(n),next(n),q(n),r(n);
    for(int d=1;d<=29;d++){
        observed_step(f.data(),next.data(),q.data(),r.data(),d>10?4:0,d<=11,
                      seeds.data(),[](int,const U*){});
        f.swap(next);
        cerr<<d<<" "<<elapsed()<<endl;
        if(d<19)continue;
        U high=0,low=UINT64_MAX;
        for(int i=0;i<n;i++){
            auto [x,y]=links[i];U v=U(f[x])+f[y];
            high=max(high,v);low=min(low,v);
        }
        int shift=0;while((high>>shift)>65535)shift++;
        ofstream out("build/ps-"+to_string(d)+".bin",ios::binary);
        vector<uint16_t> buf(1<<16);
        Wide sum=0;
        for(int i=0;i<n;i++){
            auto [x,y]=links[i];U v=U(f[x])+f[y];
            buf[i%buf.size()]=v>>shift;
            sum+=v*blocks[i/64].weight;
            if(i+1==n||(i+1)%buf.size()==0)
                out.write((const char*)buf.data(),2*(1+i%buf.size()));
        }
        assert(out&&out.tellp()==2*n);
        auto [x,y]=links[id];
        cout<<d<<" "<<low<<" "<<high<<" "<<shift<<" "<<U(f[x])+f[y]<<" "<<decimal(sum)<<endl;
    }
}
