// Accumulate the cost distribution of the residual inputs, by sign.
#define WEIGHTED_LIBRARY
#include "weighted_walk.cpp"
#include <fstream>
#include <map>
#include <string>
using Profile=array<Wide,27>;
struct Group {
    const Profile *counts;
    vector<pair<int,int>> edges;
};
vector<Group> paths[2];
constexpr int binWidth=16;
int main(){
    init();prepare();catalogue(8);
    const auto goal=orbit({27,2319,6364,50});
    vector<U> seeds(blocks.size());
    set<int> marked;
    for(auto s:goal)marked.insert(indexof(s)/64);
    U mass=0;
    for(int b:marked)for(int i=0;i<64;i++)if(goal.count(sample(b*64+i))){
        seeds[b]|=U(1)<<i;
        mass+=blocks[b].weight;
    }
    assert(goal.size()==288 && mass==64*288);
    int id=indexof(solved()),n=64*blocks.size();
    U mean[26]={},w[26]={};
    for(int d=1;d<=25;d++){
        cin>>mean[d]>>w[d];
        assert(cin && mean[d]<40000000 && w[d]<200 && (d<9 || mean[d]>0));
    }
    map<pair<int,int>,Profile> lookup;
    int i,h;
    while(cin>>i>>h){
        auto &row=lookup[{i,h}];
        for(int k=10;k<=26;k++){
            string v;cin>>v;assert(cin && v.size()<=32);
            for(char c:v){assert(c>='0' && c<='9');row[k]=10*row[k]+c-'0';}
        }
    }
    ifstream in("build/transport.dat",ios::binary);assert(in);
    while(in.read((char*)&i,4)){
        in.read((char*)&h,4);assert(in);
        const auto *p=&lookup.at({abs(i),h});
        paths[i<0].push_back({p,{}});
        auto &group=paths[i<0].back();
        for(;;){
            int j,m;
            in.read((char*)&j,4);assert(in);
            if(j==-1)break;
            in.read((char*)&m,4);assert(in && 0<=j && j<n && m>0);
            group.edges.emplace_back(j,m);
        }
    }
    vector<uint16_t> score(n),prices(n);
    for(int j=0;j<n;j++)score[j]=weightsAt(sample(j));
    for(int sign:{0,1})for(int k=10;k<=26;k++){
        Wide total=0,joint=0;
        for(auto &a:paths[sign]){
            U amount=0,moment=0;
            for(auto [j,m]:a.edges){amount+=m;moment+=U(m)*score[j];}
            total+=(*a.counts)[k]*amount;joint+=(*a.counts)[k]*moment;
        }
        cout<<"mass "<<sign<<" "<<k<<" "<<decimal(total)<<" "<<decimal(joint)<<endl;
    }
    connect();
    vector<uint32_t> f(n),next(n),q(n),r(n);
    for(int d=0;d<=25;d++){
        if(d>=9){
            for(int j=0;j<n;j++){
                auto [x,y]=links[j];
                U g=U(f[x])+f[y];
                prices[j]=min<U>(bins-1,g*8192/mean[d]+U(score[j])*w[d]*8192/130000)/binWidth;
            }
            auto [x,y]=links[id];
            cout<<"depth "<<d<<" "<<(U(f[id])+f[x]+f[y])<<endl;
            for(int sign:{0,1})for(int k:{34-d,35-d}){
                if(k<10)continue;
                vector<Wide> freq(bins/binWidth);
                for(auto &a:paths[sign]){
                    U local[bins/binWidth]={};
                    for(auto [j,m]:a.edges)local[prices[j]]+=m;
                    for(int t=0;t<bins/binWidth;t++)freq[t]+=local[t]*(*a.counts)[k];
                }
                cout<<"bins "<<sign<<" "<<k;
                for(int j=0;j<bins/binWidth;j++)if(freq[j])
                    cout<<" "<<j*binWidth<<":"<<decimal(freq[j]);
                cout<<endl;
            }
        }
        if(d==25)break;
        observed_step(f.data(),next.data(),q.data(),r.data(),d>=10?4:0,
                      d<=10,seeds.data(),[](int,const U*){});
        f.swap(next);
        cerr<<d<<" "<<elapsed()<<endl;
    }
}
