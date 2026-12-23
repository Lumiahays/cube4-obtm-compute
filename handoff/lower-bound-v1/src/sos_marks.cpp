// Sum the pullbacks of all allowed deletion witnesses, by pattern length.
// A face-conditioned witness is charged even when its colours do not match.
#define RELATIONS_LIBRARY
#include "relations.cpp"
using Matrix=vector<uint32_t>;
struct PairTable{
    int a,b,n,m;
    vector<pair<int,int>> pts;
    int ix[24][24];
    Matrix counts[9];
    PairTable(int x,int y):a(x),b(y){
        n=x==3?21:24;m=y==3?21:24;
        for(int i=0;i<n;i++)for(int j=0;j<m;j++){
            if(x==y&&(x==3?i/3==j/3:i==j))continue;
            ix[i][j]=pts.size();pts.emplace_back(i,j);
        }
        for(int k=3;k<=8;k++)counts[k].resize(pts.size()*pts.size());
    }
    void add(const Perm &p,int k){
        auto *h=counts[k].data();
        int d=pts.size();
        // Same-type pairs in reversed order give the same statistic.
        const uint8_t *l=p.data()+a,*r=p.data()+b;
        for(int i=0;i<d;i++){
            auto [u,v]=pts[i];
            if(a==b&&u>v)continue;
            h[i*d+ix[l[u]-a][r[v]-b]]++;
        }
    }
    void save(const string &name){
        int d=pts.size();
        ofstream out("build/mark-"+name+".bin",ios::binary);
        for(int k=3;k<=8;k++){
            auto &h=counts[k];
            if(a==b)for(int i=0;i<d;i++){
                auto [u,v]=pts[i];if(u<v)continue;
                for(int j=0;j<d;j++){
                    auto [x,y]=pts[j];
                    h[i*d+j]=h[ix[v][u]*d+ix[y][x]];
                }
            }
            out.write((const char*)h.data(),h.size()*sizeof(h[0]));
        }
        assert(out);
    }
};
int main(){
    init();
    vector<PairTable> t;
    for(int x:{48,24,3})for(int y:{48,24,3})if(x>=y)t.emplace_back(x,y);
    int64_t size[9]={};
    for(auto file:{"data/six.txt","data/seven.txt","build/eight.txt","build/face-rules.txt"}){
        ifstream in(file);assert(in);string line;
        while(getline(in,line)){
            auto w=line.substr(0,line.find(' '));
            int k=w.size();assert(k>=3&&k<=8);size[k]++;
            Perm p=id;
            for(auto c:w)p=turn(p,c-'a');
            for(auto &v:t)v.add(p,k);
        }
        cerr<<file<<" processed\n";
    }
    for(int k=3;k<=8;k++)cerr<<size[k]<<" ";
    cerr<<endl;
    int i=0;
    for(auto name:{"CC","CW","CK","WW","WK","KK"})t[i++].save(name);
}
