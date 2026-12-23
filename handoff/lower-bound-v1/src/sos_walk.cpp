// Exact counts in base 2^64. All intermediates are nonnegative and < 2^192.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using Wide=__uint128_t;
struct Count {
    uint64_t a,b,c;
    void add(Count v,uint64_t q=1){
        Wide x=Wide(v.a)*q+a;
        Wide y=Wide(v.b)*q+b+(x>>64);
        a=x;b=y;c+=v.c*q+(y>>64);
    }
    void sub(Count v){
        uint64_t low=a<v.a;
        c-=v.c+(b<v.b||(b==v.b&&low));
        b-=v.b+low;a-=v.a;
    }
};
static_assert(sizeof(Count)==24);
using Mat=vector<Count>;
using Arcs=vector<vector<pair<int,uint32_t>>>;
const int sizes[]={0,0,0,3,208,8474,128207,773791,3895688};
struct Walk{
    Mat total,f[9],sum;
    Walk(int s):total(s),sum(s){for(auto &v:f)v.resize(s);}
    void step(int m,int n,const vector<int>* p){
        Mat t(m*n),u(m*n);
        // Ascending b: overwritten f rows are never read again.
        for(int b=0;b<9;b++){
            u=total;
            for(int h=b;h<b/3*3+3;h++)
                for(int i=0;i<m*n;i++)u[i].sub(f[h][i]);
            for(int i=0;i<m;i++){
                auto a=&u[p[3*b][i]*n],r=&u[p[3*b+1][i]*n],s=&u[p[3*b+2][i]*n];
                for(int j=0;j<n;j++){
                    auto v=a[j];v.add(r[j]);v.add(s[j]);
                    f[b][i*n+j]=v;t[i*n+j].add(v);
                }
            }
        }
        total.swap(t);
    }
    void collect(){for(size_t i=0;i<sum.size();i++)sum[i].add(total[i]);}
};
int main(){
    string name;int m,n;
    while(cin>>name>>m>>n){
        Walk raw(m*n),marked(m*n);
        for(int i=0;i<m;i++){
            int h;cin>>h;
            if(h>=0)raw.total.at(i*n+h).a=1;
        }
        raw.collect();
        vector<int> p[27];
        for(auto &q:p){q.resize(m);for(auto &x:q){cin>>x;assert(cin&&0<=x&&x<m);}}
        ifstream in("build/mark-"+name+".bin",ios::binary);
        Arcs B[9];
        for(int k=3;k<=8;k++){
            B[k].resize(m);
            vector<int64_t> cols(m);
            for(auto &row:B[k]){
                vector<uint32_t> a(m);
                in.read((char*)a.data(),4*m);assert(in);
                int64_t sum=0;
                for(int j=0;j<m;j++)if(a[j]){
                    row.emplace_back(j*n,a[j]);sum+=a[j];cols[j]+=a[j];
                }
                assert(sum==sizes[k]);
            }
            for(auto x:cols)assert(x==sizes[k]);
        }
        assert(in.peek()==EOF);
        Mat history[9];history[0]=raw.total;
        for(int d=1;d<=35;d++){
            raw.step(m,n,p);raw.collect();
            history[d%9]=raw.total;
            marked.step(m,n,p);
            // An empty suffix has no last class. It only enters total.
            for(int k=3;k<=min(d,8);k++){
                const auto &src=history[(d-k)%9];
                for(int i=0;i<m;i++){
                    auto dest=&marked.total[i*n];
                    for(auto [y,c]:B[k][i]){
                        auto a=&src[y];
                        for(int j=0;j<n;j++)dest[j].add(a[j],c);
                    }
                }
            }
            marked.collect();
        }
        ofstream out("build/walk-"+name+".bin",ios::binary);
        for(auto w:{&raw,&marked})
            out.write((char*)w->sum.data(),m*n*sizeof(Count));
        assert(out);cerr<<name<<" complete\n";
    }
}
