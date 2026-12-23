// Combine the seven-move normal form with protected opposite-colour pairs.
#include <cstdint>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <queue>
#include <string>
#include <vector>

using namespace std;
using Wide=unsigned __int128;
struct UInt {
    uint64_t a=0,b=0,c=0;
    UInt(uint64_t x=0):a(x){}
    UInt& operator+=(const UInt& v){
        Wide x=Wide(a)+v.a, y=Wide(b)+v.b+(x>>64);
        a=x; b=y; c+=v.c+(y>>64);
        return *this;
    }
    bool operator!=(int x)const{assert(x==0);return a|b|c;}
};
UInt operator+(UInt x,const UInt& y){return x+=y;}
UInt operator*(UInt x,unsigned m){
    Wide s=Wide(x.a)*m,t=Wide(x.b)*m+(s>>64);
    x.a=s;x.b=t;x.c=x.c*m+(t>>64);
    return x;
}
ostream& operator<<(ostream& out,UInt x){
    string s;
    do {
        Wide v=(Wide(x.c%10)<<64)|x.b,w=((v%10)<<64)|x.a;
        s+=char('0'+w%10);
        x.c/=10;x.b=v/10;x.a=w/10;
    }while(x!=0);
    return out<<string(s.rbegin(),s.rend());
}
using Row=array<int,27>;
constexpr int T=3;
vector<Row> go(1);
void forbid(const string &s){
    int u=0;
    for(size_t i=0;i<s.size();i++){
        int a=s[i]-'a';assert(0<=a&&a<27);
        if(i+1==s.size()){
            assert(go[u][a]==0);
            go[u][a]=-1;
        }else{
            if(go[u][a]==0){
                go[u][a]=go.size();
                go.emplace_back();
            }
            u=go[u][a];assert(u>0);
        }
    }
}
void build(bool eight=false){
    go.reserve(eight?5500000:710000);
    for(int a=0;a<27;a++)for(int b=0;b<27;b++)
        if(a/9==b/9&&a/3>=b/3)forbid(string{char('a'+a),char('a'+b)});
    vector<string> files{"data/six.txt","data/seven.txt"};
    if(eight)files.push_back("build/eight.txt");
    for(string file:files){
        ifstream in(file);assert(in);
        string line;
        while(getline(in,line))forbid(line.substr(0,line.find(' ')));
    }
    queue<pair<int,int>> q;
    for(int i:go[0]){assert(i>0);q.push({i,0});}
    while(!q.empty()){
        auto [u,f]=q.front();q.pop();
        for(int a=0;a<27;a++){
            int v=go[u][a],w=go[f][a];
            if(v==0)go[u][a]=w;
            if(v>0){assert(w>=0);q.push({v,w});}
        }
    }
    if(!eight)assert(go.size()==705485);
}
template<int K>
void count_words(){
    int size=0;cin>>size;assert(size==K);
    array<Row,K> trans;
    for(auto &row:trans)for(auto &v:row){
        cin>>v;assert(cin && -1<=v && v<K);
    }
    int n=go.size();
    vector<array<unsigned,T+1>> ext(n);
    for(auto &v:ext)v[0]=1;
    for(int t=1;t<=T;t++)for(int u=0;u<n;u++)
        for(int v:go[u])if(v>=0)ext[u][t]+=ext[v][t-1];
    // Keep an unrestricted class as an independent total.
    using Vec=array<UInt,K+1>;
    vector<Vec> f(n),next(n);
    f[0][0]=f[0][K]=1;
    for(int d=0;d<=35;d++){
        array<UInt,T+1> ends{};
        UInt total=0;
        for(int u=0;u<n;u++){
            total+=f[u][K];
            UInt keep; for(int j=0;j<K;j++)keep+=f[u][j];
            if(keep!=0)for(int t=0;t<=T;t++)ends[t]+=keep*ext[u][t];
        }
        cout<<d<<" "<<total;
        for(auto e:ends)cout<<" "<<e;
        cout<<endl;
        if(d==35)break;
        fill(next.begin(),next.end(),Vec{});
        for(int u=0;u<n;u++)if(f[u][K]!=0){
            for(int a=0;a<27;a++){
                int v=go[u][a];if(v<0)continue;
                next[v][K]+=f[u][K];
                for(int j=0;j<K;j++)if(f[u][j]!=0){
                    int k=trans[j][a];
                    if(k>=0)next[v][k]+=f[u][j];
                }
            }
        }
        f.swap(next);
    }
}
#ifndef TRACKER_LIBRARY
int main(){
    build();
    count_words<4>();
    count_words<13>();
}
#endif
