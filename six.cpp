// All 35 internal partitions at ONE fixed support. Unrestricted OBTM after the 11-letter prefixes.
#include <bits/stdc++.h>
using namespace std;
using U=uint32_t; using W=uint64_t;
constexpr U F=0xffffff, A=0xff0000, J=4095;
U half(U x){return min(x,x^F);}
int inv(int m){return m+2-2*(m%3);}
struct Op {
 U t[3][256]{};
 void read(){
    U seen=0;
    for(int i=0;i<24;i++){
       int j;cin>>j;assert(cin&&j>=0&&j<24);seen|=1u<<j;
       for(int k=0;k<256;k++)if((k>>(i%8))&1)t[i/8][k]|=1u<<j;
    }assert(seen==F);
 }
 U operator()(U x)const{return t[0][x&255]|t[1][x>>8&255]|t[2][x>>16];}
} cp[36],ep[36],pull[110];
int z[110][35];U C[35],Q[35];
struct S{
 U a,b,c,p;
 W key()const{return W(a)|(W(b|c)<<24)|(W(p)<<48);}
 S step(int i)const{
   U x=cp[i](a),y=cp[i](b),h=cp[i](c);
   return {x,min(y,F^x^y),min(h,x^h),U(p^(i>=18&&i%3!=1))};
 }
};
struct Item{U h; W w;};
vector<pair<S,U>> goals;
unordered_map<W,U> goal;
unordered_map<W,vector<Item>> mid;
void back(S s,U h,W path,int d){
  mid[s.key()].push_back({h,path});
  if(d)for(int m=0;m<36;m++)back(s.step(m),half(ep[m](h)),(path<<6)|(inv(m)+1),d-1);
}
int len(W w){return w?(64-__builtin_clzll(w)+5)/6:0;}
using Row=vector<Item>;
bool cmp(Item a,Item b){return a.h<b.h||(a.h==b.h&&a.w<b.w);}
void slim(Row &x){
 sort(x.begin(),x.end(),cmp);
 x.erase(unique(x.begin(),x.end(),[](auto a,auto b){return a.h==b.h;}),x.end());
}
void fwd(S s,W path,int n,int d,Row &res){
 auto t=mid.find(s.key());
 if(t!=mid.end()){
   W pre=0;for(auto q=path;q;q>>=6)pre=(pre<<6)|(q&63);
   for(Item it:t->second){
      U h=it.h;for(auto q=path;q;q>>=6)h=ep[inv(int(q&63)-1)](h);
      res.push_back({half(h),pre|(it.w<<(6*n))});
   }
 }
 if(d)for(int m=0;m<36;m++)fwd(s.step(m),(path<<6)|(m+1),n+1,d-1,res);
}
array<Row,35> table;
void build(int d){
 mid.clear();for(auto [s,h]:goals)back(s,h,0,6-d);
 for(auto& [k,v]:mid)slim(v);
 cout<<"split "<<d<<"+"<<6-d<<" center keys "<<mid.size()<<endl;
 for(int j=0;j<35;j++){
    S start{A,255,Q[j],0};Row x;
    fwd(start,0,0,d,x);slim(x);
    for(auto [h,w]:x){
       assert(h<1u<<23&&__builtin_popcount(h)==12&&len(w)<=6);
       S s=start;
       for(W q=w;q;q>>=6){int m=int(q&63)-1; assert(m>=0&&m<36); s=s.step(m);h=ep[m](h);}
       assert(goal.count(s.key())&&goal.at(s.key())==half(h));
    }
    if(d==3)table[j].swap(x);
    else{
       assert(x.size()==table[j].size());
       for(size_t i=0;i<x.size();i++)assert(x[i].h==table[j][i].h&&len(x[i].w)==len(table[j][i].w));
    }
 }
}
void exportset(int depth){
 vector<W> ok(1<<23);
 for(int j=0;j<35;j++){
    W bit=1ull<<j;
    for(int i=0;i<110;i++){
       const auto &g=pull[i];
       for(auto x:table[z[i][j]])if(len(x.w)<=depth)ok[half(g(x.h))]|=bit;
    }
 }
 array<int,35> counts{};int common=0;
 for(W u:ok){
   common+=u==(1ull<<35)-1;
   for(;u;u&=u-1)counts[__builtin_ctzll(u)]++;
 }
 string name="hits"+to_string(depth);
 ofstream f(name+".bin",ios::binary);f.write((char*)ok.data(),ok.size()*sizeof(W));assert(f);
 ofstream t(name+".tsv");t<<"C\thits\tstrict_prefixes\n";
 cout<<name<<" min/max "<<*min_element(counts.begin(),counts.end())<<" "<<*max_element(counts.begin(),counts.end())<<" intersection "<<common<<endl;
 for(int i=0;i<35;i++){
   int k=0;for(int j=0;j<110;j++)k+=goal.count(S{A,255,Q[z[j][i]],0}.key());
   t<<C[i]<<"\t"<<counts[i]<<"\t"<<k<<'\n';
 }
}
int main(){
 for(int i=0;i<36;i++){cp[i].read();ep[i].read();}
 for(int i=0;i<18;i++){
    S s;U h;cin>>s.a>>s.b>>s.c>>s.p>>h;
    goals.emplace_back(s,h);goal[s.key()]=h;
 }
 assert(goal.size()==18);
 int n=0; for(U i=0;i<128;i++)if(__builtin_popcount(i)==4)Q[n++]=i<<16;assert(n==35);
 for(auto &c:C)cin>>c;
 for(int j=0;j<110;j++){
   pull[j].read();W bits=0;
   for(auto &x:z[j]){cin>>x;assert(cin&&x>=0&&x<35);bits|=1ull<<x;}
   assert(bits==(1ull<<35)-1);
 }
 build(3);build(4);cout<<"independent cuts agree in masks and min lengths"<<endl;
 ofstream f("suffix.bin",ios::binary);size_t total=0;
 for(int j=0;j<35;j++){
    U n=U(table[j].size());total+=n;f.write((char*)&n,4);
    for(auto a:table[j]){f.write((char*)&a.h,4);f.write((char*)&a.w,8);}
 }
 assert(f);cout<<"all suffix witnesses "<<total<<endl;
 exportset(6);exportset(5);return 0;
}
