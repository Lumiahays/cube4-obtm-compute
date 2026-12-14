#include "anchor.hpp"
// Pure forward replay, no implicit middle quotient. Both input and final cut are unoriented.
#include <bits/stdc++.h>
using namespace std;
using U=uint32_t;using W=uint64_t;
constexpr U F=(1u<<24)-1,RL=255<<16;
struct Move{
 U a[3][256]{},p=0;
 void read(){
   int v[24];U seen=0;
   for(int i=0;i<24;i++){
     int j;cin>>j;assert(cin&&j>=0&&j<24);v[i]=j;seen|=1u<<j;
     for(int k=0;k<i;k++)p^=v[k]>j;
   }
   assert(seen==F);
   for(int t=0;t<3;t++)for(U x=1;x<256;x++)
     a[t][x]=a[t][x&(x-1)]|(1u<<v[t*8+__builtin_ctz(x)]);
 }
 U operator()(U x)const{return a[0][x&255]+a[1][(x>>8)&255]+a[2][x>>16];}
} cp[36],ep[36];
struct S{U a,b,c,h,p;
 void step(int m){
    assert(m>=0&&m<36);
    a=cp[m](a);b=cp[m](b);c=cp[m](c);h=ep[m](h);p^=ep[m].p;
 }
 void finish(){
    if(a==255){step(24);step(35);}
    else if(a==65280){step(18);step(29);}
    assert(a==RL&&(b==255||b==65280)&&!p&&(c&~a)==0);
    U q=min(c,RL^c)>>16;
    assert(q==15||q==51||q==60||q==90||q==102||q==105);
    assert(h==4095||h==(F^4095));
 }
};
vector<array<int,7>> raw;
vector<W> got(1u<<23);
int main(int argc,char **argv){
 assert(argc==3);
 int base=atoi(argv[2]);assert(base>=5&&base<=8);
 for(int i=0;i<36;i++){cp[i].read();ep[i].read();assert(ep[i].p==U(i>=18&&i%3!=1));}
 ifstream in("stems.csv");string line;while(getline(in,line))raw.emplace_back();in.clear();in.seekg(0);
 for(auto &w:raw){string l;getline(in,l);for(auto &c:l)if(c==',')c=' ';istringstream s(l);for(int &m:w){s>>m;assert(s&&m>=0&&m<36);}}
 vector<U> C;
 for(U i=0;i<(1u<<(31-__builtin_clz(ANCHOR_A)));i++)if((i&ANCHOR_A)==i&&__builtin_popcount(i)==4)C.push_back(i);
 assert(C.size()==35);
 ifstream f(argv[1],ios::binary);assert(f);
 size_t count=0;U h;W w;array<int,18> lengths{};
 while(f.peek()!=EOF){
   f.read((char*)&h,4);f.read((char*)&w,8);assert(f);
   const int i=w>>48,j=h>>24;h&=0xffffff;
   assert(i<int(raw.size())&&j<35&&h<(1u<<23)&&__builtin_popcount(h)==12);
   S s{ANCHOR_A,ANCHOR_B,C[j],h,ANCHOR_P};
   int d=base;for(int k=0;k<base;k++)s.step(raw[i][k]);
   for(W z=w&((1ull<<48)-1);z;z>>=6){s.step((z&63)-1);++d;}
   assert(d<=base+8);
   s.finish();lengths[d]++;
   W bit=1ull<<j;assert(!(got[h]&bit));got[h]|=bit;
   count++;
 }
 cout<<"verified raw paths "<<count<<endl;
 for(int i=base;i<=base+8;i++)cout<<i<<" "<<lengths[i]<<endl;
 ofstream o("checked.bin",ios::binary);o.write((char*)got.data(),got.size()*8);assert(o);
}
