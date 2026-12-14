#include "anchor.hpp"
// Select stems for a single projected support, ignoring the 4/4 splits only here.
#define main old_six_main
#include "six.cpp"
#undef main
constexpr int NB=23;
const W mask=(1ull<<49)-1;
W tab[1<<NB];
W pack3(U a,U b,int p){
 U c=F^a^b;
 if(a>b)swap(a,b);
 if(b>c)swap(b,c);
 if(a>b)swap(a,b);
 return W(a)|(W(b)<<24)|(W(p)<<48);
}
W move3(W k,int m){
 return pack3(cp[m](k&F),cp[m]((k>>24)&F),int(k>>48)^(m>=18&&m%3!=1));
}
W &entry(W k){
 W x=k*0xbf58476d1ce4e5b9ULL;x^=x>>31;x*=0x94d049bb133111ebULL;
 int i=x>>(64-NB);
 while(tab[i]&&(tab[i]&mask)!=k)i=(i+1)&((1<<NB)-1);
 return tab[i];
}
void table6(){
 W init=pack3(255,65280,0);vector<W> front{init},y;
 entry(init)=init;
 int nn=1;
 for(int i=1;i<=6;i++){
   y.clear();
   for(auto k:front)for(int m=0;m<36;m++){
     W h=move3(k,m);W&t=entry(h);if(!t){assert(++nn<=6500000);t=h|(W(i)<<49);y.push_back(h);}
   }
   front.swap(y);cout<<"support depth "<<i<<" nodes "<<front.size()<<endl;
 }
}
vector<array<int,10>> candidates;
array<int,10> w{};
size_t hist[14],work;
int width(int m){return (m/9+1)%3;} // fixed order for each axis
bool valid(int n,int m){
 return n==0||m/3%3!=w[n-1]/3%3||width(w[n-1])<width(m);
}
void tails(W x,int d,int n){
 if(n==7){w[9]=d;candidates.push_back(w);return;}
 if(d==0)return;
 for(int m=0;m<27;m++)if(valid(n,m)){
   auto y=move3(x,m);auto t=entry(y);
   if(t&&int(t>>49)==d-1){w[n]=m;tails(y,d-1,n+1);}
 }
}
void seek(W x,int n,int end){
 if(n==end){
    ++work;auto t=entry(x);
    if(t){
       int d=t>>49;
       if(n==5||d==6){hist[d+n]++;tails(x,d,n);}
    }
    return;
 }
 for(int m=0;m<27;m++)if(valid(n,m)){
    w[n]=m;seek(move3(x,m),n+1,end);
    if(work>=105000000||candidates.size()>=50000)return;
 }
}
int main(){
 for(int i=0;i<36;i++){cp[i].read();ep[i].read();}
 table6();
 auto p=pack3(ANCHOR_A,ANCHOR_B,ANCHOR_P);
 seek(p,0,5);
 cout<<"probes "<<work<<" stems after 5+6 "<<candidates.size()<<endl;
 seek(p,0,6);
 cout<<"support probes "<<work<<" candidates "<<candidates.size()<<endl;
 for(int i=5;i<=12;i++)cout<<"candidate prefix distance "<<i<<" "<<hist[i]<<endl;
 mt19937 eng(423109);
 shuffle(candidates.begin(),candidates.end(),eng);
 stable_sort(candidates.begin(),candidates.end(),[](const auto&x,const auto&y){return x[9]<y[9];});
 ofstream f("stems.csv");set<array<int,10>> distinct;
 for(auto v:candidates){
   v[7]=v[8]=0;if(!distinct.insert(v).second)continue;W u=p;for(int i=0;i<7;i++){if(i)f<<',';f<<v[i];u=move3(u,v[i]);}
   assert(entry(u)&&int(entry(u)>>49)==v[9]);f<<'\n';if(distinct.size()==2400)break;
 }
}
