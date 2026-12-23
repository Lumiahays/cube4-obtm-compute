#define RELATIONS_LIBRARY
#include "relations.cpp"
#include <chrono>
#include <numeric>
#include <set>
#include <map>
#include <unordered_set>
#include <omp.h>
using U=uint64_t;using U128=__uint128_t;using C=array<uint8_t,24>;
vector<V>W,Cent;vector<pair<V,int>>K;
array<array<int,3>,6>hs;
array<C,6>wg,cg,kg;array<C,27>wi;array<Perm,27>fw;
array<int,24>orb,partner,gorb,col;vector<vector<int>>O;array<vector<int>,7>typeorbs;
array<array<C,6>,24>cm; // map source slots to selected canonical orbit; only original orbit entries matter.
void setup(){
 init();array<int,3>h{0,1,2};int r=0;do{hs[r++]=h;}while(next_permutation(h.begin(),h.end()));
 for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3}){V v{x,y,z};int n=(abs(x)==3)+(abs(y)==3)+(abs(z)==3);if(n==2)W.push_back(v);if(n==1)Cent.push_back(v);if(n==3)for(int a=0;a<3;a++)K.push_back({v,a});}
 for(int h=0;h<6;h++)for(int i=0;i<24;i++){
  auto s=[&](V v){V q;for(int a=0;a<3;a++)q[hs[h][a]]=v[a];return q;};
  wg[h][i]=find(W.begin(),W.end(),s(W[i]))-W.begin();
  cg[h][i]=find(Cent.begin(),Cent.end(),s(Cent[i]))-Cent.begin();
  kg[h][i]=find(K.begin(),K.end(),make_pair(s(K[i].first),hs[h][K[i].second]))-K.begin();
 }
 orb.fill(-1);for(int i=0;i<24;i++)if(orb[i]<0){set<int>t;for(auto &p:wg)t.insert(p[i]);int a=O.size();O.emplace_back(t.begin(),t.end());for(int j:t)orb[j]=a;typeorbs[t.size()].push_back(a);}
 assert(O.size()==6&&typeorbs[3].size()==4&&typeorbs[6].size()==2);
 for(int i=0;i<24;i++)for(int b:typeorbs[O[orb[i]].size()]){
  bool ok=false;
  for(int j:O[b]){
   bool stab=true;for(int h=0;h<6;h++)if((wg[h][i]==i)!=(wg[h][j]==j))stab=false;
   if(!stab)continue;
   for(int h=0;h<6;h++)cm[i][b][wg[h][i]]=wg[h][j];ok=true;break;
  }assert(ok);
 }
 int g=0;while(hs[g]!=array<int,3>{1,2,0})g++;
 gorb.fill(-1);for(int i=0,k=0;i<24;i++)if(gorb[i]<0){int j=i;do{gorb[j]=k;j=wg[g][j];}while(j!=i);k++;}
 for(int i=0;i<24;i++){auto p=W[i];for(int&a:p)if(abs(a)==1)a=-a;partner[i]=find(W.begin(),W.end(),p)-W.begin();auto v=Cent[i];int a=abs(v[0])==3?0:abs(v[1])==3?1:2;col[i]=2*a+(v[a]>0);}
 for(int m=0;m<27;m++){for(int i=0;i<24;i++)wi[m][i]=move_map[m][24+i]-24;for(int i=0;i<72;i++)fw[m][i]=move_map[m][i];}
}
pair<U128,int> canon(C const&p){
 // Canonical left C(S3) coset of inverse physical action.
 const C*maps[6]{};int n3=0,n6=0,chi=0;U128 z=0;
 for(int i=0;i<24;i++){int j=p[i],o=orb[j];if(!maps[o]){int b=O[o].size()==3?typeorbs[3][n3++]:typeorbs[6][n6++];maps[o]=&cm[j][b];if(O[o].size()==6)chi^=gorb[(*maps[o])[O[o][0]]]!=gorb[O[b][0]];}z=(z<<5)|(*maps[o])[j];}
 return {z,chi};
}
struct Row{U hi,lo;uint32_t word;uint16_t bd;bool operator<(const Row&r)const{return hi!=r.hi?hi<r.hi:lo<r.lo;}};
vector<Row>bank[7];
bool eq(Row const&a,Row const&b){return a.hi==b.hi&&a.lo==b.lo;}
void gen(C const&p,int d,int D,uint32_t w,int fm,int lm,int lx){auto[z,chi]=canon(p);bank[d].push_back({U(z>>64),U(z),w,uint16_t(fm|(lm<<4)|(lx<<8)|(chi<<12))});if(d==D)return;
 for(int m=0;m<27;m++){int cat=m/3;if(d&&lx/3==cat/3&&lx>=cat)continue;C q;for(int i=0;i<24;i++)q[i]=p[wi[m/3*3+2-m%3][i]];gen(q,d+1,D,(w<<5)|m,d?fm:cat,d&&lx/3==cat/3?lm:cat,cat);}
}
vector<int>dec(uint32_t w,int n){vector<int>a(n);for(int i=n-1;i>=0;i--){a[i]=w&31;w>>=5;}return a;}
vector<int>rev(vector<int>a){vector<int>b;for(int e=a.size();e;){int i=e-1;while(i&&a[i-1]/9==a[e-1]/9)i--;for(int j=i;j<e;j++)b.push_back(a[j]/3*3+2-a[j]%3);e=i;}return b;}
bool anchor(vector<int>const&w){for(auto h:hs){int odd=(h[0]>h[1])^(h[0]>h[2])^(h[1]>h[2]);vector<int>q;for(int m:w)q.push_back(9*h[m/9]+3*(m/3%3)+(odd?2-m%3:m%3));if(q<w)return false;}return true;}
array<int,7>test(vector<int>const&w,Perm&p){p=id;for(int m:w)for(int i=0;i<72;i++)p[i]=fw[m][p[i]];
 C pc;for(int i=0;i<24;i++)pc[p[48+i]-48]=i;
 bool kor=true,cc=true,cl=true,cross=true,split=true;for(int i=0;i<24;i++){int a=p[24+i]-24,b=p[24+partner[i]]-24;if(gorb[partner[a]]==gorb[b])cross=false;if(partner[a]==b)split=false;for(int h=0;h<6;h++){
   assert(p[24+wg[h][i]]==24+wg[h][a]);
   if(p[kg[h][i]]!=kg[h][p[i]])kor=false;
   if(p[48+cg[h][i]]!=48+cg[h][p[48+i]-48])cl=false;
   if(col[pc[cg[h][p[48+i]-48]]]!=col[cg[h][i]])cc=false;
 }}
 int chi=0;for(int o:typeorbs[6]){int j=p[24+O[o][0]]-24;chi^=gorb[j]!=gorb[O[orb[j]][0]];}assert(!cl||cc);assert(!cross||chi);return {kor&&cc,kor&&cl,cross,split,anchor(w),kor,chi};
}

using Hist=array<array<array<U,2>,9>,9>;
int main(int argc,char**argv){
 int D=argc>1?stoi(argv[1]):5,th=argc>2?stoi(argv[2]):8;assert(D<=6);omp_set_num_threads(th);setup();C I;iota(I.begin(),I.end(),0);
 U A[13]={1,27,567,11745};for(int n=4;n<=12;n++)A[n]=18*A[n-1]+54*A[n-2]+54*A[n-3];for(int j=0;j<=D;j++)bank[j].reserve(A[j]);
 auto st=chrono::steady_clock::now();gen(I,0,D,0,9,9,9);
 for(int d=0;d<=D;d++){assert(bank[d].size()==A[d]);sort(bank[d].begin(),bank[d].end());cerr<<"BANK "<<d<<" sec "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<"\n";}
 cout<<"n wing0 wing1 noncenter0 noncenter1 visible0 visible1 label0 label1 wingcross Ncross visiblecross\n";
 ofstream out("return-hist.tsv");out<<"n first last chi wing noncenter\n";
 ofstream eff("noncenter-effects.tsv");eff<<"n word chi wingperm\n";
 map<C,string>effects;
 for(int n=1;n<=2*D;n++){
  auto&a=bank[n/2];auto&b=bank[n-n/2];size_t i=0,j=0;struct Pair{uint32_t u,v;int chi;};vector<Pair>pairs;
  while(i<a.size()&&j<b.size()){if(a[i]<b[j]){i++;continue;}if(b[j]<a[i]){j++;continue;}size_t x=i+1,y=j+1;while(x<a.size()&&eq(a[x],a[i]))x++;while(y<b.size()&&eq(b[y],b[j]))y++;
   for(size_t u=i;u<x;u++)for(size_t v=j;v<y;v++){int l=(a[u].bd>>8)&15,f=(b[v].bd>>4)&15;if(n==1||l/3!=f/3||l<f)pairs.push_back({a[u].word,b[v].word,(a[u].bd^b[v].bd)>>12});}i=x;j=y;}
  array<U,11>z{};Hist r{},nr{};
  #pragma omp parallel
  {
   array<U,11>zz{};Hist rr{},nn{};map<C,pair<string,int>>ee;
   #pragma omp for schedule(static)
   for(size_t k=0;k<pairs.size();k++){auto[u,v,chi]=pairs[k];auto w=dec(u,n/2),b=rev(dec(v,n-n/2));w.insert(w.end(),b.begin(),b.end());Perm p;auto f=test(w,p);assert(f[6]==chi);int first=w.front()/3,last=w.back()/3;
    rr[first][last][chi]++;zz[chi]++;zz[8]+=f[2];if(f[5]){nn[first][last][chi]++;zz[2+chi]++;zz[9]+=f[2];C wp;for(int t=0;t<24;t++)wp[t]=p[24+t]-24;string s;for(int m:w)s+=char('a'+m);auto it=ee.find(wp);if(it==ee.end()||s<it->second.first)ee[wp]={s,chi};}if(f[0])zz[4+chi]++;if(f[1])zz[6+chi]++;zz[10]+=f[0]&&f[2];
   }
   #pragma omp critical
   {for(int t=0;t<11;t++)z[t]+=zz[t];for(int f=0;f<9;f++)for(int l=0;l<9;l++)for(int c=0;c<2;c++){r[f][l][c]+=rr[f][l][c];nr[f][l][c]+=nn[f][l][c];}for(auto&[p,v]:ee){auto it=effects.find(p);if(it==effects.end()||it->second.size()==n&&v.first<it->second)effects[p]=v.first;}}
  }
  for(int f=0;f<9;f++)for(int l=0;l<9;l++)for(int c=0;c<2;c++)if(r[f][l][c])out<<n<<" "<<f<<" "<<l<<" "<<c<<" "<<r[f][l][c]<<" "<<nr[f][l][c]<<"\n";
  cout<<n;for(U a:z)cout<<" "<<a;cout<<"\n";cout.flush();cerr<<"LAYER "<<n<<" effects "<<effects.size()<<" sec "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<"\n";
 }
 for(auto&[p,s]:effects){int chi=0;for(int o:typeorbs[6]){int j=p[O[o][0]];chi^=gorb[j]!=gorb[O[orb[j]][0]];}eff<<s.size()<<" "<<s<<" "<<chi<<" ";for(int a:p)eff<<char('a'+a);eff<<"\n";}
}

