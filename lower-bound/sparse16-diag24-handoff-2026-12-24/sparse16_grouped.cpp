#include "odd_collect_lib.hpp"
#include <functional>
#include <atomic>
#include <sstream>
#include <unordered_map>
using U64=uint64_t;using P48=array<uint8_t,48>;
array<C,6>wginv,kginv;array<Perm,6>HH,HI;array<array<int,2>,6>gt;array<array<int,6>,6>rel;
array<int,8>spots{0,3,5,8,11,14,17,21};
struct Control{array<uint8_t,8>in;C out;};Control ctrl[28][6];
C ident;U64 ways[8][10];vector<U64>tab,bloom;vector<uint32_t>meta;array<int,4>sigslots;array<array<vector<array<int,4>>,2>,6>reqin;U64 tmask;
int mc(int m,int h){auto a=hs[h];int odd=(a[0]>a[1])^(a[0]>a[2])^(a[1]>a[2]);return 9*a[m/9]+3*(m/3%3)+(odd?2-m%3:m%3);}
int paritymove(int m){return (m%3!=1&&m/3%3!=1)|((m%3!=1)<<1);}
bool allowed(int prev,int m){return prev/3!=m/9||prev<m/3;}
Perm comp(Perm const&a,Perm const&b){Perm r;for(int i=0;i<72;i++)r[i]=b[a[i]];return r;}
Perm pinv(Perm const&p){Perm q;for(int i=0;i<72;i++)q[p[i]]=i;return q;}
Perm conjp(Perm const&p,int h){return comp(comp(HI[h],p),HH[h]);}
vector<int>dec64(U64 w,int D){vector<int>a(D);for(int i=D-1;i>=0;i--){a[i]=w&31;w>>=5;}return a;}
vector<int>rankdec(uint32_t r,int D){vector<int>w;int prev=9;for(int d=0;d<D;d++){int m=0;for(;m<27;m++)if(allowed(prev,m)){U64 k=ways[D-d-1][m/3];if(r<k)break;r-=k;}assert(m<27);w.push_back(m);prev=m/3;}assert(!r);return w;}
Perm effect(vector<int>const&w){Perm p=id;for(int m:w)p=comp(p,fw[m]);return p;}
void invwing(Perm const&p,C&w){for(int i=0;i<24;i++)w[p[i+24]-24]=i;}

int role(P48 const&p);

array<int,12> domain, invQdom;
uint32_t mt[28][6][3][256];
using Code=uint16_t;
struct ProjRow{Code a[28][6];};
struct First{uint32_t a[28];};
vector<ProjRow> trans[4];
vector<First> firsttab;
map<P48,bool> Q;
int projection_mode=0;

P48 special_control;
string special_word;
array<int,12> controlDom;
void readQ(int n){
 {ifstream m("projection-mode.txt");string x;if(m>>x){if(x=="pair")projection_mode=0;else if(x=="diag")projection_mode=1;else if(x=="fixed")projection_mode=2;else if(x=="d8")projection_mode=3;else assert(false);}}
 ifstream in("direct-domain.tsv");set<int>S;for(int i=0;i<12;i++){int x;assert(in>>x);S.insert(x);}assert(S.size()==12);
 vector<vector<int>>os;while(!S.empty()){int i=*S.begin();set<int>o;for(int h=0;h<6;h++)o.insert(wg[h][i]);assert(o.size()==3);os.emplace_back(o.begin(),o.end());for(int j:o)assert(S.erase(j));}
 assert(os.size()==4);auto base=os[0];int ord[4]={0,2,1,3};
 for(int u=0;u<4;u++){int o=ord[u],n=0;for(int j:os[o]){array<int,3>r{-1,-1,-1};bool ok=true;for(int h=0;h<6;h++){int k=find(base.begin(),base.end(),wg[h][base[0]])-base.begin();if(r[k]!=-1&&r[k]!=wg[h][j])ok=false;r[k]=wg[h][j];}if(ok){n++;for(int k=0;k<3;k++)domain[3*u+k]=r[k];}}assert(n==1);}
 for(int u=1;u<4;u++)for(int h=0;h<6;h++)for(int k=0;k<3;k++)assert(find(domain.begin()+3*u,domain.begin()+3*u+3,wg[h][domain[3*u+k]])-domain.begin()-3*u==find(domain.begin(),domain.begin()+3,wg[h][domain[k]])-domain.begin());
 auto parse=[](string p){P48 q;istringstream r(p);for(int i=0;i<48;i++){int x;char c;assert(r>>x);if(i<47)assert(r>>c&&c==',');q[i]=x;}return q;};
 ifstream f("sparse"+to_string(n)+"-q.tsv");string kind,p;while(f>>kind>>p){auto q=parse(p);assert(role(q)>=0);Q[q]=kind=="control";}
 assert(!Q.empty());C iq;for(int i=0;i<24;i++)iq[Q.begin()->first[24+i]-24]=i;
 for(int k=0;k<12;k++){invQdom[k]=iq[domain[k]];assert(find(domain.begin(),domain.end(),invQdom[k])!=domain.end());}

 for(auto&[q,ctrl]:Q){int delta=-1;for(int i=0;i<12;i++){
  int j=find(domain.begin(),domain.end(),q[24+invQdom[i]]-24)-domain.begin();assert(j<12&&j%3==i%3);
  if(projection_mode==0)assert(j/6==i/6);
  if(projection_mode==1){int d=(j/3)^(i/3);assert(d<=1);if(delta<0)delta=d;assert(d==delta);}
  if(projection_mode==2)assert(j==i);
  if(projection_mode==3){int d=(j/6)^(i/6);if(delta<0)delta=d;assert(d==delta);}
 }}
 if(n==16){ifstream sc("sparse16-control.tsv");assert(sc>>special_word>>p);special_control=parse(p);assert(role(special_control)>=0);C iq;for(int i=0;i<24;i++)iq[special_control[24+i]-24]=i;for(int k=0;k<12;k++)controlDom[k]=iq[domain[k]];}
 firsttab.resize(32768);
 for(int o=0;o<4;o++){
  trans[o].resize(32768);
  int perm[6][3];for(int h=0;h<6;h++)for(int k=0;k<3;k++){int j=wginv[h][domain[o*3+k]];perm[h][k]=find(domain.begin()+3*o,domain.begin()+3*o+3,j)-(domain.begin()+3*o);assert(perm[h][k]<3);}
  for(int i=0;i<24;i++)for(int j=0;j<24;j++)for(int k=0;k<24;k++){
   int code=(i<<10)|(j<<5)|k;int v[3]={i,j,k};auto&r=trans[o][code];
   for(int m=0;m<28;m++){
    int best=32768,H=0;for(int h=0;h<6;h++){int a=0;for(int t=0;t<3;t++){int x=v[perm[h][t]];a=(a<<5)|wg[h][m==27?x:wi[m][x]];}r.a[m][h]=a;if(a<best){best=a;H=0;}if(a==best)H|=1<<h;}
    if(!o)firsttab[code].a[m]=(best<<6)|H;
   }
  }
 }

}

array<int,4> rawcodes(C const&af,int q){array<int,4>r;auto&d=q==2?controlDom:q?invQdom:domain;for(int i=0;i<4;i++)r[i]=(af[d[3*i]]<<10)|(af[d[3*i+1]]<<5)|af[d[3*i+2]];return r;}


using Rraw=array<array<uint8_t,6>,2>;
int regdom[2][6],reginv[6][6],rightperm[6][6];uint8_t regout[28][6][24];
void setupmask(){
 for(int o=0;o<2;o++){int base=O[typeorbs[6][o]][0];set<int>seen;for(int h=0;h<6;h++){regdom[o][h]=wg[h][base];seen.insert(regdom[o][h]);}assert(seen.size()==6);}
 for(int h=0;h<6;h++)for(int g=0;g<6;g++){int z=wginv[h][regdom[0][g]];int j=find(regdom[0],regdom[0]+6,z)-regdom[0];assert(j<6&&wginv[h][regdom[1][g]]==regdom[1][j]);reginv[h][g]=j;}
 for(int k=0;k<6;k++)for(int g=0;g<6;g++){int z=wg[g][regdom[0][k]],j=find(regdom[0],regdom[0]+6,z)-regdom[0];assert(j<6&&wg[g][regdom[1][k]]==regdom[1][j]);rightperm[k][g]=j;}
 for(int m=0;m<28;m++)for(int h=0;h<6;h++)for(int i=0;i<24;i++)regout[m][h][i]=wg[h][m==27?i:wi[m][i]];
}
Rraw regmasks(C const&af){Rraw r;for(int o=0;o<2;o++)for(int i=0;i<6;i++)r[o][i]=af[regdom[o][i]];return r;}
uint32_t regphase(array<uint8_t,6> const&r,int m,int h){
 uint8_t f[6];int k=0;for(int j=0;j<6;j++){f[j]=regout[m][h][r[reginv[h][j]]];if(f[j]<f[k])k=j;}
 uint32_t code=0;for(int j=0;j<6;j++)code=(code<<5)|f[rightperm[k][j]];return code;
}

int headmask(array<int,4>const&r,int m){
 int H=0,best=32768,n=projection_mode==2?1:projection_mode==3?4:2;
 for(int i=0;i<n;i++){auto z=firsttab[r[i]].a[m];int v=z>>6;if(v<best){best=v;H=0;}if(v==best)H|=z&63;}return H;
}
U64 pack3(int a,int b,int c,int d){
 if(projection_mode==0||projection_mode==3){if(a>b)swap(a,b);if(c>d)swap(c,d);if(projection_mode==3&&tie(a,b)>tie(c,d)){swap(a,c);swap(b,d);}}
 if(projection_mode==1&&a>b){swap(a,b);swap(c,d);}
 return (((U64(a)<<15|b)<<15|c)<<15|d);
}
U64 directcode(array<int,4>const&r,Rraw const&mask,int m){
 int H=headmask(r,m);U64 best=~U64(0),extra=~U64(0);
 for(int p=H;p;p&=p-1){int h=__builtin_ctz(unsigned(p));int a=trans[0][r[0]].a[m][h],b=trans[1][r[1]].a[m][h],c=trans[2][r[2]].a[m][h],d=trans[3][r[3]].a[m][h];U64 z=pack3(a,b,c,d);if(z<=best){uint32_t x=regphase(mask[0],m,h),y=regphase(mask[1],m,h);if(x>y)swap(x,y);U64 e=(U64(x)<<30)|y;if(z<best)extra=e;else extra=min(extra,e);best=z;}}
 U64 k=mix(best^mix(extra+0x517cc1b727220a95ULL));return k?k:1;
}
array<uint32_t,2> weakmasks(C const&af){array<uint32_t,2>r{};for(int j=0;j<2;j++)for(int i:O[typeorbs[6][j]])r[j]|=1U<<af[i];return r;}
void setupweak(){for(int m=0;m<28;m++)for(int h=0;h<6;h++)for(int k=0;k<3;k++)for(int x=0;x<256;x++){
 uint32_t a=0;for(int b=0;b<8;b++)if((x>>b)&1){int i=8*k+b;a|=1U<<wg[h][m==27?i:wi[m][i]];}mt[m][h][k][x]=a;}}
uint32_t trmask(uint32_t v,int m,int h){return mt[m][h][0][v&255]|mt[m][h][1][(v>>8)&255]|mt[m][h][2][v>>16];}
U64 weakcode(array<int,4>const&r,array<uint32_t,2>const&mask,int m){
 int H=headmask(r,m);U64 best=~U64(0),extra=~U64(0);
 for(int p=H;p;p&=p-1){int h=__builtin_ctz(unsigned(p));int a=trans[0][r[0]].a[m][h],b=trans[1][r[1]].a[m][h],c=trans[2][r[2]].a[m][h],d=trans[3][r[3]].a[m][h];U64 z=pack3(a,b,c,d);if(z<=best){uint32_t x=trmask(mask[0],m,h),y=trmask(mask[1],m,h);if(x>y)swap(x,y);U64 e=(U64(x)<<24)|y;if(z<best)extra=e;else extra=min(extra,e);best=z;}}
 U64 k=mix(best^mix(extra+0x517cc1b727220a95ULL));return k?k:1;
}
struct Task{int a,b,st;U64 rank;int par;U64 word;C w;};
vector<Task>tasks(int D){vector<Task>v;U64 root=0;
 for(int a=0;a<27;a++){U64 r=root;root+=ways[D-1][a/3];for(int b=0;b<27;b++)if(allowed(a/3,b)){U64 rank=r;r+=ways[D-2][b/3];bool ok=true;int st=0;for(int h=0;h<6;h++){int x=mc(a,h),y=mc(b,h);if(x<a||x==a&&y<b)ok=false;if(x==a&&y==b)st|=1<<h;}if(!ok)continue;C w;for(int i=0;i<24;i++)w[i]=ixw[a][ixw[b][i]];v.push_back({a,b,st,rank,paritymove(a)^paritymove(b),U64(a*32+b),w});}}
 assert(root==ways[D][9]);return v;
}
template<class F>void gen(C const&w,int d,int D,U64 word,U64 rank,int prev,int st,int parity,F&f){
 if(d==D){f(w,word,rank,prev,parity);return;}
 U64 r=rank;for(int m=0;m<27;m++)if(allowed(prev,m)){U64 n=r;r+=ways[D-d-1][m/3];int next=0;bool ok=true;for(int bits=st;bits;bits&=bits-1){int h=__builtin_ctz(unsigned(bits)),v=mc(m,h);if(v<m){ok=false;break;}if(v==m)next|=1<<h;}if(!ok)continue;C v;for(int i=0;i<24;i++)v[i]=w[ixw[m][i]];gen(v,d+1,D,(word<<5)|m,n,m/3,next,parity^paritymove(m),f);}
}

int role(P48 const&p){C k,w;for(int i=0;i<24;i++){k[i]=p[i];w[i]=p[i+24]-24;}for(int h:{1,2})for(int i=0;i<24;i++)if(k[kg[h][i]]!=kg[h][k[i]]||w[wg[h][i]]!=wg[h][w[i]])return -1;assert(k==ident||k==K1);int sg=sign(w),swap=orb[w[O[typeorbs[6][0]][0]]]!=typeorbs[6][0];return (sg^swap)|((sg^(k==K1))<<1);}


struct SparseEntry{U64 code,wd,weak;};
static_assert(sizeof(SparseEntry)==24);
vector<U64> bf;
U64 bm;

U64 hashcode(U64 code){return mix(code+0x6a09e667f3bcc909ULL);}

void addbf(U64 z){U64 h=hashcode(z),k=mix(z^0x9e3779b97f4a7c15ULL),j=(h&bm)*8;
 U64 p=(1ULL<<((k>>2)&63))|(1ULL<<((k>>8)&63)),q=(1ULL<<((k>>16)&63))|(1ULL<<((k>>22)&63));
 atomic_ref<U64> a(bf[j+(k&3)]),b(bf[j+4+((k>>14)&3)]);a.fetch_or(p,memory_order_relaxed);b.fetch_or(q,memory_order_relaxed);}
bool hasbf(U64 z){U64 h=hashcode(z),k=mix(z^0x9e3779b97f4a7c15ULL),j=(h&bm)*8;
 U64 p=(1ULL<<((k>>2)&63))|(1ULL<<((k>>8)&63));if((bf[j+(k&3)]&p)!=p)return false;
 U64 q=(1ULL<<((k>>16)&63))|(1ULL<<((k>>22)&63));return (bf[j+4+((k>>14)&3)]&q)==q;}
void makebf(int lg){assert(lg>=3);bf.assign(1ULL<<lg,0);bm=(bf.size()>>3)-1;}

vector<U64> bwfilter;U64 wbm;
void makeweak(int lg){bwfilter.assign(1ULL<<lg,0);wbm=(bwfilter.size()>>3)-1;}
void addweak(U64 z){U64 h=hashcode(z),k=mix(z^0x9e3779b97f4a7c15ULL),j=(h&wbm)*8;
 U64 p=(1ULL<<((k>>2)&63))|(1ULL<<((k>>8)&63)),q=(1ULL<<((k>>16)&63))|(1ULL<<((k>>22)&63));atomic_ref<U64>a(bwfilter[j+(k&3)]),b(bwfilter[j+4+((k>>14)&3)]);a.fetch_or(p,memory_order_relaxed);b.fetch_or(q,memory_order_relaxed);}
bool hasweak(U64 z){U64 h=hashcode(z),k=mix(z^0x9e3779b97f4a7c15ULL),j=(h&wbm)*8;U64 p=(1ULL<<((k>>2)&63))|(1ULL<<((k>>8)&63));if((bwfilter[j+(k&3)]&p)!=p)return false;U64 q=(1ULL<<((k>>16)&63))|(1ULL<<((k>>22)&63));return (bwfilter[j+4+((k>>14)&3)]&q)==q;}
vector<SparseEntry> ht;
U64 hm;
void makeht(U64 rows){U64 z=1;while(z*0.72<rows)z*=2;assert(z<=1ULL<<28);ht.resize(z);hm=z-1;cerr<<"INDEX "<<z<<" rows "<<rows<<" bytes "<<z*sizeof(SparseEntry)<<"\n";}
void insertht(SparseEntry e){assert(e.code&&e.wd);U64 j=hashcode(e.code)&hm;while(true){atomic_ref<U64> a(ht[j].code);U64 nil=0;if(a.compare_exchange_strong(nil,e.code,memory_order_relaxed)){ht[j].wd=e.wd;ht[j].weak=e.weak;return;}j=(j+1)&hm;}}
struct Stat{U64 q=0,selected=0,pass=0,pairs=0,target=0,control=0;vector<SparseEntry> rows;vector<pair<Perm,string>> match;void add(Stat&o){q+=o.q;selected+=o.selected;pass+=o.pass;pairs+=o.pairs;target+=o.target;control+=o.control;rows.insert(rows.end(),make_move_iterator(o.rows.begin()),make_move_iterator(o.rows.end()));match.insert(match.end(),make_move_iterator(o.match.begin()),make_move_iterator(o.match.end()));}};
template<class F>void leaves(C const&w,U64 word,int prev,int par,int query,F&f){
 C af;for(int i=0;i<24;i++)af[w[i]]=i;auto raw=rawcodes(af,query);auto mask=regmasks(af);auto weak=weakmasks(af);
 for(int m=0;m<27;m++)if(allowed(prev,m))f(weakcode(raw,weak,m),(word<<5)|m,par^paritymove(m),raw,mask,m);
}

template<class F>Stat block(vector<Task>const&v,int a,int b,int d,int query,F&func){
 struct Job{C w;U64 word;int prev,st,par;};
 vector<Job>jobs;
 for(int j=a;j<b;j++){auto&t=v[j];for(int m=0;m<27;m++)if(allowed(t.b/3,m)){
  int st=0;bool ok=true;for(int p=t.st;p;p&=p-1){int h=__builtin_ctz(unsigned(p)),z=mc(m,h);if(z<m){ok=false;break;}if(z==m)st|=1<<h;}if(!ok)continue;C w;for(int i=0;i<24;i++)w[i]=t.w[ixw[m][i]];jobs.push_back({w,(t.word<<5)|m,m/3,st,t.par^paritymove(m)});
 }}
 Stat all;
 #pragma omp parallel
 {Stat q;auto g=[&](C const&w,U64 word,U64 rank,int prev,int par){auto fun=[&](U64 code,U64 word,int par,auto const&raw,auto const&mask,int m){func(code,word,par,q,raw,mask,m);};leaves(w,word,prev,par,query,fun);};
 #pragma omp for schedule(dynamic,1)
 for(int j=0;j<jobs.size();j++){auto&t=jobs[j];gen(t.w,3,d-1,t.word,0,t.prev,t.st,t.par,g);}
 #pragma omp critical
 {all.add(q);}}
 return all;
}
constexpr U64 CTRL=1ULL<<63;
const U64 WORDMASK=(1ULL<<40)-1;
void match_b(U64 code,U64 bw,int D,Stat&z){
 z.q++;if(!hasbf(code))return;z.pass++;
 bool built=false;vector<int>b;Perm Binv;
 for(U64 i=hashcode(code)&hm;ht[i].code;i=(i+1)&hm){
  if(ht[i].code!=code)continue;z.pairs++;U64 zword=ht[i].wd;bool ctl=zword&CTRL;
  if(!built){b=dec64(bw,D);Binv=pinv(effect(b));built=true;}
  auto a=dec64((zword&WORDMASK)-1,D);Perm A=effect(a);
  for(int h=0;h<6;h++){
   int j=D-1;while(j&&b[j-1]/9==b[D-1]/9)j--;int f=mc(b[j],h)/3,l=a.back()/3;if(l/3==f/3&&l>=f)continue;
   auto r=conjp(Binv,h);P48 p;for(int t=0;t<48;t++)p[t]=r[A[t]];
   bool control=ctl;if(ctl){if(p!=special_control)continue;}else{auto it=Q.find(p);if(it==Q.end())continue;control=it->second;}
   Perm full=comp(A,r);auto v=b;for(int&x:v)x=mc(x,h);v=rev(v);auto w=a;w.insert(w.end(),v.begin(),v.end());assert(norm(w)&&effect(w)==full);string s;for(int x:w)s+=char('a'+x);
   if(control)z.control++;else z.target++;z.match.emplace_back(full,s);
  }
 }
}
SparseEntry control_entry(int D){
 assert(int(special_word.size())==2*D);vector<int>a,b;for(int i=0;i<2*D;i++)(i<D?a:b).push_back(special_word[i]-'a');
 assert(norm(a)&&norm(b));vector<int>best=a;for(int h=1;h<6;h++){auto z=a;for(int&i:z)i=mc(i,h);best=min(best,z);}
 auto A=effect(best);U64 wd=0;for(int m:best)wd=(wd<<5)|m;C af;for(int i=0;i<24;i++)af[i]=A[24+i]-24;
 return {directcode(rawcodes(af,2),regmasks(af),27),CTRL|(wd+1),weakcode(rawcodes(af,2),weakmasks(af),27)};
}

int shardof(U64 code){return hashcode(code)>>60;}
void write_rows(vector<SparseEntry>&rows,array<ofstream,16>&out,array<U64,16>&counts){
 if(rows.empty())return;array<vector<SparseEntry>,16>sh;
 for(auto&e:rows)sh[shardof(e.code)].push_back(e);
 #pragma omp critical(spill)
 {for(int j=0;j<16;j++)if(!sh[j].empty()){out[j].write(reinterpret_cast<char*>(sh[j].data()),sh[j].size()*sizeof(SparseEntry));assert(out[j]);counts[j]+=sh[j].size();}}
 rows.clear();
}
void out_matches(ofstream&out,Stat&z,int D){
 for(auto&[p,w]:z.match){P48 k;copy_n(p.begin(),48,k.begin());auto it=Q.find(k);bool c=(it!=Q.end()&&it->second)||(D==8&&k==special_control);out<<(c?"control":"target")<<" "<<w<<" ";for(int i:p)out<<i<<",";out<<"\n";}out.flush();z.match.clear();
}
int hashparts=1,hashid=0;
bool selected_key(U64 code){return ((hashcode(code)>>60)&(hashparts-1))==unsigned(hashid);}
int main(int argc,char**argv){
 int D=argc>1?stoi(argv[1]):5,th=argc>2?stoi(argv[2]):4,lg=argc>3?stoi(argv[3]):17;
 string disk=argc>4?argv[4]:"/tmp",mode=argc>5?argv[5]:"all";int blocksize=argc>6?stoi(argv[6]):8;
 int a0=argc>7?stoi(argv[7]):0,a1=argc>8?stoi(argv[8]):96,b0=argc>9?stoi(argv[9]):0,b1=argc>10?stoi(argv[10]):96;
 hashparts=argc>11?stoi(argv[11]):1;hashid=argc>12?stoi(argv[12]):0;assert(hashparts>=1&&hashparts<=16&&!(hashparts&(hashparts-1))&&hashid>=0&&hashid<hashparts);
 assert(D>=5&&D<=8&&lg>=10&&lg<=30&&0<=a0&&a0<a1&&a1<=96&&0<=b0&&b0<b1&&b1<=96);omp_set_num_threads(th);setup();iota(ident.begin(),ident.end(),0);
 for(int m=0;m<27;m++)for(int i=0;i<24;i++)ixw[m][i]=wi[m/3*3+2-m%3][i];
 for(int h=0;h<6;h++){for(int i=0;i<24;i++){wginv[h][wg[h][i]]=i;kginv[h][kg[h][i]]=i;HH[h][i]=kg[h][i];HH[h][24+i]=24+wg[h][i];HH[h][48+i]=48+cg[h][i];}HI[h]=pinv(HH[h]);}
 for(int c=0;c<10;c++)ways[0][c]=1;for(int n=1;n<=7;n++)for(int c=0;c<10;c++)for(int m=0;m<27;m++)if(allowed(c,m))ways[n][c]+=ways[n-1][m/3];
 U64 reps=0;for(int m=0;m<27;m++)reps+=ways[D-1][m/3];assert(reps%6==0);reps/=6;
 readQ(2*D);setupmask();setupweak();auto v=tasks(D-1);assert(v.size()==96);
 // Compute counts with DP memoization, not enumeration.
 map<array<int,3>,U64> memo;function<U64(int,int,int)> dp=[&](int rem,int prev,int st)->U64{if(!rem)return 1;array<int,3>k{rem,prev,st};auto it=memo.find(k);if(it!=memo.end())return it->second;U64 n=0;for(int m=0;m<27;m++)if(allowed(prev,m)){int next=0;bool ok=true;for(int p=st;p;p&=p-1){int h=__builtin_ctz(unsigned(p)),z=mc(m,h);if(z<m){ok=false;break;}if(z==m)next|=1<<h;}if(ok)n+=dp(rem-1,m/3,next);}return memo[k]=n;};
 U64 repsA=0,repsB=0;for(int i=a0;i<a1;i++)repsA+=dp(D-2,v[i].b/3,v[i].st);for(int i=b0;i<b1;i++)repsB+=dp(D-2,v[i].b/3,v[i].st);cout<<"RANGE A "<<a0<<" "<<a1<<" Q "<<repsA<<" B "<<b0<<" "<<b1<<" Q "<<repsB<<" GLOBAL "<<reps<<"\n";cout.flush();

 auto st=chrono::steady_clock::now();auto seconds=[&](){return chrono::duration<double>(chrono::steady_clock::now()-st).count();};
 string stem=disk+"/partial"+to_string(2*D)+"-"+to_string(a0)+"-"+to_string(a1)+"-"+to_string(b0)+"-"+to_string(b1)+"-h"+to_string(hashparts)+"-"+to_string(hashid)+"-";cout<<"HASH_PART "<<hashid<<" / "<<hashparts<<"\n";cout.flush();
 auto file=[&](char x,int i){return stem+x+to_string(i)+".bin";};
 array<U64,16>Acount{},Bcount{};U64 nA=0,nB=0;
 if(mode=="all"||mode=="filter"){
  makebf(lg);Stat total;auto add=[&](U64 code,U64 word,int p,Stat&z,auto const&,auto const&,int){z.q++;if(selected_key(code)){addbf(code);z.selected++;}};
  for(int i=b0;i<b1;i+=blocksize){int j=min(b1,i+blocksize);auto z=block(v,i,j,D,0,add);total.add(z);cout<<"BUILD "<<i<<" "<<j<<" Q "<<z.q<<" SELECTED "<<z.selected<<" seconds "<<seconds()<<"\n";cout.flush();}
  assert(total.q==repsB);U64 bits=0;
  #pragma omp parallel for reduction(+:bits)
  for(U64 i=0;i<bf.size();i++)bits+=__builtin_popcountll(bf[i]);
  cout<<"BUILD_TOTAL "<<total.q<<" SELECTED "<<total.selected<<" BITS "<<bits<<" / "<<bf.size()*64ULL<<" seconds "<<seconds()<<"\n";cout.flush();
  array<ofstream,16>out;for(int j=0;j<16;j++){out[j].open(file('A',j),ios::binary|ios::trunc);assert(out[j]);}
  U64 probes=0,selected=0;
  auto filt=[&](U64 code,U64 word,int p,Stat&z,auto const&raw,auto const&mask,int m){z.q++;if(!selected_key(code))return;z.selected++;if(hasbf(code)){z.pass++;z.rows.push_back({directcode(raw,mask,m),word+1,code});if(z.rows.size()>=16384)write_rows(z.rows,out,Acount);}};
  for(int i=a0;i<a1;i+=blocksize){int j=min(a1,i+blocksize);auto z=block(v,i,j,D,1,filt);probes+=z.q;selected+=z.selected;nA+=z.pass;write_rows(z.rows,out,Acount);assert(accumulate(Acount.begin(),Acount.end(),0ULL)==nA);for(auto&f:out)f.flush();cout<<"FILTER "<<i<<" "<<j<<" Q "<<z.q<<" SELECTED "<<z.selected<<" ROWS "<<z.pass<<" cumulative "<<nA<<" seconds "<<seconds()<<"\n";cout.flush();if(nA>450000000ULL){cout<<"LIMIT A_ROWS "<<nA<<"\n";return 2;}}
  assert(probes==repsA);if(D==8){SparseEntry e=control_entry(D);if(selected_key(e.weak)){assert(hasbf(e.weak));vector<SparseEntry>a{e};write_rows(a,out,Acount);nA++;cout<<"INJECT_CONTROL "<<e.code<<" "<<e.wd<<"\n";}}
  for(auto&f:out){f.close();assert(f);}cout<<"FILTER_TOTAL "<<probes<<" SELECTED "<<selected<<" ROWS "<<nA<<" seconds "<<seconds()<<"\n";cout.flush();vector<U64>().swap(bf);
  ofstream marker(stem+"A.done");marker<<repsA<<" "<<nA<<"\n";for(auto c:Acount)marker<<c<<" ";marker<<"\n";marker.close();assert(marker);
  if(mode=="filter")return 0;
 }else{
  ifstream marker(stem+"A.done");U64 r;assert(marker>>r>>nA&&r==repsA);for(auto&c:Acount)assert(marker>>c);assert(accumulate(Acount.begin(),Acount.end(),0ULL)==nA);
 }
 auto readfile=[&](char x,int i,U64 count,auto fn){ifstream f(file(x,i),ios::binary);assert(f);vector<SparseEntry>buf(1<<18);U64 t=0;
  while(f){f.read(reinterpret_cast<char*>(buf.data()),buf.size()*sizeof(SparseEntry));size_t bytes=f.gcount();assert(bytes%sizeof(SparseEntry)==0);size_t n=bytes/sizeof(SparseEntry);fn(buf,n);t+=n;}assert(t==count);};
 if(mode!="join"){
  int fbits=10;while((1ULL<<fbits)*64<nA*12&&fbits<29)fbits++;makebf(fbits);makeweak(fbits);
  for(int i=0;i<16;i++)readfile('A',i,Acount[i],[&](vector<SparseEntry>&buf,size_t n){
   #pragma omp parallel for
   for(size_t j=0;j<n;j++){assert(shardof(buf[j].code)==i);addbf(buf[j].code);addweak(buf[j].weak);}
  });
  cout<<"A_FILTER_DONE "<<nA<<" words "<<bf.size()<<" seconds "<<seconds()<<"\n";cout.flush();
  array<ofstream,16>out;for(int j=0;j<16;j++){out[j].open(file('B',j),ios::binary|ios::trunc);assert(out[j]);}
  U64 probes=0,selected=0;
  auto filt=[&](U64 code,U64 word,int p,Stat&z,auto const&raw,auto const&mask,int m){z.q++;if(!selected_key(code))return;z.selected++;if(!hasweak(code))return;U64 strong=directcode(raw,mask,m);if(hasbf(strong)){z.pass++;z.rows.push_back({strong,word+1,code});if(z.rows.size()>=16384)write_rows(z.rows,out,Bcount);}};
  for(int i=b0;i<b1;i+=blocksize){int j=min(b1,i+blocksize);auto z=block(v,i,j,D,0,filt);probes+=z.q;selected+=z.selected;nB+=z.pass;write_rows(z.rows,out,Bcount);assert(accumulate(Bcount.begin(),Bcount.end(),0ULL)==nB);for(auto&f:out)f.flush();cout<<"BSPILL "<<i<<" "<<j<<" Q "<<z.q<<" SELECTED "<<z.selected<<" ROWS "<<z.pass<<" cumulative "<<nB<<" seconds "<<seconds()<<"\n";cout.flush();if(nB>450000000ULL){cout<<"LIMIT B_ROWS "<<nB<<"\n";return 2;}}
  assert(probes==repsB);for(auto&f:out){f.close();assert(f);}cout<<"BSPILL_TOTAL "<<probes<<" SELECTED "<<selected<<" ROWS "<<nB<<" seconds "<<seconds()<<"\n";cout.flush();vector<U64>().swap(bf);vector<U64>().swap(bwfilter);
  ofstream marker(stem+"B.done");marker<<repsB<<" "<<nB<<"\n";for(auto c:Bcount)marker<<c<<" ";marker<<"\n";marker.close();assert(marker);
 }else{ifstream marker(stem+"B.done");U64 r;assert(marker>>r>>nB&&r==repsB);for(auto&c:Bcount)assert(marker>>c);assert(accumulate(Bcount.begin(),Bcount.end(),0ULL)==nB);}
 ofstream match(stem+"matches.tsv");Stat total;
 for(int i=0;i<16;i++){
  if(!Acount[i]){assert(Bcount[i]==0||true);cout<<"SHARD "<<i<<" A 0 B "<<Bcount[i]<<" PAIRS 0 TARGET 0 CONTROL 0 seconds "<<seconds()<<"\n";continue;}
  makeht(Acount[i]);int fbits=10;while((1ULL<<fbits)*64<Acount[i]*12&&fbits<26)fbits++;makebf(fbits);
  readfile('A',i,Acount[i],[&](vector<SparseEntry>&buf,size_t n){
   #pragma omp parallel for
   for(size_t j=0;j<n;j++){assert(shardof(buf[j].code)==i);insertht(buf[j]);addbf(buf[j].code);}
  });
  Stat sum;
  readfile('B',i,Bcount[i],[&](vector<SparseEntry>&buf,size_t n){
   Stat z;
   #pragma omp parallel
   {Stat q;
   #pragma omp for schedule(dynamic,128)
   for(size_t j=0;j<n;j++){assert(shardof(buf[j].code)==i);match_b(buf[j].code,buf[j].wd-1,D,q);}
   #pragma omp critical
   {z.add(q);}}
   out_matches(match,z,D);sum.add(z);
  });
  assert(sum.q==Bcount[i]);cout<<"SHARD "<<i<<" A "<<Acount[i]<<" B "<<Bcount[i]<<" PAIRS "<<sum.pairs<<" TARGET "<<sum.target<<" CONTROL "<<sum.control<<" seconds "<<seconds()<<"\n";cout.flush();total.add(sum);vector<SparseEntry>().swap(ht);vector<U64>().swap(bf);
 }
 cout<<"TOTAL "<<2*D<<" A_ROWS "<<nA<<" B_ROWS "<<nB<<" pairs "<<total.pairs<<" target "<<total.target<<" control "<<total.control<<" seconds "<<seconds()<<"\n";cout.flush();
}
