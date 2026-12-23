#define main prior_main
#include "s3_marked.cpp"
#undef main
#include <atomic>
#include <memory>
using P48=array<uint8_t,48>;
C K1={0,1,2,19,18,20,17,16,15,12,14,13,9,11,10,8,7,6,4,3,5,21,22,23};
array<C,27>ixw,ixk;
using Key=pair<U,int>;
U mix(U x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
Key keyof(C const&w,C const&k){
 const C*maps[6]{};int dest[6],n3=0,n6=0,chi=0;U128 z=0;
 for(int i=0;i<24;i++){int j=w[i],o=orb[j];if(!maps[o]){int b=O[o].size()==3?typeorbs[3][n3++]:typeorbs[6][n6++];maps[o]=&cm[j][b];dest[o]=b;if(O[o].size()==6)chi^=gorb[(*maps[o])[O[o][0]]]!=gorb[O[b][0]];}z=(z<<5)|(*maps[o])[j];}
 int sw=dest[typeorbs[6][0]]!=typeorbs[6][0],sg=chi;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)sg^=dest[typeorbs[3][i]]>dest[typeorbs[3][j]];
 int kc=0;for(int i=0;i<24;i++)if(k[i]!=K1[k[i]]){kc=K1[k[i]]<k[i];break;}
 U128 y=0;for(int i=0;i<24;i++)y=(y<<5)|(kc?K1[k[i]]:k[i]);
 U h=mix(U(z)^mix(U(z>>64))^mix(U(y))^mix(U(y>>64)+0x6a09e667f3bcc909ULL));if(!h)h=1;return {h,(sg^sw)|((sg^kc)<<1)};
}
vector<U>keys;vector<uint32_t>vals;U mask;
void insert(U h,uint32_t w,int tag){U i=h&mask;while(true){atomic_ref<U> a(keys[i]);U zero=0;if(a.compare_exchange_strong(zero,h,memory_order_relaxed)){vals[i]=(w<<2)|tag;return;}i=(i+1)&mask;}}
int sign(C const&p){int s=0;for(int i=0;i<24;i++)for(int j=i+1;j<24;j++)s^=p[i]>p[j];return s;}
int direct(vector<int>const&w){
 C p,k;iota(p.begin(),p.end(),0);iota(k.begin(),k.end(),0);
 for(int m:w)for(int i=0;i<24;i++){p[i]=wi[m][p[i]];k[i]=fw[m][k[i]];}
 for(int h=0;h<6;h++)for(int i=0;i<24;i++)if(p[wg[h][i]]!=wg[h][p[i]]||k[kg[h][i]]!=kg[h][k[i]])return -1;
 C I;iota(I.begin(),I.end(),0);assert(k==I||k==K1);int sg=sign(p),sw=orb[p[O[typeorbs[6][0]][0]]]!=typeorbs[6][0];return (sg^sw)|((sg^(k==K1))<<1);
}
bool norm(vector<int>const&w){for(int i=1;i<w.size();i++)if(w[i]/9==w[i-1]/9&&w[i]/3<=w[i-1]/3)return false;return true;}
struct Count{U queries=0,hashhits=0,skipped=0,bad=0,valid[4]{};string witness[4];vector<pair<int,string>>words;void add(Count const&q){words.insert(words.end(),q.words.begin(),q.words.end());queries+=q.queries;hashhits+=q.hashhits;skipped+=q.skipped;bad+=q.bad;for(int i=0;i<4;i++){valid[i]+=q.valid[i];if(witness[i].empty()||!q.witness[i].empty()&&q.witness[i]<witness[i])witness[i]=q.witness[i];}}};
void extend(C const&w,C const&k,int m,C&v,C&j){for(int i=0;i<24;i++){v[i]=w[ixw[m][i]];j[i]=k[ixk[m][i]];}}
void build(C const&w,C const&k,int d,int D,uint32_t word,int lc){if(d==D){auto[h,t]=keyof(w,k);insert(h,word,t);return;}for(int m=0;m<27;m++){int c=m/3;if(lc/3==c/3&&lc>=c)continue;C v,j;extend(w,k,m,v,j);build(v,j,d+1,D,(word<<5)|m,c);}}
void query(C const&w,C const&k,int d,int D,uint32_t word,int lc,int mid,Count&z,bool full){
 if(d==D){if(lc/3==mid/9&&lc>=mid/3)return;C v,j;extend(w,k,mid,v,j);auto[h,t]=keyof(v,j);z.queries++;
 for(U i=h&mask;keys[i];i=(i+1)&mask)if(keys[i]==h){z.hashhits++;uint32_t enc=vals[i];int tag=enc&3;if(!full&&tag==t){z.skipped++;continue;}
  auto a=dec(word,D),b=rev(dec(enc>>2,D));a.push_back(mid);a.insert(a.end(),b.begin(),b.end());if(!norm(a))continue;int r=direct(a);if(r<0){z.bad++;continue;}assert(r==(t^tag));z.valid[r]++;if(r){string s;for(int m:a)s+=char('a'+m);if(z.witness[r].empty()||s<z.witness[r])z.witness[r]=s;z.words.emplace_back(r,s);}}
 return;}
 for(int m=0;m<27;m++){int c=m/3;if(lc/3==c/3&&lc>=c)continue;C v,j;extend(w,k,m,v,j);query(v,j,d+1,D,(word<<5)|m,c,mid,z,full);}
}
