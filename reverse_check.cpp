// Alternate matching verification. Enumerate all 11-subsets, assign larger mates
// to openings in descending order. Need TWO hits, before the final pair is flipped.
#include <bits/stdc++.h>
using namespace std;
using L=uint64_t;using I=uint32_t;
constexpr I F=0xffffff;constexpr L ALL=(1ull<<35)-1;
L hit[1<<24];int cnt;L sum,vis[11],roots,probes;
I mask[1024], pivot, lefts[11];L weight[11];
I high(I x){return 1u<<(31-__builtin_clz(x));}
void prove(int n,I free,L none,L need) {
    if(!need){sum+=weight[n];vis[n]+=weight[n];return;}
    if(n==10){cerr<<"two-hit check incomplete"<<endl;exit(2);}
    I x=lefts[n],options=free&~(x-1);
    while(options){
        I y=high(options);options-=y;
        L z=none,u=need;
        I d=(pivot|x|y);int step=1<<n;
        for(int i=0;i<step&&u;i++){
            I h=mask[i]^d;mask[step+i]=h;probes++;
            L good=hit[h];
            u=(u&~good)|z;
            z&=~good;
        }
        prove(n+1,free^y,z,u);
    }
}
int main(int argc,char**argv){
    assert(argc==2);ifstream in(argv[1],ios::binary);
    // Reindex by a fixed non-geometric order. The check handles BOTH parities.
    I t[3][256]{};
    for(int k=0;k<3;k++)for(I h=1;h<256;h++)
       t[k][h]=t[k][h&(h-1)]|(1u<<((5*(8*k+__builtin_ctz(h))+11)%24));
    vector<L> raw(1<<23);in.read((char*)raw.data(),8*raw.size());assert(in&&in.peek()==EOF);
    for(I h=0;h<1u<<23;h++){
        I u=t[0][h&255]|t[1][(h>>8)&255]|t[2][h>>16];
        assert((raw[h]&~ALL)==0);hit[u]=hit[F^u]=raw[h];
    }
    for(I j=1;j<24;j++){
      pivot=1|(1u<<j);
      // Gosper iteration over the 11 smaller endpoints.
      for(I r=2047;r<(1<<22);){
         I l=(r&((1u<<(j-1))-1))<<1; l|=(r>> (j-1))<<(j+1);
         I right=F^pivot^l,rem=l;
         L w=1;
         for(int i=0;i<11;i++){
            I b=lefts[i]=high(rem);rem-=b;
            int c=__builtin_popcount(right&~(b-1))-i;
            if(c<=0){w=0;break;}
            w*=c;
         }
         if(w){
            roots+=2;weight[0]=w;
            for(int i=0;i<10;i++)weight[i+1]=weight[i]/(__builtin_popcount(right&~(lefts[i]-1))-i);
            assert(weight[10]==1);
            for(I op:{1u,1u<<j}){mask[0]=l|op;prove(0,right,ALL^hit[mask[0]],ALL);}
         }
         I v=r&-r,b=r+v;r=(((b^r)>>2)/v)|b;
      }
      if(j%5==0||j==1||j==23)cout<<j<<" weighted "<<sum<<" probes "<<probes<<endl;
    }
    assert(sum==632468286450ull&&roots==2704156);
    cout<<"at least two distinct unoriented cuts, all 35, both labels, roots "<<roots<<endl;
    for(int k=0;k<=10;k++)cout<<k<<" completed "<<vis[k]<<endl;
}
