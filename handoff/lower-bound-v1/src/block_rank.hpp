// A fixed partition of J into equally sized classes, without sampling.
#include <bit>
#include <cstdint>
using U=uint64_t;
using I=__uint128_t;
constexpr U nc=98784000;
constexpr I nw=I(5109094217170944000ULL)*10; // 21!
constexpr int B=64;
static_assert(nc%B==0&&nw%B==0&&nw/B<UINT64_MAX/2);
constexpr U wc=nw/B;
int pos[48][3][8],order8[70],ix8[256],avail[21];
array<array<int,3>,6> axes;
void setup(){
    array<int,3> a{0,1,2};
    for(auto &r:axes){r=a;next_permutation(a.begin(),a.end());}
    int z=0;
    for(int i=0;i<256;i++)if(popcount(unsigned(i))==4){
        ix8[i]=z;order8[z++]=i;
    }
    assert(z==70);z=0;
    for(int i=0;i<24;i++)if(i!=0&&i!=2&&i!=8)avail[z++]=i;
    assert(z==21);
    for(int h=0;h<48;h++){
        int count[3]={};
        for(int i=0;i<24;i++){
            int j=orbit[h][i];
            assert(0<=j&&j<3&&count[j]<8);
            pos[h][j][count[j]++]=i;
        }
        for(int k=0;k<h;k++)assert(orbit[k]!=orbit[h]);
    }
    I t=1;for(int i=2;i<=21;i++)t*=i;
    assert(t==nw);
}
U rank_c(const A24 &c){
    array<int,3> masks{};
    for(int i=0;i<24;i++)masks[c[i]/2]|=1<<i;
    sort(masks.begin(),masks.end());
    int h=0;while(h<48&&orbit[h]!=[&]{
        A24 a{};
        for(int i=0;i<24;i++)a[i]=(masks[0]>>i&1)?0:(masks[1]>>i&1)?1:2;
        return a;
    }())h++;
    assert(h<48);
    array<int,3> ax;
    for(int k=0;k<3;k++)ax[k]=c[pos[h][k][0]]/2;
    int j=find(axes.begin(),axes.end(),ax)-axes.begin();assert(j<6);
    U r=h*6+j;
    for(int k=0;k<3;k++){
        int mask=0;
        for(int i=0;i<8;i++)mask|=(c[pos[h][k][i]]&1)<<i;
        assert(popcount(unsigned(mask))==4);
        r=70*r+ix8[mask];
    }
    return r;
}
A24 unrank_c(U r){
    assert(r<nc);int m[3];
    for(int k=2;k>=0;k--){m[k]=order8[r%70];r/=70;}
    A24 c{};
    for(int k=0;k<3;k++)for(int i=0;i<8;i++)
        c[pos[r/6][k][i]]=2*axes[r%6][k]+(m[k]>>i&1);
    return c;
}
I rank_w(const A24 &w){
    assert(w[2]==0&&w[8]==2&&w[0]==8);
    unsigned mask=0;for(int i:avail)mask|=1u<<i;
    I r=0;
    for(int i:avail){
        auto bit=1u<<w[i];assert(bit&mask);
        r=r*popcount(mask)+popcount(mask&(bit-1));
        mask^=bit;
    }
    return r;
}
A24 unrank_w(I r){
    assert(r<nw);int d[21];
    for(int i=20;i>=0;i--){d[i]=r%(21-i);r/=21-i;}
    A24 w{};w[2]=0;w[8]=2;w[0]=8;
    unsigned mask=0;for(int i:avail)mask|=1u<<i;
    for(int i=0;i<21;i++){
        unsigned y=mask;for(int j=0;j<d[i];j++)y&=y-1;
        w[avail[i]]=countr_zero(y);mask^=y&-y;
    }
    return w;
}
// SplitMix64 finalizer, used only for deterministic offsets. Unsigned wrap is intentional.
U offset(U i){
    U z=(i+1)*0x9e3779b97f4a7c15ULL;
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}
U key_of(I r,U m,U salt){return (U(r/B)+m-offset(salt+r%B)%m)%m;}
I member(U key,U j,U m,U salt){return I((key+offset(salt+j)%m)%m)*B+j;}
