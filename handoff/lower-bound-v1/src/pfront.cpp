// A positive, partial expansion of the joint centre / wing distribution.
// Keep only prefixes ending along z. Rotate their copies to x and y as needed.
#define PREFIX_LIBRARY
#include "tail_prefix.cpp"
#include <fstream>
#include <limits>
#include <string>
using I=__uint128_t;
struct Entry {U key,n;};
using List=vector<Entry>;
constexpr int nb=4096;
List buckets[nb],fronts[4];
int cyc[2][2][24],bits[2][3][256];
int part=0,parts=1;
int codes[2][41472];
int wk[64][41472];
int lm[64][3][256];
int lengthOf[64];
U rotateMask(int z,int p){return bits[p][0][z&255]|bits[p][1][z>>8&255]|bits[p][2][z>>16];}
A decode(int code){
    int i=code%3;code/=3;
    A w{};w[(i+2)%3]=code%24;w[(i+1)%3]=code/24%24;w[i]=code/576;
    return w;
}
int encode(A w){return State{0,0,w}.key()&65535;}
void prepare(){
    init();
    for(int k=0;k<2;k++){
        vector<A> pts;
        for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3})
            if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)==k+1)pts.push_back({x,y,z});
        for(int i=0;i<24;i++)for(int p=0;p<2;p++){
            auto v=pts[i];for(int j=0;j<=p;j++)v={v[2],v[0],v[1]};
            int h=find(pts.begin(),pts.end(),v)-pts.begin();assert(h<24);
            cyc[k][p][i]=h;
            if(!k)bits[p][i/8][1<<(i%8)]=1<<h;
        }
    }
    for(auto &r:bits)for(auto &a:r)for(int i=1;i<256;i++)
        if(i&(i-1))a[i]=a[i&(i-1)]|a[i&-i];
    for(int u=0;u<41472;u++){
        A a=decode(u);
        if(a[0]==a[1]||a[1]==a[2]||a[2]==a[0]||encode(a)!=u)continue;
        for(int p=0;p<2;p++){
            // Move source labels as well as destination slots.
            A b{};
            for(int i=0;i<3;i++){
                A src{0,2,8};int s=cyc[1][p][src[i]];
                int j=find(src.begin(),src.end(),s)-src.begin();assert(j<3);
                b[j]=cyc[1][p][a[i]];
            }
            codes[p][u]=encode(b);
        }
        for(int t=1;t<64;t++){
            A b=a;
            for(int i=0;i<3;i++)if(int e=t>>(2*i)&3)
                for(int &x:b)x=permut[17+3*i+e][1][x];
            wk[t][u]=encode(b);
        }
    }
    for(int t=1;t<64;t++){
        for(int i=0;i<3;i++)lengthOf[t]+=bool(t>>(2*i)&3);
        for(int j=0;j<3;j++)for(int b=0;b<256;b++){
            int x=b<<(8*j);
            for(int i=0;i<3;i++)if(int e=t>>(2*i)&3)x=pull(x,17+3*i+e);
            lm[t][j][b]=x;
        }
    }
}
int moved(int v,int t){return lm[t][0][v&255]|lm[t][1][v>>8&255]|lm[t][2][v>>16];}
void extend(const List &v,int len,bool root){
    vector<int> turns;
    for(int t=1;t<64;t++)if(lengthOf[t]==len)turns.push_back(t);
    for(size_t i=0,j;i<v.size();i=j){
        j=i+1;
        U c=v[i].key>>16;
        while(j<v.size()&&(v[j].key>>16)==c)j++;
        for(int p=0;p<(root?1:2);p++){
            int x=c>>24,y=c&0xffffff;
            if(!root){x=rotateMask(x,p);y=rotateMask(y,p);}
            for(int t:turns){
                int a=moved(x,t),b=moved(y,t),g=0xffffff^a^b;
                U tag=((U(min({a,b,g}))<<24)|max({a,b,g}))<<16;
                U bucket=((tag>>16)*0x9e3779b97f4a7c15ULL)>>52;
                if(int(bucket&(parts-1))!=part)continue;
                List &out=buckets[bucket];
                for(size_t h=i;h<j;h++){
                    int w=v[h].key&65535;
                    if(!root)w=codes[p][w];
                    out.push_back({tag|U(wk[t][w]),v[h].n});
                }
            }
        }
    }
}
U cap(const List &v){
    U maximum=0;
    for(size_t i=0;i<v.size();){
        U m=(v[i].key&65535)/3;U a=0,b=0;
        do{U x=v[i++].n;if(x>a){b=a;a=x;}else if(x>b)b=x;}while(i<v.size()&&(v[i].key&65535)/3==m);
        maximum=max(maximum,a+b);
    }
    return maximum;
}
string decimal(I v){return v<10?string(1,'0'+int(v)):decimal(v/10)+char('0'+v%10);}
int main(int argc,char**argv){
    prepare();
    assert(argc>=3);
    int cut=stoi(argv[1]),last=argc-2;
    assert(last>=cut+2&&last<=16);
    fronts[0].push_back({State{base[0],base[1],{0,2,8}}.key(),1});
    for(int d=1;d<=last;d++){
        U threshold=stoull(argv[1+d]);
        U size=0;
        for(int j=1;j<=min(d,3);j++)size+=fronts[(d-j)%4].size()*(j==1?18:54);
        parts=1;while(size>12000000ULL*parts)parts*=2;
        assert(parts<=nb);
        List &next=fronts[d%4];next.clear();
        List row,low;
        ofstream out("build/pfront-"+to_string(d)+".bin",ios::binary);
        U cells=0;
        I raw=0,held=0,cost=0;U entries=0;
        for(part=0;part<parts;part++){
        for(int j=1;j<=min(d,3);j++)extend(fronts[(d-j)%4],j,d==j);
        for(auto &v:buckets){
            entries+=v.size();
            sort(v.begin(),v.end(),[](Entry a,Entry b){return a.key<b.key;});
            for(size_t i=0;i<v.size();){
                U tag=v[i].key>>16;row.clear();U mass=0;
                do{
                    U key=v[i].key,n=0;
                    do{assert(v[i].n<=UINT64_MAX-n);n+=v[i++].n;}while(i<v.size()&&v[i].key==key);
                    row.push_back({key,n});assert(n<=UINT64_MAX-mass);mass+=n;
                }while(i<v.size()&&(v[i].key>>16)==tag);
                raw+=mass;
                if(d<cut){next.insert(next.end(),row.begin(),row.end());held+=mass;continue;}
                low.clear();U charge=0;
                // Stop every small entry. Their largest cyclic pair sum
                // is also the available budget for trimming the large ones.
                for(auto e:row)if(d>=last-2||e.n<=threshold)low.push_back(e);
                U m=cap(low);
                low.clear();
                for(size_t h=0,k;h<row.size();h=k){
                    int group=(row[h].key&65535)/3,large=0;
                    U small=0;
                    for(k=h;k<row.size()&&int((row[k].key&65535)/3)==group;k++){
                        if(d<last-2&&row[k].n>threshold)large++;
                        else small=max(small,row[k].n);
                    }
                    U room=m-small;
                    if(large>1)room=min(room,m/2);
                    for(size_t z=h;z<k;z++){
                        auto e=row[z];
                        U q=(d>=last-2||e.n<=threshold)?e.n:min(room,e.n);
                        if(q){low.push_back({e.key,q});charge+=q;}
                        if(e.n>q)next.push_back({e.key,e.n-q});
                    }
                }
                assert(cap(low)==m);
                held+=mass-charge;
                if(charge){
                    U triple[3]={tag,charge,m};
                    out.write((const char*)triple,sizeof(triple));
                    cells++;cost+=m;
                }
            }
            List().swap(v);
        }
        }
        cerr<<d<<" entries "<<entries<<" kept "<<next.size()<<" raw "<<decimal(raw)<<" held "<<decimal(held)<<" cap "<<decimal(cost)<<"\n";
        cout<<"depth "<<d<<" "<<decimal(raw)<<" "<<decimal(held)<<" "<<decimal(cost)<<" "<<next.size()<<"\n";
        assert(out&&U(out.tellp())==24*cells);
        cout.flush();
    }
}
