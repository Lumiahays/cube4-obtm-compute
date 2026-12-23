// Rank endpoints by the lower-order marginals of the unrestricted walk.
#define RELATIONS_LIBRARY
#include "relations.cpp"
#include <random>
#include <string>
using A24=array<int,24>;
int W[24][24],CC[21][276],WW[276][276],CW[144][576];
int wp[24][24],cp[6][6];
array<A24,48> orbit;
A24 wings,centres;
template<int N,int M>
void read(int (&a)[N][M],string name){
    string s;int n,m;
    cin>>s>>n>>m;assert(s==name&&n==N&&m==M);
    for(auto &row:a)for(auto &x:row)cin>>x;
}
void prepare(){
    read(W,"W");read(CC,"CC");read(WW,"WW");read(CW,"CW");
    int z=0;
    for(int i=0;i<24;i++)for(int j=i+1;j<24;j++)wp[i][j]=wp[j][i]=z++;
    z=0;
    for(int i=0;i<6;i++)for(int j=i;j<6;j++)cp[i][j]=cp[j][i]=z++;
    for(auto &row:orbit){
        for(int a=0;a<3;a++){
            int v;cin>>v;assert(cin&&__builtin_popcount(v)==8);
            for(int j=0;j<24;j++)if(v>>j&1)row[j]=a;
        }
    }
}
#ifndef SCORE_LIBRARY
int score(const A24 &w,const A24 &c){
    int64_t s=0;
    for(int i=0;i<24;i++){
        s+=W[w[i]][i];
        for(int j=i+1;j<24;j++){
            int k=wp[i][j];
            s+=CC[cp[c[i]][c[j]]][k]+WW[wp[w[i]][w[j]]][k];
        }
        for(int j=0;j<24;j++)s+=CW[24*c[i]+w[j]][24*i+j];
    }
    assert(abs(s)<(1LL<<31));return int(s);
}
mt19937_64 rng;
int draw(int n){
    uint64_t v;
    do v=rng();while(v<(-uint64_t(n))%n);
    return v%n;
}
template<size_t N> void mix(array<int,N>& a){
    for(int i=N;i>1;i--)swap(a[i-1],a[draw(i)]);
}
int random_score(){
    // w and c are pullbacks. The fixed wings go 0->2->8->0.
    A24 w{},c{};
    array<int,21> other;
    int z=0;
    for(int i=0;i<24;i++)if(i!=0&&i!=2&&i!=8)other[z++]=i;
    mix(other);
    w[2]=0;w[8]=2;w[0]=8;
    for(int i=0;i<24;i++)if(i!=0&&i!=2&&i!=8)w[i]=other[--z];
    auto &row=orbit[draw(48)];
    array<int,3> axes{0,1,2};
    mix(axes);
    array<int,8> colour[3];
    for(auto &a:colour){a={0,0,0,0,1,1,1,1};mix(a);}
    int cnt[3]={};
    for(int i=0;i<24;i++){
        int a=axes[row[i]];
        c[i]=2*a+colour[a][cnt[a]++];
    }
    return score(w,c);
}
#ifndef SCORE_NO_MAIN
int main(int argc,char **argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    init();prepare();
    rng.seed(414928);
    vector<int> train(200000);
    for(auto &s:train)s=random_score();
    sort(train.begin(),train.end());
    array<int,4> cut{train[1999],train[9999],train[19999],train[99999]};
    cout<<"cuts";for(auto x:cut)cout<<" "<<x;cout<<endl;
    bool fresh=argc==2&&string(argv[1])=="fresh";
    bool audit=argc==2&&string(argv[1])=="audit";
    assert(argc==1||fresh||audit);
    assert(cut[0]==-997483);
    rng.seed(fresh?216433807:8042231);
    int size=audit?0:(fresh?5000000:2000000);
    int hits[4]={};
    for(int i=0;i<size;i++){
        int s=random_score();
        for(int j=0;j<4;j++)hits[j]+=s<=cut[j];
    }
    cout<<"reference "<<size;for(auto x:hits)cout<<" "<<x;cout<<endl;
    if(fresh)return 0;
    Perm start=id;
    int k=48;
    for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3})
        if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)==1)
            start[k++]=48+(abs(x)==3?(x>0):abs(y)==3?2+(y>0):4+(z>0));
    assert(k==72);
    ifstream input(audit?"build/validation.txt":"build/replayed.txt");
    ifstream witness(audit?"build/validation-witnesses.txt":"build/hit-witnesses.txt");
    assert(input&&witness);
    string tag,line;getline(witness,line);
    int tr,d,j,seed,len,f,b,L,R,count;
    while(input>>tr>>d>>j>>seed>>len>>f>>b>>L>>R>>count){
        assert(line=="group "+to_string(d)+" "+to_string(j)+" "+to_string(count));
        vector<bool> removed(count);
        while(getline(witness,line)&&!line.starts_with("group "))removed.at(stoi(line))=true;
        int raw[4]={},good[4]={};
        for(int h=0;h<count;h++){
            string w;input>>w;Perm p=start;
            for(char ch:w)p=turn(p,ch-'a');
            for(int i=0;i<24;i++){wings[i]=p[24+i]-24;centres[i]=p[48+i]-48;}
            assert(wings[2]==0&&wings[8]==2&&wings[0]==8);
            int s=score(wings,centres);
            for(int a=0;a<4;a++)if(s<=cut[a]){
                raw[a]++;good[a]+=!removed[h];
            }
        }
        cout<<d<<" "<<j;
        for(int a=0;a<4;a++)cout<<" "<<raw[a]<<" "<<good[a];
        cout<<"\n";
    }
}
#endif
#endif
