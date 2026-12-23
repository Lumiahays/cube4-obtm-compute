// Evaluate a soluble denominator for the fixed joint score.
#define SCORE_NO_MAIN
#include "score_hits.cpp"
#include "block_rank.hpp"
constexpr int level=-925000;
constexpr U unit=1u<<24,budget=unit*B*B;
int csum(const A24& c,int f[24][24]){
    int s=0;
    for(int i=0;i<24;i++){
        for(int j=0;j<i;j++)s+=CC[cp[c[i]][c[j]]][wp[i][j]];
        for(int j=0;j<24;j++)for(int u=0;u<24;u++)f[j][u]+=CW[24*c[i]+u][24*i+j];
    }
    return s;
}
int wsum(const A24 &w){
    int s=0;
    for(int i=0;i<24;i++){
        s+=W[w[i]][i];
        for(int j=0;j<i;j++)s+=WW[wp[w[i]][w[j]]][wp[i][j]];
    }
    return s;
}
int cross(const A24& w,const int f[24][24]){
    int s=0;
    for(int i=0;i<24;i++)s+=f[i][w[i]];
    return s;
}
struct Block{
    U total=0,before=0,here=0;
    Block(U kc,U kw,int index,bool check=false){
        A24 w[B];int t[B];
        for(int j=0;j<B;j++){
            I r=member(kw,j,wc,B);
            w[j]=unrank_w(r);t[j]=wsum(w[j]);
            if(check)assert(rank_w(w[j])==r&&key_of(r,wc,B)==kw);
        }
        for(int i=0;i<B;i++){
            U r=member(kc,i,nc/B,0);
            auto c=unrank_c(r);
            if(check)assert(rank_c(c)==r&&key_of(r,nc/B,0)==kc);
            int f[24][24]={};
            int v=csum(c,f);
            for(int j=0;j<B;j++){
                int s=v+t[j]+cross(w[j],f);
                if(check)assert(s==score(w[j],c));
                U weight=max(0,level-s);
                if(i*B+j==index){before=total;here=weight;}
                total+=weight;
            }
        }
    }
    U value(int index)const{
        if(!total)return index==0?budget:0;
        return I(budget)*(before+here)/total-I(budget)*before/total;
    }
};
void test(){
    for(U k=0;k<8;k++){
        U c=k==0?0:k==1?nc/B-1:offset(180+k)%(nc/B);
        U w=k==0?0:k==1?wc-1:offset(390+k)%wc;
        Block b(c,w,k,true);
        cout<<"test "<<c<<" "<<w<<" "<<b.total<<"\n";
    }
}
int main(int argc,char **argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    init();prepare();setup();assert(cin);
    if(argc==1){test();return 0;}
    assert(argc==3);
    Perm start=id;
    int k=48;
    for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3})
        if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)==1)
            start[k++]=48+(abs(x)==3?(x>0):abs(y)==3?2+(y>0):4+(z>0));
    assert(k==72);
    ifstream input(argv[1]),witness(argv[2]);assert(input&&witness);
    string line;getline(witness,line);
    int tr,d,j,seed,len,f,b,L,R,count;
    while(input>>tr>>d>>j>>seed>>len>>f>>b>>L>>R>>count){
        assert(tr==1&&line=="group "+to_string(d)+" "+to_string(j)+" "+to_string(count));
        vector<bool> removed(count);
        while(getline(witness,line)&&!line.starts_with("group "))removed.at(stoi(line))=true;
        for(int h=0;h<count;h++){
            string w;input>>w;assert(input);
            if(d!=35||removed[h])continue;
            Perm p=start;
            for(char ch:w)p=turn(p,ch-'a');
            for(int i=0;i<24;i++){wings[i]=p[24+i]-24;centres[i]=p[48+i]-48;}
            U c=rank_c(centres);I v=rank_w(wings);
            assert(unrank_c(c)==centres&&unrank_w(v)==wings);
            int mat[24][24]={};
            int cc=csum(centres,mat),ww=wsum(wings),cw=cross(wings,mat);
            int s=cc+ww+cw;
            int index=c%B*B+v%B;
            U weight=0,den=0;
            auto bin=[](int x){return x/10000-(x%10000<0);};
            int band=bin(cc-level)+bin(ww)+bin(cw);
            assert((band<0||s>=level)&&(band>-3||s<level));
            if(band<0||!index){
                Block g(key_of(c,nc/B,0),key_of(v,wc,B),index);
                assert(g.here==U(max(0,level-s)));
                weight=g.value(index);den=g.total;
            }
            cout<<j<<" "<<cc<<" "<<ww<<" "<<cw<<" "<<weight<<" "<<den<<" "<<index<<"\n";
        }
    }
}
