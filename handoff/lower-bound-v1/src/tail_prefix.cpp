// Center partition and the ordered triple at the first block end >= cut.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using U=uint64_t;
using A=array<int,3>;
int permut[27][2][24],lut[27][3][256],base[3];
int pull(int x,int m){
    auto &v=lut[m];
    return v[0][x&255]|v[1][(x>>8)&255]|v[2][x>>16];
}
void init(){
    for(int k=0;k<2;k++){
        vector<A> pts;
        for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3})
            if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)==k+1)pts.push_back({x,y,z});
        assert(pts.size()==24);
        for(int i=0;i<24;i++)for(int m=0;m<27;m++){
            A p=pts[i];
            int a=m/9,b=(a+1)%3,c=(a+2)%3;
            if(p[a]>=3-2*(m/3%3))for(int t=0;t<=m%3;t++){
                int tmp=p[b];p[b]=p[c];p[c]=-tmp;
            }
            int j=find(pts.begin(),pts.end(),p)-pts.begin();assert(j<24);
            permut[m][k][i]=j;
            if(k==0){
                if(m==0)for(int t=0;t<3;t++)if(abs(pts[i][t])==3)base[t]|=1<<i;
                lut[m][i/8][1<<(i%8)]=1<<j;
            }
        }
    }
    for(auto &m:lut)for(auto &v:m)for(int i=1;i<256;i++)
        if(i&(i-1))v[i]=v[i&(i-1)]|v[i&-i];
}
struct State{
    int x,y;
    A w;
    State turn(int m)const{
        auto &f=permut[m][1];
        return {pull(x,m),pull(y,m),{f[w[0]],f[w[1]],f[w[2]]}};
    }
    U key()const{
        int z=0xffffff^x^y;
        U c=(U(min({x,y,z}))<<24)|max({x,y,z});
        int i=min_element(w.begin(),w.end())-w.begin();
        int a=w[i],b=w[(i+1)%3],d=w[(i+2)%3];
        int code=(((a*24+b)*24+d)*3+i);
        return (c<<16)|code;
    }
};
#ifndef PREFIX_LIBRARY
vector<U> keys;
void walk(State s,int last,int steps,int end){
    if(steps==0){
        if(end==0){if(last/9==2)keys.push_back(s.key());return;}
        for(int m=18;m<27;m++){
            if(last/9==2&&m/3<=last/3)continue;
            if(m/3>9-end)continue;
            walk(s.turn(m),m,0,end-1);
        }
        return;
    }
    for(int m=0;m<27;m++){
        if(last>=0&&last/9==m/9&&last/3>=m/3)continue;
        if(steps==1&&(m<18||m/3>8-end))continue;
        walk(s.turn(m),m,steps-1,end);
    }
}
int main(int argc,char**argv){
    init();
    int cut=argc>1?stoi(argv[1]):6;
    assert(cut>=1&&cut<=6);
    for(int end=0;end<=2;end++){
        keys.clear();
        keys.reserve(cut==6?100000000:100000);
        walk({base[0],base[1],{0,2,8}},-1,cut,end);
        cerr<<"length "<<cut+end<<" words "<<keys.size()<<endl;
        sort(keys.begin(),keys.end());
        map<pair<int,int>,int> hist;
        for(size_t i=0,j;i<keys.size();i=j){
            int cap=0;
            j=i;
            while(j<keys.size()&&(keys[j]>>16)==(keys[i]>>16)){
                A counts{};
                int code=(keys[j]&65535)/3;
                do{counts[(keys[j]&65535)%3]++;++j;}
                while(j<keys.size()&&(keys[j]>>16)==(keys[i]>>16)&&(keys[j]&65535)/3==code);
                sort(counts.begin(),counts.end());
                cap=max(cap,counts[1]+counts[2]);
            }
            hist[{int(j-i),cap}]++;
        }
        for(auto &[p,v]:hist)cout<<cut+end<<" "<<p.first<<" "<<p.second<<" "<<v<<"\n";
        cout.flush();
    }
}
#endif
