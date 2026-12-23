// Sum the pair statistic over complete-syllable extensions of each rule.
// First aggregate all possible right ends. The left-end operator is
// applied once per class after summing the rule actions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
using Point=array<int,3>;
using Perm=array<int,24>;
vector<Point> pos;
int slot(Point p){
    int v=find(pos.begin(),pos.end(),p)-pos.begin();
    assert(v<24);return v;
}
int axis(Point p){return abs(p[0])==3?0:abs(p[1])==3?1:2;}
int score(int x,int y){
    auto p=pos[x],q=pos[y];
    if(axis(p)!=axis(q))return 0;
    int j=axis(p);
    return p[j]!=q[j] || p[(j+1)%3]==q[(j+1)%3] || p[(j+2)%3]==q[(j+2)%3];
}
Perm moveBy[27],normAxis[3];
vector<Perm> leftPad[9][3],rightPad[9][3];
int rightSum[9][24][24][3];
U pull[9][11][24][24],counts[9][11];
U output[13][24][24],number[13];
Perm unitPerm;
Perm compose(Perm a,const Perm& b){
    for(int &i:a)i=b[i];
    return a;
}
#ifdef DIRECTIONAL
U coefficient[24][24];
#endif
void init(){
#ifdef DIRECTIONAL
    for(int i=0;i<24;i++)for(int j=i+1;j<24;j++){
        cin>>coefficient[i][j];assert(cin && coefficient[i][j]<=19);
        coefficient[j][i]=coefficient[i][j];
    }
#endif
    for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3})
        if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)==1)pos.push_back({x,y,z});
    assert(pos.size()==24);
    for(int i=0;i<24;i++){
        unitPerm[i]=i;
        for(int a=0;a<3;a++){
            auto t=pos[i];swap(t[2],t[a]);normAxis[a][i]=slot(t);
            for(int w=0;w<3;w++){
                auto p=pos[i];
                for(int k=0;k<3;k++){
                    if(p[a]>=3-2*w){
                        int &b=p[(a+1)%3],&c=p[(a+2)%3];
                        swap(b,c);c=-c;
                    }
                    moveBy[9*a+3*w+k][i]=slot(p);
                }
            }
        }
    }
    for(int h=0;h<9;h++){
        int a=h/3,w=h%3;
        for(int v=0;v<64;v++){
            int n=0;bool left=true,right=true;
            auto p=unitPerm;
            for(int j=0;j<3;j++){
                int k=(v>>(2*j))&3;
                if(!k)continue;
                n++;left&=j<w;right&=j>w;
                p=compose(p,moveBy[9*a+3*j+k-1]);
            }
            if(left)leftPad[h][n].push_back(p);
            if(right)rightPad[h][n].push_back(p);
        }
        for(int x=0;x<24;x++)for(int y=0;y<24;y++)if(x!=y)
        for(int j=0;j<3;j++)for(auto &p:rightPad[h][j])
#ifdef DIRECTIONAL
            rightSum[h][x][y][j]+=coefficient[normAxis[a][p[x]]][normAxis[a][p[y]]];
#else
            rightSum[h][x][y][j]+=score(p[x],p[y]);
#endif
    }
}
#ifndef PAIR_LIBRARY
int main(){
    init();
    for(string path:{"data/six.txt","data/seven.txt","build/eight.txt"}){
        ifstream f(path);assert(f);
        string line;
        while(getline(f,line)){
            int n=line.find(' ');assert(n>=3&&n<=8);
            int a=(line[0]-'a')/3,b=(line[n-1]-'a')/3;
            auto t=unitPerm;
            for(int j=0;j<n;j++)t=compose(t,moveBy[line[j]-'a']);
            for(int j=0;j<3;j++)counts[a][n+j]+=rightPad[b][j].size();
            for(int x=0;x<24;x++)for(int y=x+1;y<24;y++){
                auto &r=rightSum[b][t[x]][t[y]];
                for(int j=0;j<3;j++)pull[a][n+j][x][y]+=r[j];
            }
        }
    }
    for(int a=0;a<9;a++)for(int n=3;n<=10;n++)
    for(int j=0;j<3;j++)for(auto &p:leftPad[a][j]){
        number[n+j]+=counts[a][n];
        for(int x=0;x<24;x++)for(int y=x+1;y<24;y++){
            int i=normAxis[a/3][x],k=normAxis[a/3][y];
            int v=p[x],w=p[y];
            output[n+j][min(i,k)][max(i,k)]+=pull[a][n][min(v,w)][max(v,w)];
        }
    }
    for(int i=3;i<=12;i++){
        U sum=0;
        cout<<i<<" "<<number[i];
        for(int x=0;x<24;x++)for(int y=x+1;y<24;y++){
            sum+=output[i][x][y];
            cout<<" "<<output[i][x][y];
        }
#ifdef DIRECTIONAL
        assert(sum==1648*number[i]);
#else
        assert(sum==72*number[i]);
#endif
        cout<<endl;
    }
}
#endif
