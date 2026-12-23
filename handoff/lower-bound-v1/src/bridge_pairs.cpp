// Integer lower approximations for a centre-pair moment given the wing cycle.
// Process one row of 276 pairs per ordered wing triple.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
constexpr int P=276;
using Row=array<uint64_t,P>;
int main(){
    int n,source,goal;
    cin>>n>>source>>goal;
    assert(n==12144);
    array<array<int,P>,27> p;
    for(auto &r:p)for(auto &x:r)cin>>x;
    vector<vector<int>> w(27,vector<int>(n));
    for(auto &r:w)for(auto &x:r)cin>>x;
    Row initial;
    for(auto &x:initial)cin>>x;
    assert(cin);
    vector<Row> prev[9],total(n),next[3];
    for(auto &v:prev)v.resize(n);
    for(auto &v:next)v.resize(n);
    Row answer{};
    for(int d=1;d<=35;d++){
        // total must contain all old axes before overwriting any one axis.
        for(int i=0;i<n;i++){
            Row &s=total[i];
            for(int j=0;j<P;j++){
                s[j]=0;
                for(int b=0;b<9;b++)s[j]+=prev[b][i][j];
            }
        }
        if(d==1)total[source]=initial;
        for(int ax=0;ax<9;ax+=3){
            // Scatter allowed samples using all three forward turns.
            for(auto &v:next)for(auto &row:v)row.fill(0);
            for(int i=0;i<n;i++){
                Row ok=total[i];
                for(int r=2;r>=0;r--){
                    int b=ax+r;
                    if(d>1)for(int j=0;j<P;j++)ok[j]-=prev[b][i][j];
                    for(int m=3*b;m<3*b+3;m++){
                        Row &out=next[r][w[m][i]];
                        for(int j=0;j<P;j++)out[p[m][j]]+=ok[j];
                    }
                }
            }
            for(int b=0;b<3;b++){
                if(d>11)for(auto &row:next[b])for(auto &x:row)x>>=4;
                prev[ax+b].swap(next[b]);
            }
        }
        for(int j=0;j<P;j++){
            if(d>11)answer[j]>>=4;
            for(int b=0;b<9;b++)answer[j]+=prev[b][goal][j];
        }
        if(d==34||d==35){
            cout<<d;
            for(auto x:answer)cout<<" "<<x;
            cout<<endl;
        }
    }
}
