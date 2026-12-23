// Certify positivity with a downward-rounded Schur complement.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
int main(){
    int n;cin>>n;assert(n==779);
    vector<vector<int64_t>> a(n,vector<int64_t>(n));
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){
        cin>>a[i][j];assert(cin);
    }
    int64_t low=INT64_MAX;
    for(int k=0;k<n;k++){
        int64_t p=a[k][k];low=min(low,p);
        if(p<=0){cout<<"inconclusive at "<<k<<" pivot "<<p<<"\n";return 1;}
        for(int i=k+1;i<n;i++){
            for(int j=i;j<n;j++){
                __int128 v=__int128(a[i][j])-__int128(a[k][i])*a[k][j]/p;
                if(i==j)v-=n-1-k;
                assert(v>=INT64_MIN&&v<=INT64_MAX);
                a[i][j]=v;
            }
        }
    }
    cout<<"positive "<<n<<" min_scaled_pivot "<<low<<"\n";
}
