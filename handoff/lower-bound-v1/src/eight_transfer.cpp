// Aggregate the effect of an offending word on the 202 nonempty tracker states.
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
int main(){
    int n=0;cin>>n;assert(n==202);
    vector<array<int,27>> trans(n);
    for(auto &row:trans)for(int &v:row){
        cin>>v;assert(cin&&v>=-1&&v<n);
    }
    vector<vector<int>> total(n,vector<int>(n));
    ifstream in("build/eight.txt");assert(in);
    string line;
    while(getline(in,line)){
        assert(line[8]==' ');
        for(int start=0;start<n;start++){
            int v=start;
            for(int i=0;i<8&&v>=0;i++)v=trans[v][line[i]-'a'];
            if(v>=0)total[start][v]++;
        }
    }
    for(auto &row:total){
        for(int j=0;j<n;j++)cout<<(j?" ":"")<<row[j];
        cout<<"\n";
    }
}
