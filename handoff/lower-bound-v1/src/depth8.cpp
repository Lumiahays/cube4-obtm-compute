// Count eight-move avoidance by unrestricted transitions on the complete trie.
#define TRACKER_LIBRARY
#include "protected.cpp"
#include <algorithm>
int main(){
    build(true);
    cerr<<go.size()<<" states"<<endl;
    vector<UInt> old(go.size()),next(go.size());
    old[0]=1;
    for(int d=0;d<=35;d++){
        UInt sum;
        fill(next.begin(),next.end(),UInt{});
        for(size_t i=0;i<old.size();i++)if(old[i]!=0){
            sum+=old[i];
            if(d<35)for(int j:go[i])if(j>=0)next[j]+=old[i];
        }
        cout<<d<<" "<<sum<<endl;
        old.swap(next);
    }
}
