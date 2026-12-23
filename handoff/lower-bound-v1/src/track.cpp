// Construct only reachable pairs of an Aho--Corasick state and a centre tracker.
#define TRACKER_LIBRARY
#include "protected.cpp"
#include <algorithm>
int main(){
    build();
    int k; cin>>k; assert(k>0&&k<=1000);
    vector<Row> trans(k);
    for(auto &row:trans)for(int &v:row){
        cin>>v;assert(cin && -1<=v&&v<k);
    }
    vector<int> id(go.size()*k,-1);
    vector<int> keys{0};
    id[0]=0;
    vector<unsigned> off{0},arcs;
    for(size_t i=0;i<keys.size();i++){
        int u=keys[i]/k,c=keys[i]%k;
        for(int a=0;a<27;a++){
            int v=go[u][a],b=trans[c][a];
            if(v<0||b<0)continue;
            int key=v*k+b;
            if(id[key]<0){
                id[key]=keys.size();
                keys.push_back(key);
            }
            arcs.push_back(id[key]);
        }
        assert(arcs.size()<=UINT32_MAX);
        off.push_back(arcs.size());
    }
    cerr<<keys.size()<<" states, "<<arcs.size()<<" edges"<<endl;
    vector<int>().swap(id);
    vector<Row>().swap(go);
    size_t n=keys.size();
    vector<UInt> current(n),next(n),out(k);
    current[0]=1;
    for(int d=0;d<=35;d++){
        fill(next.begin(),next.end(),UInt{});
        fill(out.begin(),out.end(),UInt{});
        for(size_t i=0;i<n;i++)if(current[i]!=0){
            out[keys[i]%k]+=current[i];
            for(unsigned j=off[i];j<off[i+1];j++)next[arcs[j]]+=current[i];
        }
        cout<<d;
        for(auto x:out)cout<<" "<<x;
        cout<<endl;
        current.swap(next);
    }
}
