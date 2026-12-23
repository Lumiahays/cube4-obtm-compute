// Prefix-dependent rules are active up to and including the first width-2
// letter as a possible start. Ordinary rules remain active throughout.
#define TRACKER_LIBRARY
#include "protected.cpp"
#include <map>
struct Node{
    Row edge{};
    int age=0,fail=0,match=0;
};
vector<Node> trie(1);
int tick(int age,int a){return age?age+1:int(a/3%3==1);}
void prepare(){
    ifstream in("build/face-rules.txt");assert(in);
    string w,r;
    while(in>>w>>r){
        int i=0;
        for(char c:w){
            int a=c-'a';
            if(!trie[i].edge[a]){
                int age=tick(trie[i].age,a);
                trie[i].edge[a]=trie.size();
                trie.emplace_back();trie.back().age=age;
            }
            i=trie[i].edge[a];
        }
        trie[i].match=w.size();
    }
    queue<int> q;
    for(int v:trie[0].edge)if(v)q.push(v);
    while(!q.empty()){
        int i=q.front();q.pop();
        auto& s=trie[i];
        auto& t=trie[s.fail];
        s.match=max(s.match,t.match);
        for(int a=0;a<27;a++){
            int v=s.edge[a];
            if(v){trie[v].fail=t.edge[a];q.push(v);}
            else s.edge[a]=t.edge[a];
        }
    }
}
int combine(){
    map<pair<int,int>,int> index;
    vector<pair<int,int>> order;
    const int base=go.size();
    auto add=[&](int u,int i){
        auto [it,yes]=index.emplace(make_pair(u,i),base+order.size());
        if(yes)order.emplace_back(u,i);
        return it->second;
    };
    add(0,0);
    for(size_t k=0;k<order.size();k++){
        auto [u,i]=order[k];
        Row out=go[u];
        for(int a=0;a<27;a++){
            if(out[a]<0)continue;
            int v=trie[i].edge[a];
            int age=tick(trie[i].age,a);
            if(trie[v].match && trie[v].match>=age)out[a]=-1;
            else if(trie[v].age==age)out[a]=add(out[a],v);
            // If the longest prefix has lost the first width-2 letter,
            // no shorter prefix can still include it. Keep the old DFA.
        }
        go.push_back(out);
    }
    cerr<<"ordinary "<<base<<" extra "<<order.size()<<endl;
    return base;
}
int main(){
    build(true);prepare();
    int start=combine();
    vector<UInt> f(go.size(),1),next(go.size());
    for(int d=0;d<=35;d++){
        cout<<d<<" "<<f[0]<<" "<<f[start]<<endl;
        if(d==35)break;
        for(size_t i=0;i<go.size();i++){
            UInt total;
            for(int j:go[i])if(j>=0)total+=f[j];
            next[i]=total;
        }
        next.swap(f);
    }
}
