// Independent reverse DP with unbounded integers. Proper prefixes have
// non-negative indices, a terminal edge is -1, and a missing edge is -2.
#include <array>
#include <cassert>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <queue>
#include <string>
#include <vector>
using namespace std;
struct State{
    array<int,27> child;
    int fail=0;
    State(){child.fill(-2);}
};
vector<State> trie(1);
void insert_rule(const string &s){
    int i=0;
    for(char c:s){
        int a=c-'a';assert(i>=0 && a>=0 && a<27);
        if(trie[i].child[a]==-2){
            trie[i].child[a]=trie.size();
            trie.emplace_back();
        }
        i=trie[i].child[a];
    }
}
void forbid(const string &w){
    string p=w.substr(0,w.size()-1);
    int i=0;
    for(char c:p){i=trie[i].child[c-'a'];assert(i>0);}
    int &v=trie[i].child[w.back()-'a'];
    assert(v==-2);v=-1;
}
int step(int i,int a){
    while(trie[i].child[a]==-2){assert(i!=0);i=trie[i].fail;}
    return trie[i].child[a];
}
int main(){
    trie.reserve(4500000);
    for(int i=0;i<27;i++) insert_rule(string(1,char('a'+i)));
    for(int i=0;i<27;i++)for(int j=0;j<27;j++)
        if(i/9==j/9 && i/3>=j/3)forbid(string{char('a'+i),char('a'+j)});
    for(string path:{"data/six.txt","data/seven.txt","build/eight.txt"}){
        ifstream in(path);assert(in);
        string line;
        while(getline(in,line)){
            string w=line.substr(0,line.find(' '));
            insert_rule(w.substr(0,w.size()-1));
            forbid(w);
        }
    }
    const int n=trie.size();assert(n==4484696);
    vector<int> order,adjust,offset;
    order.reserve(n);
    for(int v:trie[0].child){assert(v>0);order.push_back(v);}
    for(int h=0;h<n-1;h++){
        int i=order.at(h);offset.push_back(adjust.size());
        for(int a=0;a<27;a++){
            int v=trie[i].child[a];if(v==-2)continue;
            int q=step(trie[i].fail,a);
            assert(q>0);
            adjust.push_back(-q);
            if(v>0){
                trie[v].fail=q;
                order.push_back(v);adjust.push_back(v);
            }
        }
    }
    offset.push_back(adjust.size());assert(order.size()==size_t(n-1));
    vector<mpz_class> f(n,1),g(n);
    cout<<"0 1"<<endl;
    for(int d=1;d<=35;d++){
        g[0]=0;
        for(int v:trie[0].child)g[0]+=f[v];
        for(int h=0;h<n-1;h++){
            int i=order[h];
            g[i]=g[trie[i].fail];
            for(int j=offset[h];j<offset[h+1];j++){
                int x=adjust[j];
                if(x<0)g[i]-=f[-x];else g[i]+=f[x];
            }
            assert(g[i]>=0);
        }
        f.swap(g);
        cout<<d<<" "<<f[0]<<endl;
    }
}
