// Critical pairs with union length exactly eight. No breadth-first search.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
struct Rule {string left,right;};
vector<Rule> rules;
vector<array<int,27>> trie(1);
void add(string l,string r){
    int id=rules.size(),u=0;
    assert(r.size()<l.size()||(r.size()==l.size()&&r<l));
    rules.push_back({l,r});
    for(unsigned j=0;j<l.size();j++){
        int a=l[j]-'a';
        if(j+1==l.size()){
            assert(trie[u][a]==0);
            trie[u][a]=-id-1;
        }else{
            if(!trie[u][a]){
                trie[u][a]=trie.size();trie.emplace_back();
            }
            u=trie[u][a];assert(u>0);
        }
    }
}
void reduce_word(string &w){
    for(int i=0;i<int(w.size());i++){
        int u=0;
        for(int j=i;j<int(w.size());j++){
            u=trie[u][w[j]-'a'];
            if(!u)break;
            if(u<0){
                w.replace(i,j-i+1,rules[-1-u].right);
                i=-1;break;
            }
        }
    }
}
uint32_t pack(const string& w,int i,int k){
    uint32_t x=1;
    for(int j=i;j<i+k;j++)x=x*32+w[j]-'a';
    return x;
}
int main(){
    trie.reserve(710000);
    for(int i=0;i<27;i++)for(int j=0;j<27;j++){
        if(i/9!=j/9||i/3<j/3)continue;
        string l{char('a'+i),char('a'+j)},r;
        if(i/3>j/3)r={l[1],l[0]};
        else{
            int t=(i%3+j%3+2)%4;
            if(t)r+=char('a'+i/3*3+t-1);
        }
        add(l,r);
    }
    for(string path:{"data/six.txt","data/seven.txt"}){
        ifstream input(path);assert(input);string s;
        while(getline(input,s)){
            auto p=s.find(' ');add(s.substr(0,p),s.substr(p+1));
        }
    }
    vector<Rule> derived;
    uint64_t total=0;
    for(int n=2;n<=7;n++){
        // Index right-hand occurrences by the part overlapping a left
        // occurrence of length n. Each starting word has eight letters.
        unordered_map<uint32_t,vector<int>> groups;
        for(int i=0;i<int(rules.size());i++){
            int k=int(rules[i].left.size())+n-8;
            if(k>0)groups[pack(rules[i].left,0,k)].push_back(i);
        }
        for(auto &l:rules)if(int(l.left.size())==n){
            for(int k=1;k<n;k++){
                auto it=groups.find(pack(l.left,n-k,k));
                if(it==groups.end())continue;
                for(int j:it->second){
                    total++;
                    auto &r=rules[j];
                    string a=l.right+r.left.substr(k),b=l.left.substr(0,n-k)+r.right;
                    if(a==b)continue;
                    reduce_word(a);reduce_word(b);
                    if(a==b)continue;
                    if(a.size()<b.size()||(a.size()==b.size()&&a<b))swap(a,b);
                    assert(a.size()==8);
                    derived.push_back({a,b});
                }
            }
        }
        cerr<<"length "<<n<<" total "<<total<<" disagreements "<<derived.size()<<endl;
    }
    sort(derived.begin(),derived.end(),[](const Rule& a,const Rule& b){
        if(a.left!=b.left)return a.left<b.left;
        return a.right.size()==b.right.size()?a.right<b.right:a.right.size()<b.right.size();
    });
    string last;
    for(auto &v:derived)if(v.left!=last){
        cout<<v.left<<" "<<v.right<<"\n";last=v.left;
    }
}
