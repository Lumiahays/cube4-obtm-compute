// One witness per eliminated sample, prioritised by the first applicable rule family.
#define RELATIONS_LIBRARY
#include "relations.cpp"
#include <sstream>
#include <unordered_map>
using U=uint64_t;
U encode(const string &s){
    U code=1;
    for(char c:s){assert('a'<=c&&c<='a'+26);code=code*32+c-'a';}
    return code;
}
string unpack(U x){
    string s;
    while(x>1){s+=char('a'+(x&31));x>>=5;}
    assert(x==1);
    reverse(s.begin(),s.end());return s;
}
// A 41-bit left-hand code with open addressing. Store the full key.
struct Table{
    static constexpr int n=1<<23;
    vector<U> left=vector<U>(n),right=vector<U>(n);
    size_t find(U code)const{
        size_t i=(code*0x9e3779b97f4a7c15ULL)>>(64-23);
        while(left[i]&&left[i]!=code)i=(i+1)&(n-1);
        return i;
    }
    void load(string path,int expected){
        ifstream f(path);assert(f);
        string line;int count=0;
        while(getline(f,line)){
            auto i=line.find(' ');assert(i!=string::npos);
            U a=encode(line.substr(0,i)),b=encode(line.substr(i+1));
            auto pos=find(a);
            assert(a>b&&!left[pos]);
            left[pos]=a;right[pos]=b;++count;
        }
        assert(count==expected);
    }
} rules;
unordered_map<uint32_t,uint32_t> face;
unordered_map<uint32_t,vector<uint32_t>> other;
void load(){
    rules.load("data/six.txt",103154);
    rules.load("data/seven.txt",773791);
    rules.load("build/eight.txt",3895688);
    ifstream f("build/face-rules.txt");string a,b;
    while(f>>a>>b)face.emplace(encode(a),encode(b));
    assert(face.size()==33738);
    ifstream g("build/colour-groups.txt");assert(g);
    string line;
    while(getline(g,line)){
        istringstream in(line);
        vector<uint32_t> v;
        uint32_t u;
        while(in>>u){
            if(!v.empty()){
                assert(u>v.back());
                other.emplace(u,v);
            }
            v.push_back(u);
        }
    }
    assert(!other.empty());
}
Perm solved;
struct Witness{
    int family=7,i=0,len=0; U rhs=1;
    void record(int stage,int start,int length,U r){
        if(stage<family)*this={stage,start,length,r};
    }
};
Perm apply_word(Perm p,uint32_t code){
    if(code==1)return p;
    return turn(apply_word(p,code>>5),code&31);
}
Witness scan(const string &s){
    int n=s.size();Witness win;
    for(int i=0;i<n;i++){
        U code=1;
        for(int j=i;j<n&&j<i+8;j++){
            code=code*32+s[j]-'a';
            int k=j-i+1;
            if(k<3)continue;
            int family=max(1,k-5);
            if(family>=win.family)continue;
            auto pos=rules.find(code);
            if(rules.left[pos])win.record(family,i,k,rules.right[pos]);
        }
    }
    if(win.family<=3)return win;
    Perm state=solved;
    bool fresh=true;
    for(int i=0;i<n;i++){
        uint32_t code=1;
        for(int j=i;j<n&&j<i+6;j++){
            code=code*32+s[j]-'a';
            if(j-i+1<2)continue;
            auto f=face.find(code);
            if(f!=face.end()&&apply_word(state,code)==apply_word(state,f->second))
                win.record(fresh?4:5,i,j-i+1,f->second);
            if(win.family<=6)continue;
            auto g=other.find(code);
            if(g==other.end())continue;
            auto goal=apply_word(state,code);
            for(auto r:g->second)if(goal==apply_word(state,r)){
                win.record(6,i,j-i+1,r);break;
            }
        }
        state=turn(state,s[i]-'a');
        if((s[i]-'a')/3%3==1)fresh=false;
    }
    return win;
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    init();load();
    solved=id;
    int k=48;
    for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3}){
        if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)==1)
            solved[k++]=48+(abs(x)==3?(x>0):abs(y)==3?2+(y>0):4+(z>0));
    }
    assert(k==72);
    int triple,d,j,seed,cut,i,b,L,R,hits;
    while(cin>>triple>>d>>j>>seed>>cut>>i>>b>>L>>R>>hits){
        assert(triple==1&&cut==18);
        cout<<"group "<<d<<" "<<j<<" "<<hits<<"\n";
        for(int h=0;h<hits;h++){
            string s;cin>>s;assert(cin&&s.size()>=18&&int(s.size())<=d);
            Witness w=scan(s);
            if(w.family<7)
                cout<<h<<" "<<w.family<<" "<<w.i<<" "<<w.len<<" "<<unpack(w.rhs)<<"\n";
        }
    }
}
