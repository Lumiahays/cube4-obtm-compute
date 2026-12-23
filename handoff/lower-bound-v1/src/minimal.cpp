// Minimal forbidden factors when both cuts must be between complete axis blocks.
#define TRACKER_LIBRARY
#include "protected.cpp"
#include <algorithm>
using Word=array<int,12>;
vector<uint64_t> accepted[13];

bool good(const Word& w,int i,int end){
    int state=0;
    for(;i<end;i++){
        state=go[state][w[i]];
        if(state<0)return false;
    }
    return true;
}

void record(const Word& w,int n){
    int first=1,last=n-1;
    while(first<n && w[first]/9==w[0]/9)++first;
    while(last>0 && w[last-1]/9==w[n-1]/9)--last;
    assert(first<=last);
    if(!good(w,0,last) || !good(w,first,n))return;
    uint64_t code=0;
    for(int j=0;j<n;j++)code=(code<<5)|w[j];
    accepted[n].push_back(code);
}

void expand(const string& rule){
    int a=rule.front()-'a',b=rule.back()-'a';
    int left=a/3%3,right=2-b/3%3;
    assert(rule.size()+left+right<=12);
    for(size_t j=1;j<rule.size();j++){
        int x=rule[j-1]-'a',y=rule[j]-'a';
        assert(x/9!=y/9 || x/3<y/3);
    }
    for(int code=0;code<(1<<(2*(left+right)));code++){
        Word w;int n=0,c=code;
        for(int i=0;i<left;i++,c>>=2)if(c&3)w[n++]=9*(a/9)+3*i+(c&3)-1;
        for(char x:rule)w[n++]=x-'a';
        for(int j=1;j<=right;j++,c>>=2)if(c&3)w[n++]=3*(b/3+j)+(c&3)-1;
        record(w,n);
    }
}

int main(int argc,char** argv){
    bool eight=argc==2 && string(argv[1])=="8";
    build(eight);
    vector<string> paths{"data/six.txt","data/seven.txt"};
    if(eight)paths.push_back("build/eight.txt");
    for(string path:paths){
        ifstream file(path);assert(file);
        string line;
        while(getline(file,line))expand(line.substr(0,line.find(' ')));
    }
    for(int i=3;i<=(eight?12:11);i++){
        auto &v=accepted[i];
        sort(v.begin(),v.end());
        cout<<i<<" "<<(unique(v.begin(),v.end())-v.begin())<<" "<<v.size()<<endl;
    }
}
