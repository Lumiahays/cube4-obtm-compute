// Counts of pulled-back pairs on roots (through 8) and first losses
// (through 9). No walk through all words at the requested depths.
#define PAIR_LIBRARY
#include "padded.cpp"
using Code=uint64_t;
struct Row {
    U count=0, weights[24][24]={};
};
#if defined(ENDPOINTS) && !defined(ENDPOINT_LIMIT)
constexpr int rootLimit=9;
#else
constexpr int rootLimit=8;
#endif
Row positive[rootLimit+1],negative[10];
vector<Code> roots[rootLimit+1];
vector<pair<int,int>> chosen;
vector<Code> extensions[9][3][2];
constexpr unsigned capacity=1u<<(rootLimit==9?23:21);
vector<Code> forbidden(capacity);

Code mask(int n){return (Code(1)<<(5*n))-1;}
int ax(int letter){return (letter-1)/9;}
int at(Code x,int i){return int(x>>(5*i)&31);}
int head(Code x,int n){return ax(at(x,n-1));}
int tail(Code x){return ax(at(x,0));}
bool boundary(Code x,int n,int left){
    return ax(at(x,n-left))!=ax(at(x,n-left-1));
}
Code &lookup(Code x){
    unsigned h=(x*11400714819323198485ULL)>>(rootLimit==9?41:43);
    while(forbidden[h] && forbidden[h]!=x)h=(h+1)&(capacity-1);
    return forbidden[h];
}
bool clean(Code x,int n){
    for(int j=0;j<=n-3;j++){
        for(int i=3;i<=min(rootLimit-1,n-j);i++)if(lookup(x&mask(i)))return false;
        x>>=5;
    }
    return true;
}
int firstSize(Code x,int n){
    int i=1;while(i<n && !boundary(x,n,i))++i;
    return i;
}
int lastSize(Code x,int n){
    int i=1;while(i<n && !boundary(x,n,n-i))++i;
    return i;
}
#ifdef ENDPOINTS
void record(Row&,Code,int);
void printRow(int,Row&);
#else
void record(Row& r,Code x,int n){
    // Map a pair on the output back to the coordinates at the input.
    int a=head(x,n);
    auto inv=unitPerm;
    for(int j=0;j<n;j++){
        int l=at(x,j)-1;
        inv=compose(inv,moveBy[3*(l/3)+2-l%3]);
    }
    inv=compose(inv,normAxis[a]);
#ifdef DIRECTIONAL
    auto t=compose(normAxis[tail(x)],inv);
    for(int i=0;i<24;i++)for(int j=i+1;j<24;j++)
        r.weights[t[i]][t[j]]+=coefficient[i][j];
#else
    for(auto [i,j]:chosen)++r.weights[inv[i]][inv[j]];
#endif
    ++r.count;
}
void printRow(int n,Row& row){
    cout<<n<<' '<<row.count;
    U sum=0;
    for(int i=0;i<24;i++)for(int j=i+1;j<24;j++){
        U w=row.weights[i][j]+row.weights[j][i];
        cout<<' '<<w;
        sum+=w;
    }
#ifdef DIRECTIONAL
    assert(sum==1648*row.count);
#else
    assert(sum==72*row.count);
#endif
    cout<<endl;
}
#endif
void setup(){
    init();
    for(int i=0;i<24;i++)for(int j=i+1;j<24;j++)
        if(score(i,j))chosen.emplace_back(i,j);
    assert(chosen.size()==72);
    for(int h=0;h<9;h++)for(int v=0;v<64;v++){
        Code x=0;int n=0;bool left=true,right=true;
        for(int j=0;j<3;j++){
            int q=(v>>(2*j))&3;
            if(!q)continue;
            x=(x<<5)+(9*(h/3)+3*j+q);
            ++n;left&=j<h%3;right&=j>h%3;
        }
        if(left)extensions[h][n][0].push_back(x);
        if(right)extensions[h][n][1].push_back(x);
    }
}
void collect(){
    for(string path:{"data/six.txt","data/seven.txt","build/eight.txt"}){
        ifstream f(path);assert(f);
        string line;
        while(getline(f,line)){
            int n=line.find(' ');
            assert(n>=3 && n<=8);
            Code w=0;
            for(int i=0;i<n;i++)w=(w<<5)+(line[i]-'a'+1);
            if(n<rootLimit)lookup(w)=w;
            int a=(line[0]-'a')/3,b=(line[n-1]-'a')/3;
            for(int i=0;i<=2;i++)for(int j=0;j<=2 && i+j+n<=rootLimit;j++)
                for(Code l:extensions[a][i][0])for(Code r:extensions[b][j][1])
                    roots[n+i+j].push_back((((l<<(5*n))|w)<<(5*j))|r);
        }
    }
    for(int i=3;i<=rootLimit;i++){
        auto& v=roots[i];
        sort(v.begin(),v.end());
        v.erase(unique(v.begin(),v.end()),v.end());
        v.erase(remove_if(v.begin(),v.end(),[i](Code w){
            int a=i-firstSize(w,i),b=i-lastSize(w,i);
            return !clean(w&mask(a),a) || !clean(w>>(5*(i-b)),b);
        }),v.end());
        for(Code w:v)record(positive[i],w,i);
        printRow(i,positive[i]);
        cerr<<"roots "<<i<<" "<<v.size()<<endl;
    }
}
void candidate(Code w,int n){
    int a=firstSize(w,n),b=lastSize(w,n);
    // Every letter of the interior is in a word of length at most 7.
    if(clean((w&mask(n-a))>>(5*b),n-a-b))record(negative[n],w,n);
}
void bridge(Code w,int gap,int b,int n){
    if(gap==0){
        for(auto v:roots[b])if(tail(w)!=head(v,b))
            candidate((w<<(5*b))|v,n);
        return;
    }
    for(int j=1;j<=27;j++){
        if(ax(j)==tail(w) && (j-1)/3<=(at(w,0)-1)/3)continue;
        bridge((w<<5)|j,gap-1,b,n);
    }
}
void separate(int a,int b,int n){
    int gap=n-a-b;
    // The first inserted letter must change the axis.
    for(Code u:roots[a]){
        if(!gap)bridge(u,0,b,n);
        else for(int j=1;j<=27;j++)if(ax(j)!=tail(u))
            bridge((u<<5)|j,gap-1,b,n);
    }
}
void joinRoots(int a,int b,int n){
    int t=a+b-n;
    if(t<=0){separate(a,b,n);return;}
    // Rotate the matching suffix to the front, then merge on it.
    vector<Code> left;
    for(auto u:roots[a])if(boundary(u,a,a-t))
        left.push_back(((u&mask(t))<<(5*(a-t)))|(u>>(5*t)));
    sort(left.begin(),left.end());
    const auto& right=roots[b];
    size_t start=0,end=0;
    for(auto v:right){
        if(!boundary(v,b,t))continue;
        Code key=v>>(5*(b-t));
        while(start<left.size() && left[start]>>(5*(a-t))<key)++start;
        end=max(end,start);
        while(end<left.size() && left[end]>>(5*(a-t))==key)++end;
        for(auto j=start;j<end;j++)candidate(((left[j]&mask(a-t))<<(5*b))|v,n);
    }
}
#ifndef ENDPOINTS
int main(){
    setup();collect();
    for(int n=5;n<=9;n++){
        for(int a=3;a<n;a++)for(int b=3;b<n;b++)joinRoots(a,b,n);
        printRow(-n,negative[n]);
        cerr<<"losses "<<n<<" "<<negative[n].count<<endl;
    }
}
#endif
