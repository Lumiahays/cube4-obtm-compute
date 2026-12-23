// Sample conditional normal words by integer rank and join their centre partitions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <thread>
using namespace std;
using I=uint64_t;
using U=__uint128_t;
using Mask=uint32_t;
using Pair=array<Mask,2>;
constexpr Mask ALL=(1<<24)-1;
Pair root,targets[48];
Mask lut[27][3][256];
int inv(int m){return m+2-2*(m%3);}
Mask turn(int m,Mask v){
    auto &t=lut[m];return t[0][v&255]|t[1][(v>>8)&255]|t[2][v>>16];
}
I key(Pair a){
    auto [x,y]=a;Mask z=ALL^x^y;
    return (I(min({x,y,z}))<<24)|max({x,y,z});
}
U parse(string s){U v=0;for(char x:s)v=v*10+x-'0';return v;}
U draw(mt19937_64& gen,U n){
    assert(n);
    if(n<=UINT64_MAX){
        I t=n,r=gen();
        while(r<I(-t)%t)r=gen();
        return r%t;
    }
    U r;
    do{r=gen();r=(r<<64)|gen();}while(r<(-n)%n);
    return r%n;
}
struct Job{int radius,id,seed,k,i,b;U u,v;};
int n;
vector<array<int,27>> step;
struct Row{
    U c[28]; // cumulative mass before each letter, empty word at the end
    U allowed(int b,bool reverse)const{
        int a=9*(b/3);
        return c[27]-(reverse?c[3*b+3]-c[a]:c[a+9]-c[3*b]);
    }
};
struct DP{
    bool reverse;
    int origin,limit;
    vector<Row> rows;
    const Row& at(int d,int i)const{return rows[d*n+i];}
    U available(int d,int i,int b)const{
        return at(d,i).allowed(b,reverse)+((reverse||!d)&&i==origin);
    }
    DP(bool r,int x):reverse(r),origin(x),limit(r?17:18),rows((limit+1)*n){
        for(int d=1;d<=limit;d++)for(int i=0;i<n;i++){
            Row &row=rows[d*n+i];
            for(int m=0;m<27;m++)
                row.c[m+1]=row.c[m]+available(d-1,step[i][inv(m)],m/3);
        }
    }
    // Select the last letter, then undo it. Apply the word in forward
    // order on centres when returning. Right-hand letters run from target.
    template<int Count>
    void sample(int d,int i,int b,U r,Pair* out,string* trace=nullptr)const{
        int word[18],len=0;
        while(d){
            auto &v=at(d,i).c;
            int a=9*(b/3);
            if(!len&&!reverse)r+=v[3*b];
            else{
                int lo=reverse?a:3*b,hi=reverse?3*b+3:a+9;
                if(r>=v[lo])r+=v[hi]-v[lo];
            }
            if(r>=v[27]){assert(r==v[27]&&reverse&&i==origin);r=0;break;}
            int m=upper_bound(v+1,v+28,r)-v-1;
            assert((!len&&!reverse)?(m/3==b):
                   (m/9!=b/3||(reverse?m/3>b:m/3<b)));
            word[len++]=m;
            r-=v[m];i=step[i][inv(m)];b=m/3;d--;
        }
        assert(i==origin&&r==0);
        if(trace){
            trace->clear();
            // Left letters were recovered from last to first. Right letters
            // already occur in suffix order, but have the opposite angles.
            for(int j=0;j<len;j++)
                *trace+=char('a'+(reverse?inv(word[j]):word[len-1-j]));
        }
        if constexpr(Count==1)out[0]=root;
        else copy(targets,targets+48,out);
        while(len){
            int m=word[--len];
            for(int j=0;j<Count;j++)
                for(auto &x:out[j])x=turn(m,x);
        }
    }
};
struct Hash{
    vector<I> keys;
    vector<int> counts;
    size_t mask;
    Hash(int l):keys(l*2),counts(l*2),mask(2*l-1){}
    size_t find(I k)const{
        I h=k*0x9e3779b97f4a7c15ULL;
        size_t j=(h^(h>>32))&mask;
        while(keys[j]&&keys[j]!=k)j=(j+1)&mask;
        return j;
    }
};
void run(const DP &left,const DP &right,const Job &q,int L,int R,I &total,string *hits){
    mt19937_64 gen(q.seed+7000000);
    Hash table(L);
    auto &c=left.at(q.k,q.i).c;
    int t=q.k<18?0:q.radius-18;
    assert(c[3*q.b+3]-c[3*q.b]==q.u&&right.available(t,q.i,q.b)==q.v);
    vector<int> link(hits?L:0);
    vector<U> ranks(hits?L:0);
    for(int a=0;a<L;a++){
        Pair p;
        U r=draw(gen,q.u);
        left.sample<1>(q.k,q.i,q.b,r,&p);
        I k=key(p);
        size_t j=table.find(k);
        table.keys[j]=k;
        if(hits){
            ranks[a]=r;
            link[a]=table.counts[j];
            table.counts[j]=a+1;
        }else table.counts[j]++;
    }
    for(int a=0;a<R;a++){
        Pair p[48];
        U r=draw(gen,q.v);
        right.sample<48>(t,q.i,q.b,r,p);
        for(auto y:p){
            int head=table.counts[table.find(key(y))];
            if(!hits){total+=head;continue;}
            if(!head)continue;
            Pair tmp[48];
            string suffix,prefix;
            right.sample<48>(t,q.i,q.b,r,tmp,&suffix);
            for(int z=head;z;z=link[z-1]){
                left.sample<1>(q.k,q.i,q.b,ranks[z-1],tmp,&prefix);
                assert(key(tmp[0])==key(y));
                *hits+=prefix+suffix+"\n";
                total++;
            }
        }
    }
}
// Enumerate every half-word of length three or less by direct DFS.
// Check the full multiset of centre endpoints for each rank interval.
void test(const DP &dp){
    vector<vector<I>> ref(9*n);
    auto visit=[&](auto &&visit,int d,int last,int i,Pair s)->void{
        if(dp.reverse){
            for(int b=0;b<9;b++)
                if(!d||last/3!=b/3||last>b)ref[9*i+b].push_back(key(s));
        }else if(d==3)ref[9*i+last].push_back(key(s));
        if(d==3)return;
        for(int m=0;m<27;m++){
            int b=m/3;
            if(d&&last/3==b/3&&(dp.reverse?last<=b:last>=b))continue;
            visit(visit,d+1,b,step[i][m],{turn(m,s[0]),turn(m,s[1])});
        }
    };
    visit(visit,0,-1,dp.origin,dp.reverse?targets[0]:root);
    for(int i=0;i<n;i++)for(int b=0;b<9;b++){
        auto &want=ref[9*i+b];
        auto &v=dp.at(3,i).c;
        assert(want.size()==(dp.reverse?dp.available(3,i,b):v[3*b+3]-v[3*b]));
        vector<I> got;
        for(size_t j=0;j<want.size();j++){
            Pair p[48];
            if(dp.reverse)dp.sample<48>(3,i,b,j,p);
            else dp.sample<1>(3,i,b,j,p);
            got.push_back(key(p[0]));
        }
        sort(got.begin(),got.end());sort(want.begin(),want.end());
        assert(got==want);
    }
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc==7);
    int first=stoi(argv[1]),last=stoi(argv[2]),L=1<<stoi(argv[3]),R=1<<stoi(argv[4]);
    int workers=stoi(argv[5]),mode=stoi(argv[6]);
    assert(0<=first&&first<last&&last<=512&&workers>0);
    cin>>root[0]>>root[1];
    for(auto &s:targets)cin>>s[0]>>s[1];
    for(auto &t:lut)for(auto &col:t)for(int i=1;i<256;i++){
        if((i&(i-1))==0)cin>>col[i];else col[i]=col[i&(i-1)]|col[i&-i];
    }
    for(int m=0;m<27;m++)for(int i=0;i<24;i++)
        assert(turn(inv(m),turn(m,1<<i))==(1u<<i));
    for(int triple=0;triple<=1;triple++){
        int start,end;
        cin>>n>>start>>end;
        step.resize(n);
        for(int m=0;m<27;m++)for(auto &s:step)cin>>s[m];
        vector<Job> jobs;
        for(int d=34;d<=35;d++)for(int j=0;j<512;j++){
            Job q;string a,b;
            cin>>q.radius>>q.id>>q.seed>>q.k>>q.i>>q.b>>a>>b;
            assert(cin&&q.radius==d&&q.id==j);
            q.u=parse(a);q.v=parse(b);
            if(first<=j&&j<last&&(mode==2||mode==triple||
                (mode==4&&triple)||(mode==5&&triple&&d==35)))jobs.push_back(q);
        }
        if(jobs.empty()&&mode!=3)continue;
        DP left(false,start),right(true,end);
        if(mode==3){test(left);test(right);continue;}
        vector<I> sums(jobs.size());
        vector<string> hits(jobs.size());
        vector<thread> pool;
        for(int a=0;a<workers;a++)pool.emplace_back([&,a]{
            for(size_t i=a;i<jobs.size();i+=workers)run(left,right,jobs[i],L,R,sums[i],mode>=4?&hits[i]:nullptr);
        });
        for(auto &t:pool)t.join();
        for(size_t i=0;i<jobs.size();i++){
            auto &q=jobs[i];
            cout<<triple<<" "<<q.radius<<" "<<q.id<<" "<<q.seed<<" "<<q.k<<" "<<q.i<<" "<<q.b
                <<" "<<L<<" "<<R<<" "<<sums[i]<<"\n"<<hits[i];
        }
        cout.flush();
    }
}
