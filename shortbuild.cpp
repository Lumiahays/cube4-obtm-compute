#include "anchor.hpp"
// A seven-move prefix taken from the supplied words, then <=3+5 OBTM.
// A reverse record determines the required internal split, never shared across other C's.
#define main old_six_main
#include "six.cpp"
#undef main
W support(S s){return W(s.a)|(W(s.b)<<24)|(W(s.p)<<48);}
S unpack(W key,U c){return {U(key&F),U(key>>24&F),c,U(key>>48)};}
struct R{W k;U c,h,w;};
vector<R> R5;
void backward5(){
 for(auto [s,h]:goals)R5.push_back({support(s),s.c,h,0});
 for(int d=1;d<=5;d++){
    size_t n=R5.size();
    assert(n<1600000);
    R5.reserve(37*n);
    for(size_t i=0;i<n;i++){
       R r=R5[i];S s=unpack(r.k,r.c);
       if(len(r.w)!=d-1)continue;
       for(int m=0;m<36;m++){
          S q=s.step(m);
          R5.push_back({support(q),q.c,half(ep[m](r.h)),U(r.w<<6)|(inv(m)+1u)});
       }
    }
    sort(R5.begin(),R5.end(),[](const R&x,const R&y){return tie(x.k,x.c,x.h,x.w)<tie(y.k,y.c,y.h,y.w);});
    R5.erase(unique(R5.begin(),R5.end(),[](const R&x,const R&y){return tie(x.k,x.c,x.h)==tie(y.k,y.c,y.h);}),R5.end());
    cout<<"back "<<d<<" distinct center-cut records through depth "<<R5.size()<<endl;
 }
 for(auto r:R5){
    S s=unpack(r.k,r.c);U h=r.h;
    assert(len(r.w)<=5);
    for(U q=r.w;q;q>>=6){int m=(q&63)-1;assert(m>=0&&m<36);s=s.step(m);h=ep[m](h);}
    assert(goal.count(s.key())&&goal.at(s.key())==half(h));
 }
}
unordered_map<W,pair<U,U>> span5;
const U a0=ANCHOR_A,b0=ANCHOR_B;
vector<W> h16(1u<<23),h15(1u<<23);
int idx[1<<18],word[11];long long probes=0,rolls=0,newHits=0;
array<W,35> hitCount{};
ofstream record;
U pullback(U mask, Op *op,int steps){
 for(int j=steps;j>0;j--)mask=op[inv(word[j-1])](mask);
 return mask;
}
U forward(U mask,Op *op,int n){
 for(int j=0;j<n;j++)mask=op[word[j]](mask);
 return mask;
}
int anchorID=0;
void close(S s,int n){
    ++probes;
    auto it=span5.find(support(s));
    if(it!=span5.end()){
       auto [first,last]=it->second;
       U prev=0,ridx=35;
       const bool use=last-first>=170;
       uint32_t t[3][256];
       if(use)for(int j=0;j<3;j++){
         t[j][0]=0;
         for(int k=0;k<8;k++){
            U b=pullback(1u<<(8*j+k),ep,n);
            for(int l=0;l<(1<<k);l++) t[j][l|(1<<k)]=t[j][l]|b;
         }
       }
       for(U i=first;i<last;i++){
          const R&r=R5[i];rolls++;
          if(r.c!=prev){
             U c=pullback(r.c,cp,n);
             assert((c&a0)==c&&__builtin_popcount(c)==4);
             ridx=idx[min(c,a0^c)];assert(ridx<35);prev=r.c;
          }
          U h=half(use ? (t[0][r.h&255]|t[1][r.h>>8&255]|t[2][r.h>>16]) : pullback(r.h,ep,n));
          const W bit=1ull<<ridx;
          if(n+len(r.w)<=14)h15[h]|=bit;
          if(h16[h]&bit)continue;
          h16[h]|=bit;newHits++;hitCount[ridx]++;
          assert(__builtin_popcount(h)==12&&half(forward(h,ep,n))==r.h);
          U c=forward(C[ridx],cp,n);assert(min(c,s.a^c)==r.c);
          if(record.is_open()){
             W sw=r.w;for(int j=n-1;j>=7;j--)sw=(sw<<6)|(word[j]+1u);
             assert(anchorID<65536&&sw<(1ull<<48));
             W d=sw|(W(anchorID)<<48);h|=ridx<<24;
             record.write((const char*)&h,4);record.write((const char*)&d,8);
          }
       }
    }
    if(n<10)for(int m=0;m<36;m++){
       if(m/3==word[n-1]/3)continue; // this is a sufficient subfamily
       word[n]=m;close(s.step(m),n+1);
    }
}
void save16(const string& name, const vector<W>& ok){
 ofstream f(name+".bin",ios::binary);f.write((char*)ok.data(),ok.size()*8);assert(f);
 array<int,35> counts{};
 for(W u:ok)for(;u;u&=u-1)counts[__builtin_ctzll(u)]++;
 cout<<name<<" min/max "<<*min_element(counts.begin(),counts.end())<<" "<<*max_element(counts.begin(),counts.end())<<endl;
 ofstream out(name+".tsv");out<<"C\thits\n";
 for(int i=0;i<35;i++)out<<C[i]<<"\t"<<counts[i]<<"\n";
}
int main(int argc,char**argv){
 for(int i=0;i<36;i++){cp[i].read();ep[i].read();}
 for(int i=0;i<18;i++){S s;U h;cin>>s.a>>s.b>>s.c>>s.p>>h;goals.emplace_back(s,h);goal[s.key()]=h;}
 assert(goal.size()==18);
 memset(idx,-1,sizeof idx);
 for(int i=0;i<35;i++){cin>>C[i];idx[C[i]]=i;}
 backward5();
 for(U i=0,j;i<R5.size();i=j){
    for(j=i+1;j<R5.size()&&R5[j].k==R5[i].k;j++);
    span5[R5[i].k]={i,j};
 }
 cout<<"reverse support keys "<<span5.size()<<endl;
 if(argc>1){record.open(argv[1],ios::binary);assert(record);}
 ifstream words("stems.csv");string line;set<array<int,7>> used;
 while(getline(words,line)){
    replace(line.begin(),line.end(),',',' ');istringstream in(line);
    S s{a0,b0,0,ANCHOR_P};array<int,7> stem;
    for(int i=0;i<7;i++){in>>stem[i];assert(in&&stem[i]>=0&&stem[i]<36);word[i]=stem[i];s=s.step(word[i]);}
    if(used.insert(stem).second)close(s,7);
    anchorID++;if(anchorID%200==0)cout<<"prefix "<<anchorID<<" distinct hits "<<newHits<<" rolls "<<rolls<<endl;
 }
 assert(anchorID>0&&anchorID<=2400);
 cout<<"stems "<<used.size()<<" probes "<<probes<<" rolls "<<rolls<<" distinct hits "<<newHits<<endl;
 if(record.is_open())assert(record);
 save16("cost15",h16);save16("cost14",h15);
}
