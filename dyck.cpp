// Check all 35 lanes at once. No completion is inferred from a density.
// A free matching is described uniquely by its smaller endpoints (a Dyck word)
// and the partner selected for each larger endpoint, in increasing order.
#include <bits/stdc++.h>
using namespace std;
using U=uint32_t;using W=uint64_t;
const U F=(1<<24)-1;
const W ALL=(1ull<<35)-1, TOTAL=632468286450ull;
W holes[1<<24];long long countRoots,branches[12],probes,weighted,completed[12];
W join[12],mult[12],tested=ALL;
U pivot,verts[2048],clos[11],edge[12];
int pc(U h){return __builtin_popcount(h);}
U low(U h){return h&-h;}
void done(int k){weighted+=mult[k];completed[k]+=mult[k];}
void walk(int k,U opens,W active){
    branches[k]++;
    if(!active){done(k);return;}
    if(k==10){  // One forced pair left. Its two sides are related by complementation.
        auto b=opens|clos[10];assert(pc(b)==2&&mult[k]==1);edge[11]=b;
        for(W w=active;w;w&=w-1){
            int j=__builtin_ctzll(w);
            cout<<"unresolved lane "<<j<<" initial H "<<verts[0]<<" pair masks";
            for(auto e:edge)cout<<" "<<e;
            cout<<endl;
        }
        tested&=~active;done(k);return;
    }
    const U y=clos[k];
    for(U t=opens&(y-1);t;t&=t-1){
        U x=low(t),flip=x|y|pivot;
        edge[k+1]=x|y;
        W z=active&tested;
        int n=1<<k;
        for(int i=0;i<n&&z;i++){
            U h=verts[i]^flip;verts[n+i]=h;
            z&=holes[h];probes++;
        }
        if(z)walk(k+1,opens^x,z);else done(k+1);
    }
}
void root(U free,U opens){
    U rights=free^opens;
    int i=0;
    for(;rights;rights&=rights-1,i++){
        U y=low(rights);
        clos[i]=y;
        int h=pc(opens&(y-1))-i;
        if(h<1)return;
        join[i]=h;
    }
    assert(i==11&&join[10]==1);
    mult[11]=1;for(int j=10;j>=0;j--)mult[j]=mult[j+1]*join[j];
    for(U q=pivot;q;q&=q-1){
        countRoots++;
        verts[0]=opens|low(q);
        walk(0,opens,holes[verts[0]]&tested);
    }
}
void choose(U free,U used,U rest,int left,int balance){
 if(!left){root(free,used);return;}
 if(pc(rest)<left)return;
 U t=low(rest);choose(free,used|t,rest^t,left-1,balance+1);
 if(balance)choose(free,used,rest^t,left,balance-1);
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 ifstream f(argv[1],ios::binary);
 for(U h=0;h<1u<<23;h++){
    W a;f.read((char*)&a,8);assert(f&&!(a&~ALL));
    if(pc(h)!=12)assert(!a);
    holes[h]=holes[F^h]=ALL^a;
 }
 assert(f.peek()==EOF);
 for(int j=1;j<24;j++){
    pivot=edge[0]=1u|(1u<<j);
    choose(F^pivot,0,F^pivot,11,0);
    if(j==1||j%5==0||j==23)cout<<"pivot "<<j<<" roots "<<countRoots<<" weighted "<<weighted<<" probes "<<probes<<" active lanes "<<__builtin_popcountll(tested)<<endl;
 }
 assert(countRoots==2*23*58786&&weighted==TOTAL);
 long long s=0;for(int i=0;i<=10;i++){
    s+=completed[i];cout<<"flipped free pairs "<<i<<" weighted terminal "<<completed[i]<<endl;
 }
 assert(s==weighted);
 cout<<"ALL PROVED BITS "<<tested<<" pass count "<<__builtin_popcountll(tested)<<endl;
 return tested==ALL?0:3;
}
