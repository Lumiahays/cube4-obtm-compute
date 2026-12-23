// Compress factor actions under independent input/output frame changes.
#include <unordered_map>
#include <string>
#define ENDPOINTS
#ifndef MATCH_FACTORS
#define ENDPOINT_LIMIT 8
#endif
#include "boundary_pairs.cpp"
using Key=string;
vector<Perm> frame[3],minimizers[3][24];
unordered_map<Key,int> classes;
void frames(){
    auto order=array<int,3>{0,1,2};
    do{
        for(int signs=0;signs<8;signs++){
            Perm p;
            for(int i=0;i<24;i++){
                Point q;
                for(int a=0;a<3;a++)q[a]=pos[i][order[a]]*((signs>>a&1)?-1:1);
                p[i]=slot(q);
            }
            frame[order[2]].push_back(p);
        }
    }while(next_permutation(order.begin(),order.end()));
    for(int a=0;a<3;a++)for(int i=0;i<24;i++){
        int best=24;
        for(auto& p:frame[a])best=min(best,p[i]);
        for(auto& p:frame[a])if(p[i]==best)minimizers[a][i].push_back(p);
    }
    // The frame on the input is applied before the word.
    for(auto& group:frame)for(auto& p:group){
        Perm inv;
        for(int j=0;j<24;j++)inv[p[j]]=j;
        p=inv;
    }
}
Key key(Code x,int n){
    Perm p=unitPerm;
    for(int j=n-1;j>=0;j--)p=compose(p,moveBy[at(x,j)-1]);
    Key best(24,char(24));
    for(auto& l:frame[head(x,n)]){
        for(auto& r:minimizers[tail(x)][p[l[0]]]){
            for(int j=0;j<24;j++){
                int v=r[p[l[j]]];
                if(v>best[j])break;
                if(v==best[j])continue;
                for(int t=j;t<24;t++)best[t]=r[p[l[t]]];
                break;
            }
        }
    }
    return best;
}
#ifndef MATCH_FACTORS
void record(Row& r,Code x,int n){
    ++r.count;
    ++classes[key(x,n)];
}
ofstream out;
void printRow(int i,Row& r){
    U total=0;
    for(auto& [s,c]:classes){
        out.write((char*)&i,4);out.write((char*)&c,4);out.write(s.data(),24);
        total+=c;
    }
    assert(out && total==r.count);
    cout<<i<<" "<<total<<" "<<classes.size()<<endl;
    classes.clear();
}
int main(){
    out.open("build/classes.dat",ios::binary);
    setup();frames();collect();
    for(int n=5;n<=8;n++){
        for(int a=3;a<n;a++)for(int b=3;b<n;b++)joinRoots(a,b,n);
        printRow(-n,negative[n]);
    }
}
#endif
