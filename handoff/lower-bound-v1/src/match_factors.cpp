// Cancel equal actions in the remaining signed term, with multiplicity.
#define MATCH_FACTORS
#include "factor_classes.cpp"
unordered_map<Key,int> supply[10];
U matched[10]={};
void record(Row& r,Code x,int n){
    ++r.count;
    if(n<5)return;
    Key k=key(x,n);
    if(&r==&positive[n])++supply[n][k];
    else{
        auto it=supply[n].find(k);
        if(it!=supply[n].end() && it->second){
            --it->second;
            ++matched[n];
        }
    }
}
void printRow(int,Row&){}
int main(){
    setup();frames();collect();
    for(int n=5;n<=9;n++){
        for(int a=3;a<n;a++)for(int b=3;b<n;b++)joinRoots(a,b,n);
        U left=0;
        for(auto& [k,m]:supply[n])left+=m;
        assert(left+matched[n]==positive[n].count && matched[n]<=negative[n].count);
        cout<<n<<" "<<positive[n].count<<" "<<negative[n].count<<" "
            <<supply[n].size()<<" "<<matched[n]<<endl;
    }
}
