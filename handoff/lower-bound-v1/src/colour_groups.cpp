// Enumerate equal actions on corners and wings. Centres are tested later,
// using the actual input of each occurrence in a sampled path.
#define RELATIONS_LIBRARY
#include "relations.cpp"
using U=uint64_t;
vector<U> order;
void visit(const Perm& s,uint32_t code,int last,int depth){
    U h=1;
    for(int i=0;i<48;i+=8){
        U u;
        __builtin_memcpy(&u,&s[i],8);
        h=(h^u)*0x9e3779b97f4a7c15ULL;
    }
    order.push_back(((h^(h>>32))<<32)|code);
    if(!depth)return;
    for(int m=0;m<27;m++)
        if(last<0||last/9!=m/9||last/3<m/3)
            visit(turn(s,m),code*32+m,m,depth-1);
}
int main(){
    ios::sync_with_stdio(false);
    init();
    order.reserve(109942624);
    visit(id,1,-1,6);
    assert(order.size()==109942624);
    sort(order.begin(),order.end());
    size_t groups=0,words=0;
    for(size_t i=0,j;i<order.size();i=j){
        j=i+1;
        while(j<order.size()&&order[j]>>32==order[i]>>32)++j;
        if(j==i+1)continue;
        // Keep one shortlex representative per full permutation inside
        // each group. Hashes are only indices, never equality witnesses.
        vector<pair<Perm,uint32_t>> reps;
        for(size_t k=i;k<j;k++){
            uint32_t u=uint32_t(order[k]);
            auto p=evaluate(u);
            bool seen=false;
            for(auto &a:reps)if(a.first==p){seen=true;break;}
            if(!seen)reps.emplace_back(p,u);
        }
        for(size_t k=0;k<reps.size();k++){
            if(!reps[k].second)continue;
            bool emit=false;
            for(size_t l=k+1;l<reps.size();l++)if(reps[l].second&&
               equal(reps[k].first.begin(),reps[k].first.begin()+48,reps[l].first.begin())){
                if(!emit){cout<<reps[k].second;emit=true;words++;}
                cout<<" "<<reps[l].second;words++;reps[l].second=0;
            }
            if(emit){cout<<"\n";groups++;}
        }
    }
    cerr<<groups<<" groups "<<words<<" representatives\n";
}
