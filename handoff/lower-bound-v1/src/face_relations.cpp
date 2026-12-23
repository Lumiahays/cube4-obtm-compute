// Compare full corner and wing permutations and the source face of each centre.
#define RELATIONS_LIBRARY
#include "relations.cpp"
#include <set>
#include <string>
array<uint8_t,72> label;
Perm append(const Perm& s,int m){
    // move_map encodes the inverse of the sticker checker's action.
    // Pulling back labels therefore applies the forward move.
    return turn(s,m);
}
void generate(const Perm& s,uint32_t w,int last,int left){
    rows.push_back({hash_perm(s),w});
    if(!left)return;
    for(int m=0;m<27;m++){
        if(last>=0 && last/9==m/9 && last/3>=m/3)continue;
        generate(append(s,m),(w<<5)|m,m,left-1);
    }
}
Perm state(uint32_t w,const Perm& start){
    return w==1?start:append(state(w>>5,start),w&31);
}
int main(){
    init();label=id;
    int i=48;
    for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3}){
        if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)!=1)continue;
        label[i++]=48+(abs(x)==3?(x>0):abs(y)==3?2+(y>0):4+(z>0));
    }
    assert(i==72);
    rows.reserve(109942624);
    generate(label,1,-1,6);assert(rows.size()==109942624);
    sort(rows.begin(),rows.end());
    set<pair<string,string>> candidates;
    for(size_t i=1;i<rows.size();i++)for(size_t j=i;j>0&&rows[j-1].h==rows[i].h;j--){
        auto a=rows[i].w,b=rows[j-1].w;
        if(state(a,label)==state(b,label)){
            if(state(a,id)!=state(b,id))candidates.emplace(word(a),word(b));
            break;
        }
    }
    cerr<<candidates.size()<<" candidates"<<endl;
    for(auto& [a,b]:candidates)cout<<a<<" "<<b<<"\n";
}
