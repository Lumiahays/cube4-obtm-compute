// Apply each distinct factor action once per input, retaining multiplicity.
#define BACKWARD_LIBRARY
#include "backward.cpp"
#include <fstream>
#include <string>
struct Group{
    int key;
    vector<array<int,24>> states;
};
vector<Group> inputs[9];
void readInputs(){
    int i,h,size;
    while(cin>>i>>h>>size){
        assert(3<=i && i<=8 && size>0 && size<=16);
        Group g{h,{}};
        for(int r=0;r<size;r++){
            int a,b,c;cin>>a>>b>>c;
            assert(cin && (a|b|c)==(1<<24)-1 && !(a&b || b&c || a&c));
            array<int,24> label{};
            for(int j=0;j<24;j++)label[j]=a>>j&1?0:b>>j&1?1:2;
            g.states.push_back(label);
        }
        inputs[i].push_back(std::move(g));
    }
    assert(cin.eof());
}
struct Map{
    U weight[24];
    int count;
};
vector<Map> maps;
ofstream out;
void flushRow(int i){
    U total=0,distinct=0,number=0;
    for(auto& f:maps)number+=f.count;
    for(auto &g:inputs[abs(i)]){
        vector<U> v;
        v.reserve(maps.size()*g.states.size());
        for(auto &f:maps)for(const auto &labels:g.states){
            U code=0;
            for(int x=0;x<24;x++)code+=labels[x]*f.weight[x];
            State s{int(code&65535),int(code>>16&65535),int(code>>32&65535),int(code>>48)};
            v.push_back((U(indexof(s))<<32)+f.count);
        }
        sort(v.begin(),v.end());
        out.write((char*)&i,4);
        out.write((char*)&g.key,4);
        for(size_t j=0;j<v.size();){
            int id=v[j]>>32;
            U m=0;
            do{m+=uint32_t(v[j++]);}while(j<v.size() && int(v[j]>>32)==id);
            assert(0<m && m<(1U<<31));int count=m;
            out.write((char*)&id,4);
            out.write((char*)&count,4);
            total+=m;++distinct;
        }
        int stop=-1;out.write((char*)&stop,4);
    }
    assert(out);
    cout<<i<<" "<<number<<" "<<total<<" "<<distinct<<endl;
    cerr<<"factor "<<i<<" "<<elapsed()<<endl;
    maps.clear();
}
int main(){
    init();catalogue(8);readInputs();
    vector<Point> slots;
    for(int j=0;j<4;j++)for(int l=0;l<len(j);l++)slots.push_back(pos[j][l]);
    sort(slots.begin(),slots.end());
    U point[24];
    for(int j=0;j<4;j++)for(int l=0;l<len(j);l++)
        point[find(slots.begin(),slots.end(),pos[j][l])-slots.begin()]=U(P3[l])<<(16*j);
    ifstream in("build/classes.dat",ios::binary);assert(in);
    out.open("build/transport.dat",ios::binary);
    int last=0,i;
    while(in.read((char*)&i,4)){
        if(last && i!=last)flushRow(last);
        last=i;
        Map f;
        in.read((char*)&f.count,4);assert(in && f.count>0);
        unsigned seen=0;
        for(U& x:f.weight){
            int j=in.get();assert(j>=0 && j<24);
            x=point[j];seen|=1u<<j;
        }
        assert(seen==(1u<<24)-1);
        maps.push_back(f);
    }
    assert(last==-8);flushRow(last);
}
