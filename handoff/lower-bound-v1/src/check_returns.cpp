// Direct comparison of every orbit mass through cut seven.
#define COUPLED_LIBRARY
#include "coupled.cpp"
#include <map>

int representative(int id){
    // Choose a canonical four-layer state under signed symmetries fixing
    // the final axis. Use state order independently of catalogue numbering.
    State s=sample(id),best=s;
    for(int h=0;h<12;h++)for(int k=0;k<4;k++){
        State t;
        for(int i=0;i<4;i++){
            auto L=layers[kind(i)];
            t[i]=L[L[s[i]].rot[k]].sym[h];
        }
        best=min(best,t);
        reverse(t.begin(),t.end());
        best=min(best,t);
    }
    return indexof(best);
}

int main(){
    init();catalogue(8);build();
    walk(solved(),0,27,0);
    ifstream table("build/hits.dat",ios::binary);assert(table);
    for(int i=3;i<=7;i++){
        map<int,U> direct,aggregate;
        for(auto [j,count]:terminal[i])direct[representative(j)]+=count;
        U size=0;table.read((char*)&size,8);
        assert(size==direct.size());
        for(U n=0;n<size;n++){
            int j;U count;
            table.read((char*)&j,4);table.read((char*)&count,8);
            assert(table && count>0 && j>=0 && j<int(64*blocks.size()));
            aggregate[representative(j)]+=count;
        }
        assert(direct==aggregate);
        cout<<"Direct comparison passed at cut "<<i<<" with "<<size<<" orbits"<<endl;
    }
}
