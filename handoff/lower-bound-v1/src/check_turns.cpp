// Emit the image of each individual centre in the original coordinate frame.
#define COUPLED_LIBRARY
#include "coupled.cpp"
int main(){
    init();
    for(int a=0;a<27;a++)for(int i=0;i<4;i++)for(int j=0;j<len(i);j++){
        State s{};
        s[i]=P3[j];
        State t=turned(s,a);
        if(a/9!=2)t=transpose_state(t,a/9);
        int hits=0;
        for(int u=0;u<4;u++)for(int v=0;v<len(u);v++)if(colour(t[u],v)){
            cout<<a;
            for(int x:pos[i][j])cout<<" "<<x;
            for(int x:pos[u][v])cout<<" "<<x;
            cout<<"\n";
            ++hits;
        }
        assert(hits==1);
    }
}
