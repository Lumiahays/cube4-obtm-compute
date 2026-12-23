// Read stopped prefix charges in 24-bit mask coordinates. Index their
// actual legal continuation cells, retaining the compressed lower endpoints.
#define BACKWARD_LIBRARY
#include "backward.cpp"
#include <fstream>
#include <string>
int main(){
    init();catalogue(8);
    auto goal=orbit({27,2319,6364,50});assert(goal.size()==288);
    vector<Point> pts;
    for(int j=0;j<4;j++)for(int h=0;h<len(j);h++)pts.push_back(pos[j][h]);
    sort(pts.begin(),pts.end());
    int ix[4][8];
    for(int j=0;j<4;j++)for(int h=0;h<len(j);h++)
        ix[j][h]=find(pts.begin(),pts.end(),pos[j][h])-pts.begin();
    const int n=blocks.size()*64;assert(n==130209920);
    vector<uint16_t> suffix(n);
    for(int d=6;d<=16;d++){
        ifstream a("build/ps-"+to_string(35-d)+".bin",ios::binary);
        a.read((char*)suffix.data(),2*n);assert(a&&a.peek()==EOF);
        ifstream b("build/pfront-"+to_string(d)+".bin",ios::binary);
        assert(b);
        U t[3],rows=0,peak=0,targets=0;
        Wide charge=0,capmass=0,cost=0,check=0;
        while(b.read((char*)t,sizeof(t))){
            U x=t[0]>>24,y=t[0]&0xffffff;
            assert(!(x&y)&&x<y&&__builtin_popcountll(x)==8&&__builtin_popcountll(y)==8);
            State s{};
            for(int j=0;j<4;j++)for(int h=0;h<len(j);h++){
                U bit=U(1)<<ix[j][h];
                s[j]+=P3[h]*(x&bit?0:y&bit?2:1);
            }
            int id=indexof(s);assert(id>=0&&id<n);
            U v=suffix[id];
            assert(t[1]>=t[2]&&t[2]>0&&Wide(t[2])*6072>=t[1]);
            rows++;charge+=t[1];capmass+=t[2];
            check+=Wide(t[1])*v;cost+=Wide(t[2])*v;
            peak=max(peak,t[2]);
            if(goal.count(s))targets++;
        }
        assert(b.eof()&&b.gcount()==0);
        cout<<d<<" "<<rows<<" "<<decimal(charge)<<" "<<decimal(capmass)<<" "
            <<decimal(check)<<" "<<decimal(cost)<<" "<<peak<<" "<<targets<<endl;
    }
}
