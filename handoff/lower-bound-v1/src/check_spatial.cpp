// Entirely separate check of the signed expansion at lengths 3 to 7.
// Evaluate the statistic at the actual endpoint of every first violation.
#define COUPLED_LIBRARY
#include "coupled.cpp"

#ifdef DIRECTIONAL
vector<Point> slots;
int coefficients[276];
int countPairs(const State& s){
    int c[24];
    for(int i=0;i<4;i++)for(int j=0;j<len(i);j++)
        c[lower_bound(slots.begin(),slots.end(),pos[i][j])-slots.begin()]=colour(s[i],j);
    int sum=0,e=0;
    for(int i=0;i<24;i++)for(int j=i+1;j<24;j++,e++)
        if(c[i]==c[j])sum+=coefficients[e];
    return sum;
}
#else
int countPairs(const State& s){
    int sum=0;
    for(int i=0;i<4;i++)for(int j=0;j<len(i);j++)
    for(int k=0;k<4;k++)for(int l=0;l<len(k);l++){
        auto a=pos[i][j],b=pos[k][l];
        if(a>=b || colour(s[i],j)!=colour(s[k],l))continue;
        for(int t=0;t<3;t++){
            if(abs(a[t])!=3 || abs(b[t])!=3)continue;
            int dist=0;
            for(int d=0;d<3;d++)dist+=abs(a[d]-b[d]);
            if(dist!=4)sum++;
        }
    }
    return sum;
}
#endif
int main(){
    init();catalogue(8);
#ifdef DIRECTIONAL
    for(int i=0;i<4;i++)for(int j=0;j<len(i);j++)slots.push_back(pos[i][j]);
    sort(slots.begin(),slots.end());
    for(int &w:coefficients){cin>>w;assert(cin);}
#endif
    build();
    walk(solved(),0,27,0);
    for(int k=3;k<=7;k++){
        U words=0,moment=0;
        for(auto [i,c]:terminal[k]){
            words+=c;
            moment+=c*countPairs(sample(i));
        }
        cout<<k<<" "<<words<<" "<<6*moment<<endl;
    }
}
