// Conditional Jensen bound for the fixed hinge. Reuse the integer conditional
// means of tail.cpp, replacing its second-moment estimate by convexity.
#define HINGE_BOUND
#include "tail.cpp"
constexpr L level=-925000;
I gapTotals[10]={};
L counts[10]={};
I simple=0;
void hinge(L avg,L cc,const Part &x,const Part &y,const Part &z){
    if(avg<420*level){
        simple+=420*level-avg;
        return; // use the unrestricted mean on this entire colouring
    }
    if(avg>420LL*prescreen)return;
    chosen++;
    auto entry=[&](int u,int j){return W[u][j]+x.f[u][j]+y.f[u][j]+z.f[u][j];};
    L base=18*cc,h[3][24]={},best[3]={INT_MAX,INT_MAX,INT_MAX};
    for(int i=0;i<3;i++)base+=18*entry(fixed_src[i],fixed_dst[i]);
    for(int j:free21){
        L col=0;
        for(int u:free18)col+=entry(u,j);
        base+=col;
        for(int i=0;i<3;i++){
            h[i][j]=18LL*entry(mate[i],j)-col;
            best[i]=min(best[i],h[i][j]);
        }
    }
    L slack=18*level-base;
    if(slack<=best[0]+best[1]+best[2]+minW)return;
    for(int m=0;m<7980;m+=380){
        L d=slack-h[0][cases[m].j];
        if(d<=best[1]+best[2]+minW)continue;
        for(int r=m;r<m+380;r+=19){
            L y0=d-h[1][cases[r].k];
            if(y0<=best[2]+minW)continue;
            for(int i=r;i<r+19;i++){
                auto &s=cases[i];
                L gap=y0-h[2][s.l]-s.mean;
                if(gap>0){gapTotals[s.t]+=gap;counts[s.t]++;}
            }
        }
    }
}
int main(){
    prepare();assert(cin);
    for(int i=0;i<24;i++)if(i!=0&&i!=2&&i!=8){
        free21.push_back(i);
        if(i!=1&&i!=4&&i!=12)free18.push_back(i);
    }
    for(int i:free18)assert(count_if(free18.begin(),free18.end(),[&](int j){return twin(i,j);})==1);
    for(int i:free21)for(int j:free21)for(int k:free21)if(i!=j&&j!=k&&i!=k)scenario(i,j,k);
    assert(cases.size()==7980);
    enumerate();
    assert(ct==98784000&&mu21==-24637372078788000LL);
    cout<<"hinge "<<level<<" "<<prescreen<<" "<<ct<<" "<<chosen<<" "<<dec(simple)<<"\n";
    for(int t=6;t<=9;t++)cout<<"block "<<t<<" "<<counts[t]<<" "<<dec(gapTotals[t])<<"\n";
}
