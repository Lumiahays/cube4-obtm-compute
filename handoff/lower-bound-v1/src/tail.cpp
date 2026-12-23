// Exact lower bound on the number of endpoints below the fixed score cut.
#define SCORE_LIBRARY
#include "score_hits.cpp"
#include <bit>
#include <limits>
using I=__int128_t;
using L=int64_t;
constexpr int cut=-997483,penalty=180000;
constexpr int fixed_src[]={0,2,8},fixed_dst[]={2,8,0},mate[]={1,4,12};
vector<int> free21,free18;
bool twin(int x,int y){
    // Use the three coordinates of a wing, suppressing its small coordinate.
    static const auto ids=[](){
        A24 r{};int k=0;
        for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3})
            if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)==2)
                r[k++]=100*(abs(x)==3?x:0)+10*(abs(y)==3?y:0)+(abs(z)==3?z:0);
        assert(k==24);return r;
    }();
    return ids[x]==ids[y]&&x!=y;
}
L factorial(int n){return n?n*factorial(n-1):1;}
L match(int n,int t){
    if(t==0)return n?(n-1)*match(n-2,0):1;
    return match(n,t-1)-match(n-2,t-1);
}
L ceiling(I x,L y){
    assert(y>0);
    I q=x/y+(x%y>0);
    assert(q>=INT64_MIN&&q<=INT64_MAX);
    return L(q);
}
string dec(I n){return n<10?string(1,char('0'+n)):dec(n/10)+char('0'+n%10);}
struct Scenario{int j,k,l,t;L mean,sd;};
vector<Scenario> cases;
L maxVar=0;
L maxW=INT64_MIN,minW=INT64_MAX;
L root(L v);
void scenario(int x,int y,int z){
    int a[]={0,2,8,1,4,12},b[]={2,8,0,x,y,z};
    vector<int> left;
    for(int i:free21)if(i!=x&&i!=y&&i!=z)left.push_back(i);
    assert(left.size()==18);
    int t=0;
    int paired[18]={};
    for(int i=0;i<18;i++)for(int j=0;j<i;j++)if(twin(left[i],left[j])){
        t++;paired[i]=paired[j]=1;
    }
    assert(t>=6&&t<=9);
    L den=match(18,t)*144;
    I mu=0;
    for(int i=0;i<6;i++)for(int j=0;j<i;j++)
        mu+=I(den)*WW[wp[a[i]][a[j]]][wp[b[i]][b[j]]];
    L mat[18][18]={},squares=0;
    for(int i=0;i<18;i++)for(int j=0;j<18;j++){
        L v=0;
        for(int h=0;h<6;h++)v+=WW[wp[a[h]][free18[i]]][wp[b[h]][left[j]]];
        mu+=I(v)*(den/18);
        mat[i][j]=16*v;
    }
    L totals[2][276]={};
    for(int i=0;i<18;i++)for(int j=0;j<i;j++){
        int p=wp[free18[i]][free18[j]];
        bool ispair=twin(free18[i],free18[j]);
        for(int k=0;k<18;k++)for(int l=0;l<k;l++){
            int q=wp[left[k]][left[l]];
            L v=WW[p][q];
            totals[ispair][q]+=v;
            // On the desired event no original pair lands together.
            if(ispair&&twin(left[k],left[l]))v-=penalty;
            squares+=v*v;
            mat[i][k]+=v;mat[i][l]+=v;mat[j][k]+=v;mat[j][l]+=v;
        }
    }
    for(int k=0;k<18;k++)for(int l=0;l<k;l++){
        int q=wp[left[k]][left[l]];
        L same=twin(left[k],left[l])?0:match(16,t-paired[k]-paired[l]);
        mu+=I(16*same)*totals[1][q]+I(match(18,t)-same)*totals[0][q];
    }
    // Projection of the pair matrix onto the one-position space.
    // Double centre the 18 x 18 matrix and compute its squared norm.
    L rows[18]={},cols[18]={},sum=0;
    I norm=0;
    for(int i=0;i<18;i++)for(int j=0;j<18;j++){
        L v=mat[i][j];sum+=v;rows[i]+=v;cols[j]+=v;norm+=I(v)*v;
    }
    norm=norm*324+I(sum)*sum;
    for(int i=0;i<18;i++)norm-=18*(I(rows[i])*rows[i]+I(cols[i])*cols[i]);
    assert(norm>=0);
    L var=ceiling(norm,324*16*16*17)+ceiling(squares,135);
    L avg=ceiling(mu*18,den);
    cases.push_back({x,y,z,t,avg,root(var)});
    maxVar=max(maxVar,var);
    minW=min(minW,avg);maxW=max(maxW,avg);
}
using Mat=array<array<int,24>,24>;
constexpr int maxBin=512, gapUnit=1000;
constexpr L varUnit=1000000000;
L freq[10][maxBin][2048];
L ct=0,chosen=0,help=0,mu21=0;
L minMean=INT64_MAX,maxMean=INT64_MIN;
int prescreen=-705000;
L root(L v){
    L y=0;
    for(L h=1LL<<24;h;h/=2)if((h+y)*(h+y)<v)y+=h;
    assert((y+1)*(y+1)>=v);
    return y+1;
}
struct Part{
    array<int,8> c;
    L own=0;
    Mat f{};
};
void process(L cc,const Part &x,const Part &y,const Part &z){
    Mat f;
    L base=18*cc;
    for(int u=0;u<24;u++)for(int j=0;j<24;j++)
        f[u][j]=W[u][j]+x.f[u][j]+y.f[u][j]+z.f[u][j];
    for(int i=0;i<3;i++)base+=18*f[fixed_src[i]][fixed_dst[i]];
    int h[3][24]={};L ss=0;
    for(int j:free21){
        L col=0;
        for(int u:free18){L v=f[u][j];ss+=v*v;col+=v;}
        base+=col;
        for(int i=0;i<3;i++)h[i][j]=18*f[mate[i]][j]-col;
    }
    // The linear variance is bounded by the uncentred rectangular norm.
    L sd=root(ceiling(ss,17));
    int best[3]={INT_MAX,INT_MAX,INT_MAX};
    for(int i=0;i<3;i++)for(int j:free21)best[i]=min(best[i],h[i][j]);
    if(base+best[0]+best[1]+best[2]+minW>=18*(cut+1))return;
    for(int m=0;m<7980;){
        if(base+h[0][cases[m].j]+best[1]+best[2]+minW>=18*(cut+1)){m+=380;continue;}
        int stop=m+380;
        for(;m<stop;m++){
            auto &q=cases[m];
            L gap=18*(cut+1)-base-h[0][q.j]-h[1][q.k]-h[2][q.l]-q.mean;
            if(gap<18*gapUnit)continue;
            L sigma=sd+q.sd;
            L v=(sigma*sigma+varUnit-1)/varUnit;
            int g=gap/(18*gapUnit);
            assert(g<2048&&v>0&&v<maxBin);
            freq[q.t][v][g]++;help++;
        }
    }
}
#ifdef HINGE_BOUND
void hinge(L,L,const Part&,const Part&,const Part&);
#endif
void enumerate(){
    // Mean of W and WW for the three-wing cycle, scaled by 420.
    L base=0;L f[6][24]={};
    auto fixed=[](int i){return i==2||i==0||i==8;};
    A24 w{};w[2]=0;w[8]=2;w[0]=8;
    for(int i=0;i<24;i++)for(int u=0;u<24;u++){
        if(fixed(i)?u!=w[i]:fixed(u))continue;
        int q=fixed(i)?420:20;
        base+=q*W[u][i];
        for(int c=0;c<6;c++)for(int a=0;a<24;a++)f[c][a]+=q*CW[c*24+u][a*24+i];
        for(int j=0;j<i;j++)for(int v=0;v<24;v++){
            if(u==v||(fixed(j)?v!=w[j]:fixed(v)))continue;
            base+=L(fixed(j)?q:(fixed(i)?20:1))*WW[wp[u][v]][wp[i][j]];
        }
    }
    for(auto &row:orbit){
        vector<int> ix[3];
        for(int i=0;i<24;i++)ix[row[i]].push_back(i);
        array<int,3> axes{0,1,2};
        do{
            Part a[3][70];
            L alone[3][70]={},cross[3][70][70]={};
            for(int g=0;g<3;g++){
                int n=0;
                for(int m=0;m<256;m++)if(popcount(unsigned(m))==4){
                    Part &e=a[g][n];
                    for(int i=0;i<8;i++){
                        int p=ix[g][i],b=2*axes[g]+(m>>i&1);e.c[i]=b;
                        alone[g][n]+=f[b][p];
                        for(int j=0;j<i;j++)e.own+=CC[cp[b][e.c[j]]][wp[p][ix[g][j]]];
                        for(int u=0;u<24;u++)for(int j=0;j<24;j++)e.f[u][j]+=CW[24*b+u][24*p+j];
                    }
                    n++;
                }
                assert(n==70);
            }
            for(int g=0;g<3;g++){
                int h=(g+1)%3;
                for(int i=0;i<70;i++)for(int j=0;j<70;j++)
                    for(int k=0;k<8;k++)for(int l=0;l<8;l++)
                        cross[g][i][j]+=CC[cp[a[g][i].c[k]][a[h][j].c[l]]][wp[ix[g][k]][ix[h][l]]];
            }
            for(int i=0;i<70;i++)for(int j=0;j<70;j++)for(int k=0;k<70;k++){
                auto &x=a[0][i];auto &y=a[1][j];auto &z=a[2][k];
                L cc=x.own+y.own+z.own+cross[0][i][j]+cross[1][j][k]+cross[2][k][i];
                L avg=base+420*cc+alone[0][i]+alone[1][j]+alone[2][k];
                minMean=min(minMean,avg);maxMean=max(maxMean,avg);mu21+=avg;ct++;
#ifdef HINGE_BOUND
                hinge(avg,cc,x,y,z);
#else
                if(avg<=420LL*prescreen){chosen++;process(cc,x,y,z);}
#endif
            }
        }while(next_permutation(axes.begin(),axes.end()));
    }
}
#ifndef HINGE_BOUND
int main(int argc,char**argv){
    if(argc>1)prescreen=stoi(argv[1]);
    prepare();
    assert(cin);
    for(int i=0;i<24;i++)if(i!=0&&i!=2&&i!=8){
        free21.push_back(i);
        if(i!=1&&i!=4&&i!=12)free18.push_back(i);
    }
    assert(free18.size()==18);
    for(int i:free18)assert(count_if(free18.begin(),free18.end(),[&](int j){return twin(i,j);})==1);
    for(int i:free21)for(int j:free21)for(int k:free21)if(i!=j&&j!=k&&i!=k)scenario(i,j,k);
    assert(cases.size()==7980);
    cerr<<"scenarios "<<minW<<" "<<maxW<<" "<<maxVar<<endl;

    enumerate();
    cout<<"means "<<ct<<" "<<minMean<<" "<<maxMean<<" "<<mu21<<"\n";
    cout<<"screen "<<prescreen<<" "<<chosen<<" "<<help<<"\n";
    assert(ct==98784000&&minMean>420LL*cut);
    I all=0;
    for(int t=6;t<=9;t++){
        L good=match(18,t)*factorial(9)*512;
        I count=0;
        L num=0;
        for(int v=1;v<maxBin;v++)for(int g=1;g<2048;g++)if(freq[t][v][g]){
            I square=L(g*gapUnit)*L(g*gapUnit);
            L var=ceiling(I(factorial(18))*v*varUnit,good);
            I lower=I(good)*square/(square+var);
            count+=lower*freq[t][v][g];num+=freq[t][v][g];
        }
        cout<<"block "<<t<<" "<<good<<" "<<num<<" "<<dec(count)<<"\n";
        all+=count;
    }
    cout<<"total "<<dec(all)<<"\n";
}
#endif
