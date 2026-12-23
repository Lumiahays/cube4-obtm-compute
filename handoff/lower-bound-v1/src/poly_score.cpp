// Export the original integer score for unremoved radius-35 hits or controls.
#define SCORE_NO_MAIN
#include "score_hits.cpp"
int main(int argc,char **argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    init();prepare();assert(argc==3);
    if(string(argv[1])=="reference"){
        rng.seed(stoull(argv[2]));
        for(int i=0;i<1000000;i++)cout<<random_score()<<"\n";
        return 0;
    }
    Perm start=id;
    int k=48;
    for(int x:{-3,-1,1,3})for(int y:{-3,-1,1,3})for(int z:{-3,-1,1,3})
        if((abs(x)==3)+(abs(y)==3)+(abs(z)==3)==1)
            start[k++]=48+(abs(x)==3?(x>0):abs(y)==3?2+(y>0):4+(z>0));
    assert(k==72);
    ifstream input(argv[1]),witness(argv[2]);assert(input&&witness);
    string line;getline(witness,line);
    int tr,d,j,seed,len,f,b,L,R,count;
    while(input>>tr>>d>>j>>seed>>len>>f>>b>>L>>R>>count){
        assert(tr==1&&line=="group "+to_string(d)+" "+to_string(j)+" "+to_string(count));
        vector<bool> removed(count);
        while(getline(witness,line)&&!line.starts_with("group "))removed.at(stoi(line))=true;
        if(d==35)cout<<j;
        for(int h=0;h<count;h++){
            string w;input>>w;assert(input);
            if(d!=35||removed[h])continue;
            Perm p=start;
            for(char ch:w)p=turn(p,ch-'a');
            for(int i=0;i<24;i++){wings[i]=p[24+i]-24;centres[i]=p[48+i]-48;}
            assert(wings[2]==0&&wings[8]==2&&wings[0]==8);
            cout<<" "<<score(wings,centres);
        }
        if(d==35)cout<<"\n";
    }
}
