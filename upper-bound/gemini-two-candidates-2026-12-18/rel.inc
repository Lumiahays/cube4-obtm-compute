  struct Node{std::array<int,36> nx;int f=0;bool bad=false;Node(){nx.fill(-1);}};
  std::vector<Node> ac(1);
  const bool use_short=argc>=5&&std::string(argv[4])=="short";
  if(use_short){
    using Action=std::array<uint8_t,48>;
    struct AHash{size_t operator()(const Action&a)const{size_t h=0x243f6a8885a308d3ull;for(int i=0;i<48;i+=8){uint64_t t;memcpy(&t,&a[i],8);h^=t+0x9e3779b97f4a7c15ull+(h<<6)+(h>>2);}return h;}};
    std::array<Action,36>M{};
    auto then=[](const Action&x,const Action&y){Action z{};for(int i=0;i<24;++i){z[i]=y[x[i]];z[24+i]=y[24+x[24+i]];}return z;};
    Action E{};for(int i=0;i<24;++i){E[i]=E[24+i]=i;for(int m=0;m<36;++m){M[m][i]=mv_cp_perm[m][i];M[m][24+i]=mv_ep[m][i];}}
    std::unordered_map<Action,uint32_t,AHash> seen;seen.reserve(1600000);seen[E]=0;
    std::map<std::string,std::string> rules;std::array<W,5> gen{},red{};
    std::array<int,4>w{};
    auto decode=[](uint32_t x){std::string s;while(x){s.push_back(char((x&63)-1));x>>=6;}std::reverse(s.begin(),s.end());return s;};
    auto rec=[&](auto&& self,Action x,int d,int n,int f,uint32_t code)->void{
      if(d==n){++gen[n];auto [it,ins]=seen.emplace(x,code);if(!ins){++red[n];rules.emplace(decode(code),decode(it->second));}return;}
      for(int m=0;m<36;++m)if(allowed(f,m)){w[d]=m;self(self,then(x,M[m]),d+1,n,m/3,(code<<6)|(m+1));}
    };
    for(int n=1;n<=4;++n)rec(rec,E,0,n,-1,0);
    std::ofstream out("rules.tsv");out<<"lhs\trhs\n";int compact=0;
    for(auto&[s,t]:rules){
      bool has=false;for(size_t i=0;i<s.size();++i)for(size_t n=1;n<s.size()&&i+n<=s.size();++n)has|=rules.count(s.substr(i,n));
      if(has)continue;
      Action a=E,b=E;for(int m:s)a=then(a,M[m]);for(int m:t)b=then(b,M[m]);assert((a==b&&std::pair{t.size(),t}<std::pair{s.size(),s}));
      auto emit=[&](auto&g){bool k=false;for(int m:g){if(k)out<<' ';out<<m;k=true;}};
      emit(s);out<<'\t';emit(t);out<<'\n';++compact;
      int node=0;for(int m:s){int q=ac[node].nx[m];if(q<0){q=ac.size();ac[node].nx[m]=q;ac.emplace_back();}node=q;}ac[node].bad=true;
    }
    std::queue<int> q;for(int m=0;m<36;++m){int&v=ac[0].nx[m];if(v<0)v=0;else q.push(v);}
    while(!q.empty()){int i=q.front();q.pop();int f=ac[i].f;ac[i].bad|=ac[f].bad;for(int m=0;m<36;++m){auto&v=ac[i].nx[m];if(v<0)v=ac[f].nx[m];else{ac[v].f=ac[f].nx[m];q.push(v);}}}
    for(int i=1;i<=4;++i)std::cout<<"RULES length="<<i<<" enumerated="<<gen[i]<<" repeated="<<red[i]<<'\n';
    std::cout<<"RULES compact="<<compact<<" DFA_states="<<ac.size()<<'\n';
  }else ac[0].nx.fill(0);
  W denied=0;
