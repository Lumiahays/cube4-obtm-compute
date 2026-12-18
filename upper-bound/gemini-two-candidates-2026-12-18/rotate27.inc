  const bool k27=argc>=5&&std::string(argv[4])=="k27";
  if(k27){
    using A=std::array<uint8_t,48>;
    A E{};std::array<A,36>M{};
    for(int i=0;i<24;++i){E[i]=E[i+24]=i;for(int m=0;m<36;++m){M[m][i]=mv_cp_perm[m][i];M[m][i+24]=mv_ep[m][i];}}
    auto after=[](const A&f,const A&g){A a{};for(int i=0;i<24;++i){a[i]=g[f[i]];a[24+i]=g[24+f[24+i]];}return a;};
    std::array<A,3> G{after(M[18],M[29]),after(M[21],M[32]),after(M[24],M[35])};
    std::vector<A> R{E};for(unsigned i=0;i<R.size();++i)for(const A&g:G){auto y=after(R[i],g);if(std::find(R.begin(),R.end(),y)==R.end())R.push_back(y);}
    require(R.size()==24,"proper rotation group");
    for(auto& r:R){auto it=std::find_if(R.begin(),R.end(),[&](A q){return after(r,q)==E;});assert(it!=R.end());
      for(auto& m:M){A y=after(after(r,m),*it);assert(std::find(M.begin(),M.end(),y)!=M.end());}}
    for(int m=27;m<36;++m){int hits=0;for(int a=18;a<27;++a)for(unsigned j=0;j<R.size();++j)if(after(M[a],R[j])==M[m]){
      ++hits;std::cout<<"OMIT "<<m<<" = "<<a<<" then proper_rot "<<j<<'\n';}
      assert(hits==1);
    }
  }
