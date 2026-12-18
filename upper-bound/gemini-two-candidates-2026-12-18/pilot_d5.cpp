#include "common_cube4.hpp"
#include <unordered_map>
#include <sys/resource.h>

static long get_peak_rss_kb() {
  struct rusage ru{};
  if (getrusage(RUSAGE_SELF, &ru) == 0) return ru.ru_maxrss;
  return -1;
}

struct SuffixKey {
  uint32_t a, b, c;
  uint8_t p;
  uint8_t rem;
  uint8_t prev_face;
  bool operator==(const SuffixKey& o) const {
    return a == o.a && b == o.b && c == o.c && p == o.p && rem == o.rem && prev_face == o.prev_face;
  }
};

struct SuffixKeyHash {
  size_t operator()(const SuffixKey& k) const {
    uint64_t h = uint64_t(k.a) * 0x9e3779b97f4a7c15ULL;
    h ^= uint64_t(k.b) * 0xbf58476d1ce4e5b9ULL;
    h ^= uint64_t(k.c) * 0x94d049bb133111ebULL;
    h ^= (uint64_t(k.p) << 16) | (uint64_t(k.rem) << 8) | uint64_t(k.prev_face);
    h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL; h ^= h >> 27;
    return size_t(h);
  }
};

struct SuffixEntry {
  uint32_t suffix_pb;
  std::array<int, 4> w4;
  uint8_t rot_id; // 0=none, 1=24,35, 2=18,29
  int code;
  Permutation ep_suffix;
};

struct WordEntry {
  std::string prefix;
  uint32_t cut;
  std::string rot;
  int code;
  std::array<int, 11> path;
  Permutation ep;
};

int main(int argc, char** argv) {
  std::string hub=argc>=7?argv[6]:"C05";
  std::cout << std::unitbuf;
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " <all_distances.nibble> [mode: all|freeze_and_reg|new_uncached|new_cached]\n";
    return 2;
  }
  const std::string dist_path = argv[1];
  const std::string mode = (argc >= 3) ? argv[2] : "all";

  // Lookup C05 from frozen.tsv
  uint64_t dense_tsv = 0;
  uint32_t a0 = 0, b0 = 0, c0 = 0;
  uint8_t p0 = 0;
  bool found = false;
  {
    std::ifstream fi("frozen.tsv");
    require(fi.is_open(), "frozen.tsv missing");
    std::string hdr; std::getline(fi, hdr);
    std::string id, tier, src; int dist, sh, cp; uint64_t dn; uint32_t ta, tb, tc;
    while (fi >> id >> tier >> dist >> src >> sh >> dn >> ta >> tb >> tc >> cp) {
      if (id == hub) {
        dense_tsv = dn; a0 = ta; b0 = tb; c0 = tc; p0 = uint8_t(cp);
        found = true; break;
      }
    }
  }
  require(found && hub.starts_with("NBX"), "hub not admitted");

  int fd = ::open(dist_path.c_str(), O_RDONLY);
  require(fd >= 0, "cannot open all_distances.nibble");
  struct stat st{};
  require(::fstat(fd, &st) == 0 && st.st_size == 3451246063ll, "table size mismatch");
  void* mm = ::mmap(nullptr, st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
  require(mm != MAP_FAILED, "mmap failed");
  const uint8_t* payload = static_cast<const uint8_t*>(mm) + sizeof(DistanceHeader);

  std::ifstream mf("model.txt");
  require(mf.is_open(), "model.txt missing");
  std::array<Permutation, 36> mv_cp_perm, mv_ep;
  std::array<ChunkTransform, 36> mv_cp;
  std::array<uint8_t, 36> mv_p{};
  for (int m = 0; m < 36; ++m) {
    for (int i = 0; i < 24; ++i) { int v; mf >> v; mv_cp_perm[m][i] = v; }
    mv_cp[m] = ChunkTransform(inv_perm(mv_cp_perm[m]));
    for (int i = 0; i < 24; ++i) {
      int v; mf >> v; mv_ep[m][i] = v;
      for (int k = 0; k < i; ++k) mv_p[m] ^= (mv_ep[m][k] > v);
    }
  }
  auto perms_cp = enumerate_symmetries();
  Permutation id_perm{}; for (int i = 0; i < 24; ++i) id_perm[i] = i;
  std::vector<ChunkTransform> tr_cp;
  for (int s = 0; s < 48; ++s) tr_cp.emplace_back(perms_cp[s]);
  AOrbitIndex a_idx(perms_cp, tr_cp);
  DenseFullOrbitIndex idx(tr_cp, a_idx);

  const uint64_t start_dense = idx.dense_id(a0, b0, c0, p0);
  require(start_dense == dense_tsv && get_dist(payload, start_dense) == 5, "C05 dense/dist mismatch");

  const std::set<int> valid_codes = {0, 18, 28, 46, 54, 56};
  const uint64_t MAX_TRANSITIONS = 200000000ULL;
  const double MAX_CPU_SECS = 120.0;


  // Partition the twelve layer generators by commutation, then verify all angles.
  auto commute=[&](int a,int b){
    return compose(mv_cp_perm[a],mv_cp_perm[b])==compose(mv_cp_perm[b],mv_cp_perm[a])&&
           compose(mv_ep[a],mv_ep[b])==compose(mv_ep[b],mv_ep[a]);
  };
  std::array<int,12> axis;axis.fill(-1);int naxis=0;
  for(int i=0;i<12;++i)if(axis[i]<0){
    int cnt=0;
    for(int j=0;j<12;++j)if(commute(3*i,3*j)){require(axis[j]<0,"overlapping axes");axis[j]=naxis;++cnt;}
    require(cnt==4,"axis not four layers");++naxis;
  }
  require(naxis==3,"not three axes");
  for(int i=0;i<36;++i)for(int j=0;j<36;++j)
    if(axis[i/3]==axis[j/3])require(commute(i,j),"axis action fails to commute");
  for(int i=0;i<12;++i){
    auto a=mv_cp_perm[3*i],e=mv_ep[3*i];
    auto a2=compose(a,a),e2=compose(e,e),a3=compose(a,a2),e3=compose(e,e2);
    require(a2==mv_cp_perm[3*i+1]&&a3==mv_cp_perm[3*i+2]&&compose(a,a3)==id_perm,"center powers");
    require(e2==mv_ep[3*i+1]&&e3==mv_ep[3*i+2]&&compose(e,e3)==id_perm,"wing powers");
  }
  std::cout<<"axis_of_layer";for(int x:axis)std::cout<<' '<<x;std::cout<<'\n';
#include "rotate27.inc"
  const bool sorted=k27||(argc>=5&&(std::string(argv[4])=="sorted"||std::string(argv[4])=="short"));
  require(!sorted || std::string(argv[3])=="full","fixed-prefix order is not invariant");
  auto allowed=[&](int f,int m){int g=m/3;return (!k27||m<27)&&(f<0||(f!=g&&(!sorted||axis[f]!=axis[g]||f<g)));};
  using U=uint32_t;using W=uint64_t;
#include "rel.inc"
  struct S{U a,b,c;uint8_t p;};
  struct Key{U a,b,c,q;bool operator==(const Key&)const=default;};
  struct Hash{size_t operator()(Key k)const{W x=(W(k.a)<<32)|k.b;x^=(W(k.c)|(W(k.q)<<32))*0x9e3779b97f4a7c15ull;x=(x^(x>>30))*0xbf58476d1ce4e5b9ull;x=(x^(x>>27))*0x94d049bb133111ebull;return x^(x>>31);}};
  struct Tail{U h,word;uint8_t rot;}; // first move in low six bits, remaining <=4
  struct Witness{std::array<int,11> w;uint8_t n,rot;};
  const auto step=[&](S x,int m){auto&t=mv_cp[m];return S{t(x.a),t(x.b),t(x.c),uint8_t(x.p^mv_p[m])};};
  const auto dist=[&](S x){return get_dist(payload,idx.dense_id(x.a,x.b,x.c,x.p));};
  std::vector<ChunkTransform> back; for(auto&e:mv_ep)back.emplace_back(e);
  const auto norm=[](U h){return std::min(h,kFull24^h);};
  auto terminal=[&](S x)->Tail{
    uint8_t rot=x.a==255?1:x.a==65280?2:0;
    std::array<int,2> rr=rot==1?std::array<int,2>{24,35}:std::array<int,2>{18,29};
    if(rot)for(int m:rr)x=step(x,m);
    if(x.a!=0xff0000||(x.b!=0xff&&x.b!=0xff00)||x.p||!valid_codes.count(2*relative_rank_fast(x.a,x.c,4)))return {0,0,0};
    U h=0xfff;if(rot)h=back[rr[0]](back[rr[1]](h));
    return {norm(h),0,rot};
  };
  require(argc>=4,"TABLE 0|4 branch|full");int k=std::stoi(argv[2]);require(k==0||k==4,"depth");
  std::string run=argv[3];require(run=="branch"||run=="full","mode");
  W probes=0,reuse=0,stored=0,visited=0;
  W limit=60000000;
  auto time0=std::chrono::steady_clock::now();
  bool stop=false;
  auto probe=[&](){++probes;if(probes>limit||((probes&4095)==0&&std::chrono::duration<double>(std::chrono::steady_clock::now()-time0).count()>80))stop=true;return !stop;};
  std::unordered_map<Key,std::vector<Tail>,Hash> cache;
  auto tail=[&](auto&& self,S x,int f,int r,int q,std::vector<Tail>& tmp)->const std::vector<Tail>&{
    if(!r){Tail t=terminal(x);if(t.h)tmp.push_back(t);return tmp;}
    Key key{x.a,x.b,x.c|(U(x.p)<<24)|(U(f)<<25)|(U(r)<<29),U(q)};
    auto it=cache.find(key);if(it!=cache.end()){++reuse;return it->second;}
    for(int m=0;m<36;++m)if(allowed(f,m)){int t=ac[q].nx[m];if(ac[t].bad){++denied;continue;}
      if(!probe())return tmp;
      S y=step(x,m);if(dist(y)>r-1)continue;
      std::vector<Tail> rest;
      for(Tail t:self(self,y,m/3,r-1,t,rest)){t.h=norm(back[m](t.h));t.word=t.word*64+m;tmp.push_back(t);}
      if(stop)return tmp;
    }
    std::sort(tmp.begin(),tmp.end(),[](auto a,auto b){return std::tie(a.h,a.word,a.rot)<std::tie(b.h,b.word,b.rot);});
    tmp.erase(std::unique(tmp.begin(),tmp.end(),[](auto a,auto b){return a.h==b.h;}),tmp.end());
    if(cache.size()<100000){stored+=tmp.size();return cache.emplace(key,std::move(tmp)).first->second;}
    return tmp;
  };
  S initial{a0,b0,c0,p0};
  std::map<U,Witness> cuts;
  std::array<int,11> word{};
  auto visit=[&](auto&& self,S x,int used,int f,int r,int q)->void{
    if(stop)return;
    if(r==k){
      ++visited;
      std::vector<Tail> tmp;
      const auto& z=tail(tail,x,f,r,q,tmp);if(stop)return;
      for(Tail t:z){
        for(int i=used-1;i>=0;--i)t.h=back[word[i]](t.h);
        t.h=norm(t.h);if(cuts.count(t.h))continue;
        Witness w{word,uint8_t(used+r),t.rot};
        for(int i=0;i<r;++i){w.w[used+i]=t.word%64;t.word/=64;}
        cuts.emplace(t.h,w);
      }
      return;
    }
    for(int m=0;m<36;++m)if(allowed(f,m)){int t=ac[q].nx[m];if(ac[t].bad){++denied;continue;}if(!probe())return;S y=step(x,m);if(dist(y)>r-1)continue;
      word[used]=m;self(self,y,used+1,m/3,r-1,t);if(stop)return;}
  };
  if(run=="branch"){
    int a=-1,b=-1;unsigned d=255;
    for(int m=0;m<36&&a<0;++m)for(int n=0;n<36;++n)if(m/3!=n/3){
      unsigned d2=dist(step(step(initial,m),n));if(d2<=8){a=m;b=n;d=d2;break;}
    }
    require(a>=0,"no branch");std::cout<<"frozen="<<a<<","<<b<<" d2="<<d<<'\n';
    word[0]=a;word[1]=b;visit(visit,step(step(initial,a),b),2,b/3,9,0);
  }else for(int len=5;len<=(argc>=6?std::stoi(argv[5]):11)&&!stop;++len){
    W prev=probes;size_t c0n=cuts.size();visit(visit,initial,0,-1,len,0);
    std::cout<<"length="<<len<<" status="<<(stop?"LIMIT":"COMPLETED")<<" new="<<cuts.size()-c0n<<" cumulative="<<cuts.size()<<" probes="<<probes-prev<<'\n';
  }
  std::cout<<hub<<" "<<run<<" depth="<<k<<" status="<<(stop?"LIMIT":"COMPLETED")<<" cuts="<<cuts.size()<<" probes="<<probes<<" cache_hits="<<reuse<<" cache_entries="<<cache.size()<<" stored="<<stored<<" frontier="<<visited<<" rewrites_pruned="<<denied<<" sweep_s="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-time0).count()<<'\n';
  std::ofstream o(hub+"_"+std::string(k27?"k27_":use_short?"short_":sorted?"sorted_":"raw_")+run+std::to_string(k)+".tsv"); o<<"cut\trotation\tword\n";
  for(auto&[h,w]:cuts){o<<h<<'\t'<<(w.rot==1?"24,35":w.rot==2?"18,29":"none")<<'\t';for(int j=0;j<w.n;++j)o<<(j?" ":"")<<w.w[j];o<<'\n';}
}
