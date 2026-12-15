#include <immintrin.h>
#include <bits/stdc++.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>
#include <vector>

namespace {
constexpr int kRawA = 735471, kAOrbits = 15582, kB = 6435, kC = 35;
constexpr uint32_t kTail = uint32_t{kB} * kC * 2, kFull24 = (1u << 24) - 1;
constexpr uint16_t kNoOrbit = 0xffffu;
constexpr uint32_t kMaskUniverse = 1352078;
constexpr size_t kWords = (kMaskUniverse + 63) / 64;
[[noreturn]] void fail(const std::string& m) { throw std::runtime_error(m); }
void require(bool c, const std::string& m) { if (!c) fail(m); }

struct DistanceHeader {
  char magic[16]{}; uint32_t version = 0, header_bytes = 0; uint64_t total_orbits = 0;
  uint32_t target_kind = 0, max_distance = 0; uint64_t seen_count = 0, payload_bytes = 0;
  uint64_t semantic_crc64 = 0, target_crc64 = 0, payload_crc64 = 0;
  std::array<uint64_t, 16> histogram{};
};
std::array<std::array<uint32_t, 25>, 25> make_choose() {
  std::array<std::array<uint32_t, 25>, 25> r{};
  for (int n = 0; n < 25; ++n) r[n][0] = r[n][n] = 1;
  for (int n = 1; n < 25; ++n) for (int k = 1; k <= n; ++k) r[n][k] = r[n - 1][k] + r[n - 1][k - 1];
  return r;
}
const auto kChoose = make_choose();
template <size_t Size>
void cycle4(std::array<uint8_t, Size>& v, int i, int j, int k, int l, int t) {
  uint8_t a = v[i], b = v[j], c = v[k], d = v[l];
  if (t == 0) { v[i] = d; v[j] = a; v[k] = b; v[l] = c; }
  else if (t == 1) { v[i] = c; v[j] = d; v[k] = a; v[l] = b; }
  else { v[i] = b; v[j] = c; v[k] = d; v[l] = a; }
}
void center_move(std::array<uint8_t, 24>& v, int m) {
  int t = m % 3;
  switch (m / 3) {
    case 0: cycle4(v,0,1,2,3,t); break; case 1: cycle4(v,16,17,18,19,t); break;
    case 2: cycle4(v,8,9,10,11,t); break; case 3: cycle4(v,4,5,6,7,t); break;
    case 4: cycle4(v,20,21,22,23,t); break; case 5: cycle4(v,12,13,14,15,t); break;
    case 6: cycle4(v,0,1,2,3,t); cycle4(v,8,20,12,16,t); cycle4(v,9,21,13,17,t); break;
    case 7: cycle4(v,16,17,18,19,t); cycle4(v,1,15,5,9,t); cycle4(v,2,12,6,10,t); break;
    case 8: cycle4(v,8,9,10,11,t); cycle4(v,2,19,4,21,t); cycle4(v,3,16,5,22,t); break;
    case 9: cycle4(v,4,5,6,7,t); cycle4(v,10,18,14,22,t); cycle4(v,11,19,15,23,t); break;
    case 10: cycle4(v,20,21,22,23,t); cycle4(v,0,8,4,14,t); cycle4(v,3,11,7,13,t); break;
    case 11: cycle4(v,12,13,14,15,t); cycle4(v,1,20,7,18,t); cycle4(v,0,23,6,17,t); break;
  }
}
void symmetry_generator(std::array<uint8_t, 24>& v, int g) {
  if (g == 0) { center_move(v, 19); center_move(v, 28); }
  else if (g == 1) { center_move(v, 21); center_move(v, 32); }
  else if (g == 2) {
    cycle4(v,0,3,1,2,1); cycle4(v,8,11,9,10,1); cycle4(v,4,7,5,6,1);
    cycle4(v,12,15,13,14,1); cycle4(v,16,19,21,22,1); cycle4(v,17,18,20,23,1);
  } else { center_move(v, 18); center_move(v, 29); center_move(v, 24); center_move(v, 35); }
}
using Permutation = std::array<uint8_t, 24>;
Permutation compose(const Permutation& a, const Permutation& b) {
  Permutation r{}; for (int i = 0; i < 24; ++i) r[i] = a[b[i]]; return r;
}
Permutation inv_perm(const Permutation& a) {
  Permutation r{}; for (int i = 0; i < 24; ++i) r[a[i]] = i; return r;
}
std::array<Permutation, 48> enumerate_symmetries() {
  std::array<Permutation, 48> r{}; Permutation cur{};
  for (int i = 0; i < 24; ++i) cur[i] = i;
  for (int s = 0; s < 48; ++s) {
    r[s] = cur; symmetry_generator(cur, 0);
    if (s % 2 == 1) symmetry_generator(cur, 1);
    if (s % 8 == 7) symmetry_generator(cur, 2);
    if (s % 16 == 15) symmetry_generator(cur, 3);
  }
  return r;
}
struct ChunkTransform {
  std::array<uint32_t, 4096> low{}, high{};
  ChunkTransform() = default;
  explicit ChunkTransform(const Permutation& p) {
    std::array<uint32_t, 24> img{};
    for (int i = 0; i < 24; ++i) img[p[i]] = 1u << i;
    for (uint32_t v = 1; v < 4096; ++v) {
      uint32_t bit = v & (~v + 1); int idx = std::countr_zero(bit);
      low[v] = low[v ^ bit] | img[idx]; high[v] = high[v ^ bit] | img[idx + 12];
    }
  }
  inline uint32_t operator()(uint32_t m) const { return low[m & 0xfffu] | high[(m >> 12) & 0xfffu]; }
};
inline uint32_t rank_mask(uint32_t m, int n, int k) {
  uint32_t r = 0; int rem = k;
  for (int p = n - 1; p >= 0; --p) if ((m >> p) & 1u) r += kChoose[p][rem--];
  return r;
}
uint32_t unrank_mask(uint32_t r, int n, int k) {
  uint32_t res = 0; int rem = k;
  for (int p = n - 1; p >= 0; --p) if (r >= kChoose[p][rem]) { r -= kChoose[p][rem--]; res |= 1u << p; }
  return res;
}
std::vector<int> selected_positions(uint32_t c) {
  std::vector<int> p; for (int i = 0; i < 24; ++i) if ((c >> i) & 1u) p.push_back(i); return p;
}
inline uint32_t relative_rank_fast(uint32_t container, uint32_t selected, int k) {
  int top = 31 - std::countl_zero(container);
  bool ref = (selected >> top) & 1u;
  uint32_t r = 0; int rem = k; uint32_t c = container ^ (1u << top); int idx = 2 * k - 2;
  while (c) {
    int pos = 31 - std::countl_zero(c); c ^= (1u << pos);
    if (bool((selected >> pos) & 1u) != ref) r += kChoose[idx][rem--];
    --idx;
  }
  return r;
}
uint32_t relative_unrank(uint32_t r, const std::vector<int>& pos, int k) {
  uint32_t sel = 0; int rem = k;
  for (int i = int(pos.size()) - 2; i >= 0; --i)
    if (r >= kChoose[i][rem]) { r -= kChoose[i][rem--]; sel |= 1u << pos[i]; }
  return sel;
}
struct AOrbitIndex {
  std::vector<uint32_t> masks_by_rank, representatives;
  std::vector<uint16_t> orbit_by_rank;
  std::vector<uint8_t> symmetry_to_rep, weights;
  std::array<uint8_t, 48> inverse{};
  std::array<std::array<uint8_t, 48>, 48> mul_table{};
  AOrbitIndex(const std::array<Permutation, 48>& perms, const std::vector<ChunkTransform>& tr)
      : masks_by_rank(kRawA), orbit_by_rank(kRawA, kNoOrbit), symmetry_to_rep(kRawA, 0xffu) {
    Permutation id{}; for (int i = 0; i < 24; ++i) id[i] = i;
    for (int l = 0; l < 48; ++l) {
      for (int r = 0; r < 48; ++r) {
        Permutation c = compose(perms[l], perms[r]);
        if (c == id) inverse[l] = r;
        int found = -1;
        for (int k = 0; k < 48; ++k) if (perms[k] == c) { found = k; break; }
        mul_table[l][r] = found;
      }
    }
    for (int r = 0; r < kRawA; ++r) masks_by_rank[r] = unrank_mask(r, 24, 8);
    std::array<uint32_t, 48> imgs{};
    for (int r = 0; r < kRawA; ++r) {
      if (orbit_by_rank[r] != kNoOrbit) continue;
      uint16_t orb = representatives.size();
      uint32_t rep = masks_by_rank[r];
      representatives.push_back(rep);
      for (int s = 0; s < 48; ++s) {
        uint32_t ir = rank_mask(tr[s](rep), 24, 8);
        imgs[s] = ir;
        if (orbit_by_rank[ir] == kNoOrbit) { orbit_by_rank[ir] = orb; symmetry_to_rep[ir] = inverse[s]; }
      }
      auto s2 = imgs; std::sort(s2.begin(), s2.end());
      weights.push_back(std::unique(s2.begin(), s2.end()) - s2.begin());
    }
  }
};
struct RankBitset {
  static constexpr size_t kW = 8;
  std::vector<uint64_t> words; std::vector<uint32_t> prefix; uint32_t count = 0;
  void initialize() { words.assign((kTail + 63) / 64, 0); }
  void set(uint32_t i) { words[i >> 6] |= uint64_t{1} << (i & 63); }
  void build_rank() {
    size_t sups = (words.size() + kW - 1) / kW; prefix.assign(sups + 1, 0); uint32_t run = 0;
    for (size_t s = 0; s < sups; ++s) {
      prefix[s] = run;
      for (size_t w = s * kW; w < std::min(words.size(), (s + 1) * kW); ++w) run += std::popcount(words[w]);
    }
    prefix[sups] = run; count = run;
  }
  inline uint32_t rank(uint32_t i) const {
    size_t wi = i >> 6, s = wi / kW; uint32_t res = prefix[s];
    for (size_t w = s * kW; w < wi; ++w) res += std::popcount(words[w]);
    unsigned off = i & 63; uint64_t below = off ? (uint64_t{1} << off) - 1 : 0;
    return res + std::popcount(words[wi] & below);
  }
  uint32_t select(uint32_t ordinal) const {
    auto next = std::upper_bound(prefix.begin(), prefix.end(), ordinal);
    size_t super = size_t(next - prefix.begin() - 1);
    uint32_t rem = ordinal - prefix[super];
    for (size_t wi = super * kW; wi < std::min(words.size(), (super + 1) * kW); ++wi) {
      uint64_t w = words[wi]; uint32_t bits = std::popcount(w);
      if (rem >= bits) { rem -= bits; continue; }
      while (rem--) w &= w - 1;
      return uint32_t(wi * 64 + std::countr_zero(w));
    }
    fail("select failed");
  }
};
struct TailAction { std::vector<uint16_t> b; std::array<uint8_t, kC> c{}; };
struct OrbitBlock {
  uint8_t a_weight = 0; std::vector<uint8_t> stabilizer; std::vector<TailAction> actions;
  RankBitset representatives; uint32_t orbit_count = 0; bool nontrivial = false;
  inline std::pair<uint32_t, uint8_t> canonical_tail_with_sym(uint32_t tail, uint8_t id_sym) const {
    if (!nontrivial) return {tail, id_sym};
    uint32_t p = tail & 1u, pair = tail >> 1, br = pair / kC, cr = pair % kC, best = ~0u;
    uint8_t best_sym = id_sym;
    for (size_t i = 0; i < actions.size(); ++i) {
      uint32_t val = uint32_t(actions[i].b[br]) * kC + actions[i].c[cr];
      if (val < best) { best = val; best_sym = stabilizer[i]; }
    }
    return {(best << 1) | p, best_sym};
  }
  inline uint32_t canonical_tail(uint32_t tail) const { return canonical_tail_with_sym(tail, 0).first; }
  inline uint32_t local_rank(uint32_t c) const { return nontrivial ? representatives.rank(c) : c; }
  inline uint32_t local_select(uint32_t l) const { return nontrivial ? representatives.select(l) : l; }
};
TailAction build_tail_action(uint32_t a, const ChunkTransform& tr) {
  auto out = selected_positions(kFull24 ^ a), in = selected_positions(a);
  TailAction act; act.b.resize(kB);
  for (int r = 0; r < kB; ++r) act.b[r] = relative_rank_fast(kFull24 ^ a, tr(relative_unrank(r, out, 8)), 8);
  for (int r = 0; r < kC; ++r) act.c[r] = relative_rank_fast(a, tr(relative_unrank(r, in, 4)), 4);
  return act;
}
struct DenseFullOrbitIndex {
  const std::vector<ChunkTransform>& transforms; const AOrbitIndex& a_index;
  std::vector<OrbitBlock> blocks; std::vector<uint64_t> offsets; uint64_t total_orbits = 0;
  uint8_t id_sym = 0;
  DenseFullOrbitIndex(const std::vector<ChunkTransform>& tr, const AOrbitIndex& idx)
      : transforms(tr), a_index(idx), blocks(kAOrbits), offsets(kAOrbits + 1, 0) {
    for (int o = 0; o < kAOrbits; ++o) {
      OrbitBlock& blk = blocks[o]; blk.a_weight = idx.weights[o];
      uint32_t a = idx.representatives[o];
      for (int s = 0; s < 48; ++s) if (tr[s](a) == a) blk.stabilizer.push_back(s);
      blk.nontrivial = blk.stabilizer.size() > 1;
      if (!blk.nontrivial) blk.orbit_count = kTail;
      else {
        blk.representatives.initialize();
        for (uint8_t s : blk.stabilizer) blk.actions.push_back(build_tail_action(a, tr[s]));
        for (uint32_t t = 0; t < kTail; ++t) if (blk.canonical_tail(t) == t) blk.representatives.set(t);
        blk.representatives.build_rank(); blk.orbit_count = blk.representatives.count;
      }
      offsets[o + 1] = offsets[o] + blk.orbit_count;
    }
    total_orbits = offsets.back();
  }
  std::pair<uint64_t, uint8_t> dense_id_with_sym(uint32_t a, uint32_t b, uint32_t c, uint8_t parity) const {
    uint32_t ar = rank_mask(a, 24, 8);
    uint16_t orb = a_index.orbit_by_rank[ar];
    uint8_t sym1 = a_index.symmetry_to_rep[ar];
    uint32_t an = a_index.representatives[orb];
    uint32_t bn = transforms[sym1](b), cn = transforms[sym1](c);
    uint32_t br = relative_rank_fast(kFull24 ^ an, bn, 8);
    uint32_t cr = relative_rank_fast(an, cn, 4);
    uint32_t tail = ((br * kC + cr) << 1) | parity;
    auto [ct, sym2] = blocks[orb].canonical_tail_with_sym(tail, id_sym);
    uint8_t g = blocks[orb].nontrivial ? a_index.mul_table[sym1][sym2] : sym1;
    return {offsets[orb] + blocks[orb].local_rank(ct), g};
  }
  uint64_t dense_id(uint32_t a, uint32_t b, uint32_t c, uint8_t parity) const { return dense_id_with_sym(a, b, c, parity).first; }
  struct State { uint32_t a, b, c; uint8_t p; };
  State representative(uint64_t dense) const {
    auto next = std::upper_bound(offsets.begin(), offsets.end(), dense);
    size_t orb = size_t(next - offsets.begin() - 1);
    uint32_t local = dense - offsets[orb];
    uint32_t tail = blocks[orb].local_select(local);
    uint32_t a = a_index.representatives[orb];
    uint8_t p = tail & 1u;
    uint32_t pair = tail >> 1, br = pair / kC, cr = pair % kC;
    uint32_t b = relative_unrank(br, selected_positions(kFull24 ^ a), 8);
    uint32_t c = relative_unrank(cr, selected_positions(a), 4);
    return {a, b, c, p};
  }
};
inline uint8_t get_dist(const uint8_t* payload, uint64_t dense) {
  uint8_t pk = payload[dense >> 1]; return (dense & 1) ? (pk >> 4) : (pk & 0xfu);
}

// Dyck exact matching checker (adapted from dyck.cpp) for up to 64 lanes at once
struct DyckChecker {
  std::vector<uint64_t> holes; // size 1<<24
  uint64_t ALL = 0, tested = 0;
  uint32_t pivot = 0;
  std::array<uint32_t, 2048> verts{};
  std::array<uint32_t, 11> clos{};
  std::array<uint32_t, 12> edge{};
  struct Unresolved { int lane; uint32_t init_h; std::array<uint32_t, 12> pairs; };
  std::vector<Unresolved> unresolved;

  DyckChecker() : holes(1u << 24, 0) {}

  void walk(int k, uint32_t opens, uint64_t active) {
    if (!active) return;
    if (k == 10) {
      uint32_t b = opens | clos[10];
      edge[11] = b;
      for (uint64_t w = active; w; w &= w - 1) {
        int j = std::countr_zero(w);
        unresolved.push_back({j, verts[0], edge});
      }
      tested &= ~active;
      return;
    }
    const uint32_t y = clos[k];
    for (uint32_t t = opens & (y - 1); t; t &= t - 1) {
      uint32_t x = t & (~t + 1);
      uint32_t flip = x | y | pivot;
      edge[k + 1] = x | y;
      uint64_t z = active & tested;
      int n = 1 << k;
      for (int i = 0; i < n && z; ++i) {
        uint32_t h = verts[i] ^ flip;
        verts[n + i] = h;
        z &= holes[h];
      }
      if (z) walk(k + 1, opens ^ x, z);
    }
  }

  void root(uint32_t free_m, uint32_t opens) {
    uint32_t rights = free_m ^ opens;
    int i = 0;
    for (; rights; rights &= rights - 1, ++i) {
      uint32_t y = rights & (~rights + 1);
      clos[i] = y;
      int h = std::popcount(opens & (y - 1)) - i;
      if (h < 1) return;
    }
    for (uint32_t q = pivot; q; q &= q - 1) {
      verts[0] = opens | (q & (~q + 1));
      walk(0, opens, holes[verts[0]] & tested);
    }
  }

  void choose(uint32_t free_m, uint32_t used, uint32_t rest, int left, int balance) {
    if (!left) { root(free_m, used); return; }
    if (std::popcount(rest) < left) return;
    uint32_t t = rest & (~rest + 1);
    choose(free_m, used | t, rest ^ t, left - 1, balance + 1);
    if (balance) choose(free_m, used, rest ^ t, left, balance - 1);
  }

  // Run check on num_lanes (<= 64). Returns bitmask of PASSING lanes!
  uint64_t check(int num_lanes) {
    ALL = (num_lanes == 64) ? ~0ULL : ((1ULL << num_lanes) - 1);
    tested = ALL;
    unresolved.clear();
    for (int j = 1; j < 24; ++j) {
      pivot = edge[0] = 1u | (1u << j);
      choose(kFull24 ^ pivot, 0, kFull24 ^ pivot, 11, 0);
      if (!tested) break;
    }
    return tested;
  }
};

struct EdgeRef { int m; uint64_t v; uint8_t g; };
struct CacheEntry { std::vector<uint64_t> bits; uint32_t uncov = kMaskUniverse; std::vector<EdgeRef> edges; };
}  // namespace


namespace fact {
using I=uint32_t;using W=uint64_t;using U=unsigned __int128;
constexpr I F=(1u<<24)-1;
constexpr W MASK=(1ull<<35)-1;
inline W lane(U x,int i){return W(x>>(35*i))&MASK;}
inline int pc(I x){return std::popcount(x);}
inline I lo(I x){return x&-x;}
inline I low(int n){return (1u<<n)-1;}
inline I dep(I x,I slots){return _pdep_u32(x,slots);}
inline I ext(I x,I slots){return _pext_u32(x,slots);}
struct Step{I u,choices,g[11];int ng;W ways;}seq[13];
struct Seg{int l,r;};
int segments(I o,int n,Seg*a){
 int l=0,b=0,c=0;
 for(int j=0;j<n;j++){
    b+=((o>>j)&1)?1:-1;assert(b>=0);
    if(!b){a[c++]={l,j+1};l=j+1;}
 }
 assert(l==n);return c;
}
W plan(I o,int n,int k){
 Seg a[12];int c=segments(o,n,a);
 auto& s=seq[k];s.ng=0;s.choices=0;s.ways=1;
 if(k&&2*c==n)return 1;
 int best=1000,L=0,R=0;I sub=0;
 for(int j=0;j<c;j++){
    auto [l,r]=a[j];if(k&&r-l==2)continue;
    I range=low(r)^low(l),x=o&range,y=range^x;
    I u=lo(y),v=1u<<(31-__builtin_clz(x));
    for(int i=0;i<2;i++){
        I h=i?v:u,t=i?(y&~(v-1)):(x&(u-1));
        I drop=h|lo(t);
        I next=ext(o,low(n)^drop);Seg tmp[12];int nc=segments(next,n-2,tmp);
        int cost=pc(t)*32-(nc-c+1);
        if(cost<best){
            best=cost;s.u=h;s.choices=t;sub=next;L=l;R=r;
        }
    }
 }
 assert(s.choices);
 for(I q=s.choices;q;q&=q-1){
    I rest=low(n)^s.u^lo(q);
    assert(ext(o,rest)==sub);
 }
 Seg parts[12];int m=segments(sub,n-2,parts);
 for(int i=0;i<m;i++){
    auto [l,r]=parts[i];
    if(!k ? i+1<m : (l>=L&&r<R-2))s.g[s.ng++]=low(r)^low(l);
 }
 W weight=plan(sub,n-2,k+1)*pc(s.choices);s.ways=weight;
 // Independent product-of-heights count.
 int h=0;W check=1;
 for(int j=0;j<n;j++)if(o>>j&1)h++;else check*=h--;
 assert(check==weight);return weight;
}

struct Limit{};
struct Joint {
 std::array<std::array<W,35>,35> pending{},initial{},baseline{};
 std::array<std::array<int,35>,3> count{};
 std::array<W,3> D11{};
 U enabled=0;
 std::vector<U> holes;
 I base[4096],rl[4096],root[1024],pivot=0,edges[12];
 W probes=0,branches=0,shapes=0,removed=0,probe_cap=0,branch_cap=0;
 int left=0; bool first=true;
 I fail_h=0;std::array<I,12> fail_pairs{};std::array<int,3> fail_combo{};
 Joint():holes(2704156){
  I n[13]={},acc=0;
  for(I i=0;i<4096;i++)rl[i]=n[pc(i)]++;
  for(I i=0;i<4096;i++){base[i]=acc;acc+=n[12-pc(i)];}
  assert(acc==2704156);
 }
 I index(I h)const{return base[h>>12]+rl[h&4095];}
 inline U miss(I h)const{return holes[index(h)];}
 void set_inputs(const std::array<std::array<int,35>,3>& dis, const std::array<W,3>& allowed){
  for(int i=0;i<3;i++)for(int j=0;j<35;j++)if(dis[i][j]==11)D11[i]|=1ull<<j;
  for(int a=0;a<35;a++)if(allowed[0]>>a&1)for(int b=0;b<35;b++)if(allowed[1]>>b&1){
   W M=allowed[2];if(dis[0][a]!=11&&dis[1][b]!=11)M&=D11[2];
   pending[a][b]=M;int n=std::popcount(M);left+=n;count[0][a]+=n;count[1][b]+=n;
   for(W m=M;m;m&=m-1)count[2][std::countr_zero(m)]++;
  }
  initial=pending;
  for(int i=0;i<3;i++)for(int j=0;j<35;j++)if(count[i][j])enabled|=U(1)<<(35*i+j);
 }
 inline bool nonempty(U z)const{
  W a=lane(z,0),b=lane(z,1),c=lane(z,2);
  return a&&b&&c&&((a&D11[0])||(b&D11[1])||(c&D11[2]));
 }
 inline bool can(U z)const{
  W a=lane(z,0),b=lane(z,1),c=lane(z,2);
  if(!(a&&b&&c))return false;
  if(!removed)return (a&D11[0])||(b&D11[1])||(c&D11[2]);
  for(;a;a&=a-1){auto& row=pending[std::countr_zero(a)];for(W y=b;y;y&=y-1)if(row[std::countr_zero(y)]&c)return true;}
  return false;
 }
 void take(int k,I free,U z){
  W M=lane(z,2);
  for(W x=lane(z,0);x;x&=x-1){
   int a=std::countr_zero(x);
   for(W y=lane(z,1);y;y&=y-1){
    int b=std::countr_zero(y);
    W v=pending[a][b]&M;
    if(!v)continue;
    if(first){
     first=false;fail_h=root[0];fail_combo={a,b,std::countr_zero(v)};
     for(int i=k;i<12;i++){I r=lo(free);free^=r;I s=lo(free);free^=s;edges[i]=r|s;}
     assert(free==0);std::copy_n(edges,12,fail_pairs.begin());
    }
    pending[a][b]^=v;int n=std::popcount(v);left-=n;removed+=n;
    if(!(count[0][a]-=n))enabled&=~(U(1)<<a);
    if(!(count[1][b]-=n))enabled&=~(U(1)<<(35+b));
    for(;v;v&=v-1){int i=std::countr_zero(v);if(!--count[2][i])enabled&=~(U(1)<<(70+i));}
   }
  }
 }
 inline U extend(I flip,int b,U z){
  const int n=1<<b;
  for(int j=0;j<n;j++){I v=root[j]^flip;root[n+j]=v;z&=miss(v);probes++;if(probe_cap&&probes>probe_cap)throw Limit{};if(!nonempty(z))return 0;}
  return z;
 }
 void visit(int k,I free,int b,U z){
  z&=enabled;if(!can(z))return;
  const auto&s=seq[k];++branches;if(branch_cap&&branches>branch_cap)throw Limit{};
  if(!s.choices){take(k,free,z);return;}
  I u=dep(s.u,free);
  for(I q=dep(s.choices,free);q&&left;q&=q-1){
   I e=u|lo(q),r=free^e;edges[k]=e;int d=b;
   U t=extend(e|pivot,d++,z&enabled);
   for(int j=0;t&&j<s.ng;j++){I g=s.g[j];t=extend(dep(g,r)|((pc(g)&2)?pivot:0),d++,t);}
   if(t)visit(k+1,r,d,t);
  }
 }
 void shape(I o){
  if(!left)return;
  ++shapes;plan(o,24,0);const auto &s=seq[0];
  for(I q=s.choices;q&&left;q&=q-1){
   edges[0]=pivot=s.u|lo(q);I rem=F^pivot;
   for(I u:{o,o^pivot}){
    root[0]=u;int b=0;U z=miss(u)&enabled;
    if(!nonempty(z))continue;
    for(int j=0;z&&j<s.ng;j++){I g=s.g[j];z=extend(dep(g,rem)|((pc(g)&2)?pivot:0),b++,z);}
    if(z)visit(1,rem,b,z);
   }
  }
 }
 void walk(I o,int n,int h,int left_open){
  if(!left)return;
  if(!left_open){shape(o);return;}
  if(h)walk(o,n+1,h-1,left_open);
  walk(o|(1u<<n),n+1,h+1,left_open-1);
 }
};
}
int main(int argc,char**argv) {
  std::ifstream mf("model.txt");
  require(mf.is_open(), "model.txt missing");
  std::array<Permutation, 36> mv_cp_perm, mv_ep;
  std::array<ChunkTransform, 36> mv_cp;
  std::array<uint8_t, 36> mv_p{};
  for (int m = 0; m < 36; ++m) {
    for (int i = 0; i < 24; ++i) { int v; mf >> v; mv_cp_perm[m][i] = v; }
    mv_cp[m] = ChunkTransform(inv_perm(mv_cp_perm[m])); // Stored tables are source-to-destination.
    for (int i = 0; i < 24; ++i) {
      int v; mf >> v; mv_ep[m][i] = v;
      for (int k = 0; k < i; ++k) mv_p[m] ^= (mv_ep[m][k] > v);
    }
  }
  auto perms_cp = enumerate_symmetries();
  Permutation id_perm{}; for (int i = 0; i < 24; ++i) id_perm[i] = i;
  auto sym_gen_ep = [&](Permutation& v, int g) {
    auto apply_mv = [&](int m) { v = compose(v, inv_perm(mv_ep[m])); };
    if (g == 0) { apply_mv(19); apply_mv(28); }
    else if (g == 1) { apply_mv(21); apply_mv(32); }
    else if (g == 3) { apply_mv(18); apply_mv(29); apply_mv(24); apply_mv(35); }
  };
  std::map<Permutation, int> cp_to_m, ep_to_m;
  for (int m = 0; m < 36; ++m) { cp_to_m[mv_cp_perm[m]] = m; ep_to_m[mv_ep[m]] = m; }
  Permutation mir_cp = id_perm; symmetry_generator(mir_cp, 2);
  std::array<int, 36> mir_conj_m{};
  for (int m = 0; m < 36; ++m) mir_conj_m[m] = cp_to_m.at(compose(mir_cp, compose(mv_cp_perm[m], mir_cp)));
  Permutation mir_ep = id_perm; std::array<bool, 24> used{};
  auto find_mir_ep = [&](auto& self, int slot) -> bool {
    if (slot == 24) {
      Permutation ime = inv_perm(mir_ep);
      for (int m = 0; m < 36; ++m) {
        auto it = ep_to_m.find(compose(mir_ep, compose(mv_ep[m], ime)));
        if (it == ep_to_m.end() || it->second != mir_conj_m[m]) return false;
      }
      return true;
    }
    for (int cand = 0; cand < 24; ++cand) {
      if (used[cand]) continue;
      bool ok = true;
      for (int m = 0; m < 36; ++m) if ((mv_ep[m][slot] == slot) != (mv_ep[mir_conj_m[m]][cand] == cand)) { ok = false; break; }
      if (!ok) continue;
      mir_ep[slot] = cand; used[cand] = true;
      if (self(self, slot + 1)) return true;
      used[cand] = false;
    }
    return false;
  };
  require(find_mir_ep(find_mir_ep, 0), "mir_ep");
  std::array<Permutation, 48> perms_ep{};
  {
    Permutation e = id_perm;
    for (int s = 0; s < 48; ++s) {
      perms_ep[s] = e; sym_gen_ep(e, 0);
      if (s % 2 == 1) sym_gen_ep(e, 1);
      if (s % 8 == 7) e = compose(e, mir_ep);
      if (s % 16 == 15) sym_gen_ep(e, 3);
    }
  }

  std::vector<uint32_t> mask_to_idx(1u << 23, kMaskUniverse);
  uint32_t idx_cnt = 0;
  for (uint32_t m = 0; m < (1u << 23); ++m) if (std::popcount(m) == 12) mask_to_idx[m] = idx_cnt++;
  std::vector<uint32_t> idx_to_mask(kMaskUniverse);
  for (uint32_t m = 0; m < (1u << 23); ++m) if (mask_to_idx[m] < kMaskUniverse) idx_to_mask[mask_to_idx[m]] = m;

  std::map<int, std::vector<uint32_t>> good_masks;
  for (int code : {0, 18, 28, 46, 54, 56}) {
    std::ifstream gf("masks/good_masks_code" + std::to_string(code) + ".txt");
    std::string line;
    require(gf.is_open(),"suffix table missing");
    while (std::getline(gf, line)) {
      if (line.empty() || line[0] == '#') continue;
      good_masks[code].push_back(std::stoul(line, nullptr, 16));
    }
  }

  require(argc==4,"usage: policy TABLE WORKLIST POLICY");
  int fd = open(argv[1], O_RDONLY); require(fd>=0,"table open failed");
  struct stat st {}; require(fstat(fd,&st)==0&&st.st_size==3451246063ll,"table size");
  void* mapped = mmap(nullptr, st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
  require(mapped!=MAP_FAILED,"distance mmap failed");
  const uint8_t* payload = static_cast<const uint8_t*>(mapped) + sizeof(DistanceHeader);

  std::vector<ChunkTransform> tr_cp;
  for (int s = 0; s < 48; ++s) tr_cp.emplace_back(perms_cp[s]);
  AOrbitIndex a_idx(perms_cp, tr_cp);
  DenseFullOrbitIndex idx(tr_cp, a_idx);

  std::function<void(const std::array<int,11>&,const Permutation&,int)> on_word;
  std::ofstream audit("path_witnesses.tsv");require(audit.is_open(),"witness output");
  std::string audit_group,audit_arm;
  auto log_word = [&](std::string_view k,uint32_t a,uint32_t b,uint32_t c,uint32_t p,int code,const auto& path,const auto& ep){
    audit<<k<<' '<<audit_group<<' '<<audit_arm<<' '<<a<<' '<<b<<' '<<c<<' '<<p<<' '<<code;
    for(auto m:path)audit<<' '<<m;
    for(auto x:ep)audit<<' '<<int(x);
    audit<<'\n';
  };

  // Old DFS word-library solver (directly in physical wing-slot numbering of (a, b, c, p), with replay check)
  const bool balanced_words=true;
  auto solve_dfs_phys = [&](uint32_t a, uint32_t b, uint32_t c, uint8_t p, int max_words,
                            std::vector<uint64_t>& out_bits, int& words_used, uint32_t& rem_uncov, uint64_t* lib_hash = nullptr) {
    uint64_t h = 14695981039346656037ULL;
    auto mix = [&](uint64_t v) { h ^= v; h *= 1099511628211ULL; };
    out_bits.assign(kWords, 0);
    rem_uncov = kMaskUniverse;
    words_used = 0;
    std::array<int, 11> path{};
    auto dfs = [&](auto& self, int depth, int rem, uint32_t ca, uint32_t cb, uint32_t cc, uint8_t cp, int prev_face) -> void {
      if (words_used >= max_words) return;
      if (rem == 0) {
        // Forward replay check of path[0..10] + rho
        Permutation ep = id_perm;
        uint32_t fa = a, fb = b, fc = c; uint8_t fp = p;
        for (int i = 0; i < 11; ++i) {
          fa = mv_cp[path[i]](fa); fb = mv_cp[path[i]](fb); fc = mv_cp[path[i]](fc);
          fp ^= mv_p[path[i]]; ep = compose(mv_ep[path[i]], ep);
        }
        require(fa == ca && fb == cb && fc == cc && fp == cp, "dfs forward mismatch");
        int block = (fa == 0xffu) ? 0 : (fa == 0xff00u) ? 1 : (fa == 0xff0000u) ? 2 : -1;
        require(block >= 0, "bad block");
        if (block == 0) for (int rm : {24, 35}) { fa = mv_cp[rm](fa); fb = mv_cp[rm](fb); fc = mv_cp[rm](fc); fp ^= mv_p[rm]; ep = compose(mv_ep[rm], ep); }
        else if (block == 1) for (int rm : {18, 29}) { fa = mv_cp[rm](fa); fb = mv_cp[rm](fb); fc = mv_cp[rm](fc); fp ^= mv_p[rm]; ep = compose(mv_ep[rm], ep); }
        require(fa == 0xff0000u && fp == 0 && (fb==255||fb==65280), "finish norm failed");
        int code = 2 * int(relative_rank_fast(0xff0000u, fc, 4));
        if (!good_masks.count(code)) return;
        ChunkTransform inv_ep(ep); // ChunkTransform(ep) applies ep^-1!
        ++words_used;
        for (int i = 0; i < 11; ++i) mix(uint64_t(path[i]) + 1);
        mix(0xff);
        log_word("SEED",a,b,c,p,code,path,ep);
        if(on_word){on_word(path,ep,block);return;}
        for (uint32_t gm : good_masks[code]) {
          uint32_t pb = inv_ep(gm);
          uint32_t midx = mask_to_idx[std::min(pb, kFull24 ^ pb)];
          uint64_t& w = out_bits[midx >> 6]; uint64_t bit = uint64_t{1} << (midx & 63);
          if (!(w & bit)) { w |= bit; --rem_uncov; }
        }
        return;
      }
      for (int m = 0; m < 36; ++m) {
        if (m / 3 == prev_face) continue;
        uint32_t na = mv_cp[m](ca), nb = mv_cp[m](cb), nc = mv_cp[m](cc);
        uint8_t np = cp ^ mv_p[m];
        if (get_dist(payload, idx.dense_id(na, nb, nc, np)) == rem - 1) {
          path[depth] = m;
          self(self, depth + 1, rem - 1, na, nb, nc, np, m / 3);
          if (words_used >= max_words) return;
        }
      }
    };
    if(!balanced_words) dfs(dfs, 0, 11, a, b, c, p, -1);
    else {
      struct Start{int m;uint32_t a,b,c;uint8_t p;};std::vector<Start> starts;
      for(int m=0;m<36;m++){
       uint32_t na=mv_cp[m](a),nb=mv_cp[m](b),nc=mv_cp[m](c);uint8_t np=p^mv_p[m];
       if(get_dist(payload,idx.dense_id(na,nb,nc,np))==10)starts.push_back({m,na,nb,nc,np});
      }
      require(!starts.empty(),"distance-11 input has no first edge");
      int total=max_words,N=starts.size();
      for(int j=0;j<N;j++){
        auto z=starts[j];int allowance=total/N+(j<total%N);
        if(!allowance)continue;
        max_words=words_used+allowance;path[0]=z.m;
        dfs(dfs,1,10,z.a,z.b,z.c,z.p,z.m/3);
      }
      require(words_used<=total,"balanced cap exceeds budget");
    }
    if (lib_hash) *lib_hash = h;
  };


  auto verify_missed_P = [&](const std::array<std::vector<uint64_t>, 3>& bits, uint32_t init_h, const std::array<uint32_t, 12>& pairs) -> int {
    int hits = 0;
    for (int mask = 0; mask < (1 << 11); ++mask) {
      uint32_t h = init_h;
      for (int k = 0; k < 11; ++k) if ((mask >> k) & 1) h ^= (pairs[k + 1] | pairs[0]);
      uint32_t midx = mask_to_idx[std::min(h, kFull24 ^ h)];
      for (int ax = 0; ax < 3; ++ax) if ((bits[ax][midx >> 6] >> (midx & 63)) & 1ULL) ++hits;
    }
    return hits;
  };

  // DAG solver (positive control), pulling back from rep(u) to physical (a, b, c, p) via perms_ep[g0]
  struct DagCache {
    std::unordered_map<uint64_t, CacheEntry> pinned;
    std::unordered_map<uint64_t, std::pair<CacheEntry, std::list<uint64_t>::iterator>> lru_map;
    std::list<uint64_t> lru_list;
    size_t max_lru = 10000;
    void clear() { pinned.clear(); lru_map.clear(); lru_list.clear(); }
    const CacheEntry* find(uint64_t u) {
      auto it1 = pinned.find(u); if (it1 != pinned.end()) return &it1->second;
      auto it2 = lru_map.find(u);
      if (it2 != lru_map.end()) { lru_list.splice(lru_list.begin(), lru_list, it2->second.second); return &it2->second.first; }
      return nullptr;
    }
    const CacheEntry& insert(uint64_t u, uint8_t dist, CacheEntry&& e) {
      if (dist <= 4) return pinned.emplace(u, std::move(e)).first->second;
      auto it = lru_map.find(u);
      if (it != lru_map.end()) { it->second.first = std::move(e); lru_list.splice(lru_list.begin(), lru_list, it->second.second); return it->second.first; }
      if (lru_map.size() >= max_lru) { uint64_t old = lru_list.back(); lru_list.pop_back(); lru_map.erase(old); }
      lru_list.push_front(u);
      return lru_map.emplace(u, std::make_pair(std::move(e), lru_list.begin())).first->second.first;
    }
  };
  DagCache cache;
  auto solve_dag_phys = [&](uint32_t a, uint32_t b, uint32_t c, uint8_t p, std::vector<uint64_t>& out_bits, uint32_t& out_uncov) {
    auto solve_node = [&](auto& self, uint64_t u) -> const CacheEntry* {
      if (const CacheEntry* hit = cache.find(u)) return hit;
      uint8_t dist = get_dist(payload, u);
      auto rep = idx.representative(u);
      CacheEntry entry; entry.bits.assign(kWords, 0);
      if (dist == 0) {
        if (rep.p == 0) {
          int block = (rep.a == 0xffu) ? 0 : (rep.a == 0xff00u) ? 1 : (rep.a == 0xff0000u) ? 2 : -1;
          Permutation ep = id_perm; uint32_t fc = rep.c;
          if (block == 0) for (int rm : {24, 35}) { fc = mv_cp[rm](fc); ep = compose(mv_ep[rm], ep); }
          else if (block == 1) for (int rm : {18, 29}) { fc = mv_cp[rm](fc); ep = compose(mv_ep[rm], ep); }
          int code = 2 * int(relative_rank_fast(0xff0000u, fc, 4));
          if (good_masks.count(code)) {
            ChunkTransform inv_ep(ep);
            for (uint32_t gm : good_masks[code]) {
              uint32_t pb = inv_ep(gm);
              uint32_t midx = mask_to_idx[std::min(pb, kFull24 ^ pb)];
              uint64_t& w = entry.bits[midx >> 6]; uint64_t bit = uint64_t{1} << (midx & 63);
              if (!(w & bit)) { w |= bit; --entry.uncov; }
            }
          }
        }
        return &cache.insert(u, dist, std::move(entry));
      }
      std::vector<EdgeRef> cands;
      for (int m = 0; m < 36; ++m) {
        uint32_t na = mv_cp[m](rep.a), nb = mv_cp[m](rep.b), nc = mv_cp[m](rep.c);
        uint8_t np = rep.p ^ mv_p[m];
        auto [v, g] = idx.dense_id_with_sym(na, nb, nc, np);
        if (get_dist(payload, v) == dist - 1) cands.push_back({m, v, g});
      }
      std::stable_sort(cands.begin(), cands.end(), [&](const EdgeRef& e1, const EdgeRef& e2) {
        return (cache.pinned.count(e1.v) || cache.lru_map.count(e1.v)) > (cache.pinned.count(e2.v) || cache.lru_map.count(e2.v));
      });
      for (const auto& er : cands) {
        if (entry.uncov <= 1023) break;
        const CacheEntry* child = self(self, er.v);
        ChunkTransform edge_inv(compose(inv_perm(perms_ep[er.g]), mv_ep[er.m]));
        const auto& cbits = child->bits;
        for (uint32_t wi = 0; wi < kWords; ++wi) {
          uint64_t w = cbits[wi];
          while (w) {
            unsigned bit = std::countr_zero(w); w &= w - 1;
            uint32_t pb = edge_inv(idx_to_mask[wi * 64 + bit]);
            uint32_t midx = mask_to_idx[std::min(pb, kFull24 ^ pb)];
            uint64_t& dst = entry.bits[midx >> 6]; uint64_t dbit = uint64_t{1} << (midx & 63);
            if (!(dst & dbit)) { dst |= dbit; --entry.uncov; }
          }
        }
      }
      return &cache.insert(u, dist, std::move(entry));
    };
    auto [u0, g0] = idx.dense_id_with_sym(a, b, c, p);
    const CacheEntry* res = solve_node(solve_node, u0);
    out_bits.assign(kWords, 0);
    out_uncov = kMaskUniverse;
    ChunkTransform phys_inv(perms_ep[g0]); // maps rep(u0) -> physical
    for (uint32_t wi = 0; wi < kWords; ++wi) {
      uint64_t w = res->bits[wi];
      while (w) {
        unsigned bit = std::countr_zero(w); w &= w - 1;
        uint32_t pb = phys_inv(idx_to_mask[wi * 64 + bit]);
        uint32_t midx = mask_to_idx[std::min(pb, kFull24 ^ pb)];
        uint64_t& dst = out_bits[midx >> 6]; uint64_t dbit = uint64_t{1} << (midx & 63);
        if (!(dst & dbit)) { dst |= dbit; --out_uncov; }
      }
    }
  };

  std::string policy=argv[3];require(policy=="16"||policy=="32"||policy=="64","policy");
  std::ifstream input(argv[2]);require(input.is_open(),"worklist");
  const int expected[6]={42942,43712,40386,79482,40386,43712};int ec=0;
  for(auto& v:good_masks)require(v.second.size()==size_t(expected[ec++]),"suffix count");
  auto sec=[](auto t){return double(std::clock()-t)/CLOCKS_PER_SEC;};
  std::string name,kind;
  uint32_t a,b,d,p;
  int planned;
  std::cout<<"INPUT_INDEX_READY cpu="<<double(std::clock())/CLOCKS_PER_SEC<<std::endl;
  while(input>>name>>kind>>a>>b>>d>>p>>planned){
   const auto total_start=std::clock();
   require((a|b|d)==kFull24&&!(a&b)&&!(a&d)&&!(b&d)&&p<=1,"group masks");
   std::array<uint32_t,3>X{a,b,d},Y{b,a,a};
   std::array<std::array<int,35>,3> ds{};
   std::array<std::array<uint32_t,35>,3> C{};
   std::array<uint64_t,3> allowed{};
   std::array<int,3> n11{},n12{};
   for(int ax=0;ax<3;ax++) for(int j=0;j<35;j++){
     uint32_t c=C[ax][j]=relative_unrank(j,selected_positions(X[ax]),4);
     int x=ds[ax][j]=get_dist(payload,idx.dense_id(X[ax],Y[ax],c,p));
     if(x>=11)allowed[ax]|=1ull<<j;
     n11[ax]+=x==11;n12[ax]+=x==12;
   }
   int N=(n11[0]+n12[0])*(n11[1]+n12[1])*(n11[2]+n12[2])-n12[0]*n12[1]*n12[2];
   require(N==planned&&N>0,"expected distance-11 count");
   std::vector<int> elig;
   for(int i=0;i<3;i++)if(!n12[i]&&n11[i])elig.push_back(i);
   std::stable_sort(elig.begin(),elig.end(),[&](int i,int j){return n11[i]<n11[j];});
   std::cout<<name<<" INPUT "<<kind<<" sub11="<<N<<" d11="<<n11[0]<<','<<n11[1]<<','<<n11[2]<<" d12="<<n12[0]<<','<<n12[1]<<','<<n12[2]<<" eligible="<<elig.size()<<std::endl;
   if(elig.empty()){std::cout<<name<<" CONTROL UNSUPPORTED_AXIS"<<std::endl;continue;}
   int ax=elig[0],cap=std::stoi(policy);
   std::array<std::vector<uint64_t>,35> control;
   for(bool pool:{false,true}){
    auto start=std::clock();
    std::string tag=pool?"pooled":"base";
    audit_group=name;audit_arm=tag;
    int words=0,dispatches=0;
    using Bits=std::vector<uint64_t>;
    std::array<Bits,35> G{};
    std::array<std::set<std::pair<int,Permutation>>,35> transfers;
    std::set<std::array<int,11>> seen;
    std::set<uint64_t> charts;
    for(int l=0;l<35;l++)if(ds[ax][l]==11)G[l].assign(kWords,0);
    if(pool) on_word=[&](const std::array<int,11>& path,const Permutation& ep,int block){
      if(!seen.insert(path).second)return;
      std::array<uint32_t,35> f=C[ax];
      auto apply=[&](int m){for(int l=0;l<35;l++)if(ds[ax][l]==11)f[l]=mv_cp[m](f[l]);};
      for(int m:path)apply(m);
      if(block==0)for(int m:{24,35})apply(m);
      if(block==1)for(int m:{18,29})apply(m);
      int n=0;uint64_t chart=0;
      ChunkTransform inv_ep(ep);
      for(int l=0;l<35;l++)if(ds[ax][l]==11){
        require((f[l]&0xff0000u)==f[l]&&std::popcount(f[l])==4,"split replay");
        int code=2*int(relative_rank_fast(0xff0000u,f[l],4));
        auto it=good_masks.find(code);
        if(it==good_masks.end())continue;
        ++n;chart|=1ull<<l;
        if(!transfers[l].insert({code,ep}).second)continue;
        dispatches++;
        log_word("DISPATCH",X[ax],Y[ax],C[ax][l],p,code,path,ep);
        for(auto mask:it->second){
          auto h=inv_ep(mask);auto j=mask_to_idx[std::min(h,kFull24^h)];
          G[l][j>>6]|=1ull<<(j&63);
        }
      }
      require(n>=1&&n<=6,"center dispatch bound");
      charts.insert(chart);
    };
    for(int l=0;l<35;l++)if(ds[ax][l]==11){
      int w=0;uint32_t unc=0;Bits tmp;
      solve_dfs_phys(X[ax],Y[ax],C[ax][l],p,cap,tmp,w,unc);
      words+=w;
      if(!pool){G[l]=std::move(tmp);dispatches+=w;}
    }
    on_word={};
    if(!pool)control=G;
    else for(int l=0;l<35;l++)if(!G[l].empty())
      for(size_t j=0;j<kWords;j++)require(!(control[l][j]&~G[l][j]),"baseline not included");
    uint32_t worst=0;uint64_t all_holes=0;
    for(auto& b:G)if(!b.empty()){
      uint32_t covered=0;for(auto x:b)covered+=std::popcount(x);
      uint32_t holes=kMaskUniverse-covered;
      worst=std::max(worst,holes);all_holes+=holes;
    }
    std::cout<<name<<" FAMILY "<<tag<<" cap="<<cap<<" lanes="<<n11[ax]<<" worst_holes="<<worst<<" total_holes="<<all_holes<<std::endl;
    auto checking=std::clock();
    fact::Joint J;J.set_inputs(ds,allowed);
    J.probe_cap=450000000;J.branch_cap=22000000;
    for(uint32_t ix=0;ix<kMaskUniverse;ix++){
     uint32_t h=idx_to_mask[ix];J.holes[J.index(h)]=J.holes[J.index(kFull24^h)]=J.enabled;
    }
    for(int j=0;j<35;j++)if(!G[j].empty()){
      auto& bits=G[j];auto inv=~(fact::U(1)<<(35*ax+j));
      for(size_t z=0;z<bits.size();z++)for(uint64_t w=bits[z];w;w&=w-1){
       uint32_t i=z*64+std::countr_zero(w);require(i<kMaskUniverse,"outside cut index");
       uint32_t h=idx_to_mask[i];
       J.holes[J.index(h)]&=inv;J.holes[J.index(kFull24^h)]&=inv;
      }
    }
    audit.flush();
    bool limited=false;
    try{J.walk(0,0,0,12);}catch(const fact::Limit&){limited=true;}
    bool pass=!limited&&J.left==N&&J.shapes==208012;
    const char* r=limited?"LIMIT":pass?"PASS":"INCOMPLETE";
    if(!limited&&J.left>0)assert(J.shapes==208012);
    std::cout<<name<<" ATTEMPT "<<tag<<" "<<r<<" N="<<N<<" removed="<<J.removed<<" shapes="<<J.shapes<<" branches="<<J.branches<<" probes="<<J.probes<<" new_words="<<words<<" dispatches="<<dispatches<<" charts="<<charts.size()<<" distinct_words="<<seen.size()<<" word_cpu="<<double(checking-start)/CLOCKS_PER_SEC<<" total_cpu="<<sec(start)<<std::endl;
   }
 }
}
