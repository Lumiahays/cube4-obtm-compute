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
int required_parity=1; uint64_t skip_covered=0;
struct Thin {
 std::vector<W> holes; I base[4096],rl[4096],root[1024],pivot=0,edges[12];
 W todo,probes=0,branches=0,shapes=0,pcap,bcap;
 int mode;
 I fail_h=0;
 std::array<I,12> fail_pairs{};
 Thin(int lanes,W p,W b,int m):holes(2704156),todo((1ull<<lanes)-1),pcap(p),bcap(b),mode(m){
  I n[13]={},acc=0;
  for(I i=0;i<4096;i++)rl[i]=n[pc(i)]++;
  for(I i=0;i<4096;i++){base[i]=acc;acc+=n[12-pc(i)];}
  assert(acc==2704156);
 }
 I index(I h) const {return base[h>>12]+rl[h&4095];}
 W miss(I h) const {return holes[index(h)];}
 void take(int k,I f,W z){
  z&=todo;
  if(!z)return;
  std::array<I,12> pp{};
  for(int i=0;i<k;++i)pp[i]=edges[i];
  for(int i=k;i<12;++i){I r=lo(f);f^=r;I s=lo(f);f^=s;pp[i]=r|s;}
  assert(!f);
  int a[24]; I used=0;
  for(int i=0;i<12;++i){
     I u=pp[i]&root[0],v=pp[i]&~root[0];
     assert(pc(u)==1&&pc(v)==1&&!(pp[i]&used));used|=pp[i];
     a[i]=std::countr_zero(u);a[12+i]=std::countr_zero(v);
  }
  assert(used==F);int parity=0;
  for(int i=0;i<24;++i) for(int j=i+1;j<24;++j) parity^=a[i]>a[j];
  if(parity!=required_parity)return;
  if(fail_h==0){fail_h=root[0];fail_pairs=pp;}
  todo&=~z;
 }
 inline W extend(I flip,int b,W z){
  const int n=1<<b;
  for(int j=0;j<n;j++){
   int k=mode==0?j:mode==1?(n-1-j):((j&1)? n-1-j/2:j/2);
   I v=root[k]^flip;root[n+k]=v;
   z&=miss(v);++probes;if(probes>pcap)throw Limit{};
   if(!z)return 0;
  }
  return z;
 }
 void visit(int k,I free,int b,W z){
  if(!(z&=todo))return;
  const auto&s=seq[k];
  if(++branches>bcap)throw Limit{};
  if(!s.choices){take(k,free,z);return;}
  I u=dep(s.u,free);
  for(I q=dep(s.choices,free);q&&todo;q&=q-1){
   I e=u|lo(q),r=free^e;edges[k]=e;int d=b;
   W t=extend(e|pivot,d++,z&todo);
   for(int j=0;t&&j<s.ng;j++){I g=s.g[j];t=extend(dep(g,r)|((pc(g)&2)?pivot:0),d++,t);}
   if(t)visit(k+1,r,d,t);
  }
 }
 void shape(I o){
  if(!todo)return;
  ++shapes;if(std::getenv("SHAPE_LIMIT") && shapes>std::stoull(std::getenv("SHAPE_LIMIT")))throw Limit{};if(shapes<=skip_covered)return;plan(o,24,0);const auto &s=seq[0];
  for(I q=s.choices;q&&todo;q&=q-1){
   edges[0]=pivot=s.u|lo(q);I rem=F^pivot;
   for(I u:{o,o^pivot}){
    root[0]=u;int b=0;W z=miss(u)&todo;
    if(!z)continue;
    for(int j=0;z&&j<s.ng;j++){I g=s.g[j];z=extend(dep(g,rem)|((pc(g)&2)?pivot:0),b++,z);}
    if(z)visit(1,rem,b,z);
   }
  }
 }
 void walk(I o,int n,int h,int left_open){
  if(!todo)return;
  if(!left_open){shape(o);return;}
  if(mode==1){
   walk(o|(1u<<n),n+1,h+1,left_open-1);
   if(h)walk(o,n+1,h-1,left_open);
  }else{
   if(h)walk(o,n+1,h-1,left_open);
   walk(o|(1u<<n),n+1,h+1,left_open-1);
  }
 }
};
}
int main(int argc,char**argv){
 require(argc==7||argc==8,"MASKDIR INPUT PROBE_CAP BRANCH_CAP ORDER PARITY");
 if(argc==8)fact::skip_covered=std::stoull(argv[7]);
 fact::required_parity=std::stoi(argv[6]);require(fact::required_parity==0||fact::required_parity==1,"parity");
 uint64_t pcap=std::stoull(argv[3]),bcap=std::stoull(argv[4]);
 int mode=std::stoi(argv[5]);require(mode>=0&&mode<=2,"order");
 std::vector<uint32_t> masks;
 for(uint32_t h=0;h<(1u<<23);++h)if(std::popcount(h)==12)masks.push_back(h);
 require(masks.size()==kMaskUniverse,"mask universe");
 std::map<int,std::vector<uint32_t>> S;
 for(int c:{0,18,28,46,54,56,100,118,128,146,154,156,200,218,228,246,254,256,300,318,328,346,354,356,400,418,428,446,454,456,500,518,528,546,554,556}){
  std::ifstream g(std::string(argv[1])+"/good_masks_code"+std::to_string(c)+".txt");
  require(g.is_open(),"masks");std::string l;
  while(std::getline(g,l))if(!l.empty()&&l[0]!='#')S[c].push_back(std::stoul(l,nullptr,16));
 }
 std::ifstream in(argv[2]);require(in.is_open(),"plan");std::string id;int lanes,rows;
 while(in>>id>>lanes>>rows){
  require(lanes>=1&&lanes<=35&&rows>0,"record");
  fact::Thin J(lanes,pcap,bcap,mode);
  for(uint32_t h:masks)J.holes[J.index(h)]=J.holes[J.index(kFull24^h)]=J.todo;
  for(int i=0;i<rows;i++){
   int j,c;in>>j>>c;require(j>=0&&j<lanes&&S.count(c),"lane/code");
   Permutation e{};uint32_t bits=0;
   for(int z=0;z<24;z++){int v;in>>v;require(v>=0&&v<24,"wing");e[z]=v;bits|=1u<<v;}
   require(bits==kFull24,"not a wing permutation");
   ChunkTransform T(e);auto off=~(1ull<<j);
   for(auto h:S.at(c)){ h=T(h);J.holes[J.index(h)]&=off;J.holes[J.index(kFull24^h)]&=off;}
  }
  {std::ofstream f("trip_join/"+id+".hits"); for(uint32_t h:masks)if(!(J.holes[J.index(h)]&1))f<<h<<'\n';}
  bool limited=false;
  auto t=std::chrono::steady_clock::now();
  try{J.walk(0,0,0,12);}catch(const fact::Limit&){limited=true;}
  auto sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
  int removed=lanes-std::popcount(J.todo);
  std::cout<<id<<" "<<(!limited&&removed==0&&J.shapes==208012?"PASS":limited?"LIMIT":"INCOMPLETE")
   <<" lanes="<<lanes<<" removed="<<removed<<" shapes="<<J.shapes<<" probes="<<J.probes<<" branches="<<J.branches<<" sec="<<sec<<" order="<<mode;
  if(removed){std::cout<<" init="<<J.fail_h<<" pairs=";for(auto q:J.fail_pairs)std::cout<<q<<',';}
  std::cout<<std::endl;
 }
}
