#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <queue>
#include <sys/stat.h>
#include <mutex>
#include <thread>
#include <string>
#include <vector>

// A small, self-contained protein search engine.  The database is streamed so
// that very large input databases do not need to be resident in memory.

struct Seq { std::string id, s; };
struct Occ { uint32_t q, p; int next; };
struct Hit { int score, target; };
struct WorkerState {
  std::vector<uint32_t> stamp, seed_count, diag_count, first_qpos, first_tpos, best_fast;
  std::vector<int> candidates;
  uint32_t tag=0;
  explicit WorkerState(int n) : stamp(n,0), seed_count(n,0), diag_count(n,0),
    first_qpos(n,0), first_tpos(n,0), best_fast(n,0) { candidates.reserve(256); }
};

static const int ALPH = 20;
static const int KEYN = 3200000;
static const int KEEP = 4000;

static int aa[256];
static int seedK = 4;
static int mat[20][20] = {
  { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
  {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2, 0,-1,-3,-2,-3},
  {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-2, 0,-2,-4,-1, 1, 0,-4,-2,-3},
  {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-3,-1,-1,-4,-1, 0,-1,-4,-3,-3},
  { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-3,-1},
  {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
  {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-1, 1,-2,-3,-1, 0,-1,-3,-2,-2},
  { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-2,-2,-2,-2,-2, 0,-2,-2,-3,-3},
  {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
  {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
  {-1,-2,-2,-3,-1,-2,-1,-2,-3, 2, 5,-1, 2, 0,-3,-1,-1,-3,-1, 1},
  {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-1, 5,-1,-3,-1, 0,-1,-3,-2,-2},
  {-1,-1,-2,-1,-1, 0,-2,-2,-2, 1, 2,-1, 5,-1,-2,-1,-1,-1,-1, 1},
  {-2,-3,-4,-4,-2,-3,-3,-2,-1, 0, 0,-3,-1, 6,-4,-2,-2, 1, 3,-1},
  {-1,-2,-1,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
  { 1, 0, 1, 0,-1, 0, 0, 0,-1,-2,-1, 0,-1,-2,-1, 4, 1,-3,-2,-2},
  { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
  {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-3,-3,-1, 1,-4,-3,-2,11, 2,-3},
  {-2,-2,-2,-3,-3,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
  { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}
};

static bool read_record(std::istream &in, Seq &x) {
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line[0] == '>') {
      size_t a = 1, b = line.find_first_of(" \t\r", a);
      x.id = line.substr(a, b == std::string::npos ? b : b-a);
      x.s.clear();
      while (in.peek() != EOF) {
        int c = in.peek();
        if (c == '>') break;
        std::getline(in, line);
        for (char z : line) if (z > ' ') x.s.push_back((char)std::tolower((unsigned char)z));
      }
      return true;
    }
  }
  return false;
}

static int code(char c) { return (c >= 0 && c < 127) ? aa[(unsigned char)c] : -1; }

static int key_at(const std::string &s, int p) {
  int x = 0;
  for (int j=0; j<seedK; ++j) { int z=code(s[p+j]); if (z<0) return -1; x=x*20+z; }
  return x;
}

// Best gapless score in a short window around an exact seed.  Limiting the
// window is important: a random seed must not be allowed to borrow score from
// an unrelated region elsewhere on a long diagonal.
static int seed_window(const std::string &q, const std::string &t, int qp, int tp) {
  int qs = std::max(0, qp-24), ts = std::max(0, tp-24);
  int n = std::min(std::min(48, (int)q.size()-qs), (int)t.size()-ts), best=0, cur=0;
  for (int i=0; i<n; ++i) {
    int a=code(q[qs+i]), b=code(t[ts+i]);
    int v=(a<0||b<0) ? -4 : mat[a][b];
    cur=std::max(0,cur+v); best=std::max(best,cur);
  }
  return best;
}

static int local_align(const std::string &q, const std::string &t) {
  // Smith-Waterman with affine gaps, using two rows.  The substitution matrix
  // and penalties are conventional protein-search values.
  const int go=11, ge=1;
  const std::string *a=&q, *b=&t;
  if (a->size() < b->size()) std::swap(a,b);
  const int n=(int)a->size(), m=(int)b->size();
  std::vector<int> prev(m+1,0), cur(m+1,0), e(m+1,0);
  int best=0;
  for (int i=1; i<=n; ++i) {
    int f=0; cur[0]=0;
    int ca=code((*a)[i-1]);
    for (int j=1; j<=m; ++j) {
      int cb=code((*b)[j-1]);
      int sub=(ca<0||cb<0) ? -4 : mat[ca][cb];
      e[j]=std::max(prev[j]-go, e[j]-ge);
      f=std::max(cur[j-1]-go, f-ge);
      int h=std::max(0, std::max(prev[j-1]+sub, std::max(e[j],f)));
      cur[j]=h;
      if (h>best) best=h;
    }
    std::swap(prev,cur);
  }
  return best;
}

static int global_align(const std::string &q, const std::string &t) {
  const int go=11, ge=1, neg=-1000000000;
  const std::string *a=&q, *b=&t;
  if (a->size() < b->size()) std::swap(a,b);
  int n=(int)a->size(), m=(int)b->size();
  std::vector<int> prev(m+1,neg), cur(m+1,neg), e(m+1,neg);
  prev[0]=0;
  for (int j=1;j<=m;++j) prev[j]=-go-(j-1)*ge;
  for (int i=1;i<=n;++i) {
    cur[0]=-go-(i-1)*ge;
    int f=neg, ca=code((*a)[i-1]);
    for (int j=1;j<=m;++j) {
      int cb=code((*b)[j-1]);
      int sub=(ca<0||cb<0) ? -4 : mat[ca][cb];
      e[j]=std::max(prev[j]-go,e[j]-ge);
      f=std::max(cur[j-1]-go,f-ge);
      cur[j]=std::max(prev[j-1]+sub,std::max(e[j],f));
    }
    std::swap(prev,cur);
  }
  return prev[m];
}

struct HitLess { bool operator()(const Hit &a, const Hit &b) const { return a.score > b.score; } };

static void add_hit(std::vector<Hit> &v, Hit h) {
  if ((int)v.size() < KEEP) { v.push_back(h); std::push_heap(v.begin(),v.end(),HitLess()); return; }
  if (h.score > v.front().score) { std::pop_heap(v.begin(),v.end(),HitLess()); v.back()=h; std::push_heap(v.begin(),v.end(),HitLess()); }
}

int main(int argc, char **argv) {
  if (argc < 4) { std::fprintf(stderr,"usage: run queries db output [threads]\n"); return 2; }
  for (int i=0;i<256;++i) aa[i]=-1;
  const char *letters="arndcqeghilkmfpstwyv";
  for (int i=0;i<20;++i) aa[(unsigned char)letters[i]]=i;
  // Accept the common ambiguous residue as a break rather than inventing a
  // match.  This also makes malformed input harmless.

  std::ifstream qin(argv[1]);
  if (!qin) return 3;
  std::vector<Seq> qs; Seq x;
  while (read_record(qin,x)) qs.push_back(x);
  if (qs.empty()) return 3;
  const int nq=(int)qs.size();
  struct stat dbstat{};
  if (stat(argv[2], &dbstat)==0 && dbstat.st_size > 500000000LL) seedK=5;
  std::vector<int> head(KEYN,-1); std::vector<Occ> occ;
  size_t total=0;
  for (const auto &q:qs) total += q.s.size() >= seedK ? q.s.size()-seedK+1 : 0;
  occ.reserve(total);
  for (int qi=0; qi<nq; ++qi) {
    const std::string &s=qs[qi].s;
    for (int p=0; p+seedK <= (int)s.size(); ++p) {
      int k=key_at(s,p); if (k<0) continue;
      occ.push_back({(uint32_t)qi,(uint32_t)p,head[k]}); head[k]=(int)occ.size()-1;
    }
  }

  std::vector<std::vector<Hit>> best(nq);
  std::vector<std::mutex> qlock(nq), idlock(1);
  std::vector<uint32_t> idoff; idoff.reserve(1000000);
  std::string ids; ids.reserve(20000000);
  struct stat dbsize{}; if (stat(argv[2], &dbsize)!=0) return 3;
  const uint64_t fsize=(uint64_t)dbsize.st_size;
  int nth=1; if (argc>=5) { nth=std::atoi(argv[4]); if (nth<1) nth=1; if (nth>32) nth=32; }
  if (fsize < 1000000) nth=1;

  auto process = [&](const Seq &t, int serial, WorkerState &w) {
    uint32_t tag=++w.tag;
    if (tag==0) { std::fill(w.stamp.begin(),w.stamp.end(),0); tag=++w.tag; }
    w.candidates.clear();
    if ((int)t.s.size() >= seedK) {
      for (int p=0; p+seedK <= (int)t.s.size(); ++p) {
        int k=key_at(t.s,p); if (k<0) continue;
        for (int oi=head[k]; oi>=0; oi=occ[oi].next) {
          int qi=(int)occ[oi].q;
          if (w.stamp[qi]!=tag) {
            w.stamp[qi]=tag; w.seed_count[qi]=1; w.diag_count[qi]=1;
            w.first_qpos[qi]=occ[oi].p; w.first_tpos[qi]=p;
            w.best_fast[qi]=seed_window(qs[qi].s,t.s,(int)occ[oi].p,p); w.candidates.push_back(qi);
          } else {
            if (w.seed_count[qi] < 255) ++w.seed_count[qi];
            if (std::abs(((int)occ[oi].p-p)-((int)w.first_qpos[qi]-(int)w.first_tpos[qi])) <= 12 && w.diag_count[qi] < 255) ++w.diag_count[qi];
          }
        }
      }
    }
    for (int qi:w.candidates) {
      int fast=w.best_fast[qi];
      if (fast < 2) continue;
      int local=local_align(qs[qi].s,t.s);
      if (local < 13) continue;
      int global=global_align(qs[qi].s,t.s);
      std::lock_guard<std::mutex> guard(qlock[qi]);
      add_hit(best[qi],{global+4*local+2*fast,serial});
    }
  };

  auto worker = [&](int tid) {
    uint64_t begin=fsize*(uint64_t)tid/(uint64_t)nth;
    uint64_t end=fsize*(uint64_t)(tid+1)/(uint64_t)nth;
    std::ifstream din(argv[2]); if (!din) return;
    if (begin) din.seekg((std::streamoff)begin);
    WorkerState w(nq); Seq t;
    while (read_record(din,t)) {
      int serial;
      { std::lock_guard<std::mutex> guard(idlock[0]); serial=(int)idoff.size(); idoff.push_back((uint32_t)ids.size()); ids.append(t.id); ids.push_back('\0'); }
      process(t,serial,w);
      std::streamoff pos=din.tellg();
      if (tid+1<nth && pos>=0 && (uint64_t)pos>=end) break;
    }
  };
  std::vector<std::thread> workers;
  workers.reserve(nth);
  for (int i=0;i<nth;++i) workers.emplace_back(worker,i);
  for (auto &th:workers) th.join();
  std::ofstream out(argv[3]); if (!out) return 4;
  out.setf(std::ios::fmtflags(0), std::ios::floatfield);
  for (int qi=0; qi<nq; ++qi) {
    auto &v=best[qi];
    std::sort(v.begin(),v.end(),[](const Hit&a,const Hit&b){ return a.score>b.score; });
    for (const Hit &h:v) {
      const char *id=ids.data()+idoff[h.target];
      double bits=h.score/20.0;
      double ev = bits < -100.0 ? 1.0e30 : (bits > 1000.0 ? 0.0 : std::exp(-0.6931471805599453*bits));
      out << qs[qi].id << '\t' << id << '\t' << ev << '\t' << bits << '\n';
    }
  }
  return 0;
}
