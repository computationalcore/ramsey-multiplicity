// SPDX-License-Identifier: MIT
//
// Exact value of
//   v_T(w) = 2^(M-1) * N^(-T) * s^(-M) * sum over X_1..X_T in F_2^n of
//            [ prod_{i<j} w(X_i+X_j) + prod_{i<j} (s - w(X_i+X_j)) ],
// N = 2^n, M = T(T-1)/2, for a table w of integers 0..s.
//
// The program writes J mod p for several primes p, where J is the sum above
// with X_1 = 0. combine.py turns the remainders into the fraction.
//
// Method (see METHOD.md). A label is X = (u,z), u the lowest k bits. For fixed
// second halves z_1..z_T the sum over u_1..u_T is, by Fourier inversion on F_2^k,
// a sum over the "flows": a choice of one frequency a_e on every pair e with
// XOR zero at every vertex. The z-lists are taken up to translation, order and
// the linear maps given with -m, each of which is checked on the whole table.
//
// Integers only. No floating point anywhere.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unistd.h>
#include <set>
#include <string>
#include <thread>
#include <vector>

using u8 = uint8_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i64 = int64_t;
using u128 = unsigned __int128;

constexpr int TMAX = 8;
constexpr int EMAX = TMAX * (TMAX - 1) / 2;
constexpr int KERNEL_MAX = 32;

[[noreturn]] static void die(const std::string& msg) {
  std::fprintf(stderr, "error: %s\n", msg.c_str());
  std::exit(2);
}

static std::vector<u64> read_numbers(const char* path) {
  std::FILE* f = std::fopen(path, "r");
  if (!f) die(std::string("cannot open ") + path);
  std::vector<u64> out;
  u64 cur = 0;
  bool in = false;
  for (int c = std::fgetc(f); c != EOF; c = std::fgetc(f)) {
    if (c >= '0' && c <= '9') {
      if (cur > (u64(1) << 50)) die("number too large");
      cur = cur * 10 + u64(c - '0');
      in = true;
    } else if (c == ' ' || c == '\n' || c == '\r' || c == '\t') {
      if (in) out.push_back(cur);
      cur = 0;
      in = false;
    } else {
      die(std::string("unexpected character in ") + path);
    }
  }
  if (in) out.push_back(cur);
  std::fclose(f);
  return out;
}

// ---------------------------------------------------------------- symmetries

struct Problem {
  int n = 0, k = 0, T = 0, M = 0;
  u64 s = 0;
  std::vector<u64> w;
  int zsize = 1;
  std::vector<std::vector<u8>> group;  // permutations of Z, identity included
};

static u32 apply_map(const std::vector<u32>& images, u32 x) {
  u32 y = 0;
  for (size_t b = 0; b < images.size(); ++b)
    if (x >> b & 1) y ^= images[b];
  return y;
}

// Checks every map on every entry and builds the group it induces on Z = G/U.
static void build_group(Problem& P, const std::vector<std::vector<u32>>& maps) {
  const u32 N = u32(1) << P.n;
  std::vector<std::vector<u8>> gens;
  for (size_t m = 0; m < maps.size(); ++m) {
    const auto& img = maps[m];
    for (u32 v : img)
      if (v >= N) die("map image out of range");
    std::vector<char> hit(N, 0);
    for (u32 x = 0; x < N; ++x) {
      u32 y = apply_map(img, x);
      if (hit[y]) die("map " + std::to_string(m) + " is not a bijection");
      hit[y] = 1;
      if (P.w[y] != P.w[x])
        die("map " + std::to_string(m) + " does not keep the table at index " + std::to_string(x));
    }
    for (int b = 0; b < P.k; ++b)
      if (img[b] >> P.k) die("map " + std::to_string(m) + " does not keep the subspace U");
    std::vector<u8> sig(P.zsize);
    for (int z = 0; z < P.zsize; ++z) sig[z] = u8(apply_map(img, u32(z) << P.k) >> P.k);
    gens.push_back(sig);
  }
  std::vector<u8> id(P.zsize);
  for (int z = 0; z < P.zsize; ++z) id[z] = u8(z);
  std::set<std::vector<u8>> seen{id};
  P.group = {id};
  for (size_t at = 0; at < P.group.size(); ++at) {
    for (const auto& g : gens) {
      std::vector<u8> h(P.zsize);
      for (int z = 0; z < P.zsize; ++z) h[z] = g[P.group[at][z]];
      if (seen.insert(h).second) {
        P.group.push_back(h);
        if (P.group.size() > 100000) die("group too large");
      }
    }
  }
}

// ---------------------------------------------------------------- cases

// One sorted list (z_2..z_T), z_1 = 0, standing for `weight` ordered lists.
struct Case {
  u64 weight;
  u8 z[TMAX];
};

// Is the sorted list the smallest of its orbit? `stab` counts the group
// elements that keep it.
static bool smallest(const Problem& P, const u8* seq, int len, u64& stab) {
  stab = 1;
  u8 img[TMAX];
  for (size_t g = 1; g < P.group.size(); ++g) {
    const u8* sig = P.group[g].data();
    for (int i = 0; i < len; ++i) {
      u8 v = sig[seq[i]];
      int j = i;
      for (; j > 0 && img[j - 1] > v; --j) img[j] = img[j - 1];
      img[j] = v;
    }
    int c = std::memcmp(img, seq, size_t(len));
    if (c < 0) return false;
    if (c == 0) ++stab;
  }
  return true;
}

static u64 orderings(const u8* seq, int len) {
  // len! / prod of multiplicities!, seq sorted
  u64 result = 1;
  int run = 0;
  for (int i = 0; i < len; ++i) {
    run = (i > 0 && seq[i] == seq[i - 1]) ? run + 1 : 1;
    result = result * u64(i + 1) / u64(run);
  }
  return result;
}

static void extend(const Problem& P, u8* seq, int len, u64 stab, std::vector<Case>& out) {
  const int want = std::min(P.T - 1, TMAX - 1);  // T is at most TMAX
  if (len >= want) {
    Case c{};
    c.weight = orderings(seq, len) * (u64(P.group.size()) / stab);
    std::memcpy(c.z + 1, seq, size_t(len));
    out.push_back(c);
    return;
  }
  for (int v = len ? seq[len - 1] : 0; v < P.zsize; ++v) {
    seq[len] = u8(v);
    u64 st = 0;
    if (smallest(P, seq, len + 1, st)) extend(P, seq, len + 1, st, out);
  }
}

// Orderly generation: a prefix of a smallest sorted list is itself smallest.
static std::vector<Case> make_cases(const Problem& P, int threads) {
  const int split = 2;  // T is at least 3
  struct Start { u8 seq[TMAX]; u64 stab; };
  std::vector<Start> starts;
  u8 seq[TMAX] = {0};
  for (int a = 0; a < P.zsize; ++a) {
    seq[0] = u8(a);
    u64 st = 0;
    if (!smallest(P, seq, 1, st)) continue;
    for (int b = a; b < P.zsize; ++b) {
      seq[1] = u8(b);
      u64 st2 = 0;
      if (smallest(P, seq, 2, st2)) starts.push_back({{u8(a), u8(b)}, st2});
    }
  }
  std::vector<std::vector<Case>> parts(starts.size());
  std::atomic<size_t> next{0};
  auto work = [&]() {
    for (size_t i = next++; i < starts.size(); i = next++) {
      u8 local[TMAX];
      std::memcpy(local, starts[i].seq, TMAX);
      extend(P, local, split, starts[i].stab, parts[i]);
    }
  };
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; ++t) pool.emplace_back(work);
  for (auto& th : pool) th.join();
  std::vector<Case> all;
  for (auto& p : parts) {
    all.insert(all.end(), p.begin(), p.end());
    std::vector<Case>().swap(p);
  }
  return all;
}

// ---------------------------------------------------------------- Fourier

struct Spectrum {
  int dim = 0;
  std::vector<u32> basis;
  std::vector<i64> first, second;  // transforms of w and of s-w on the span, by coordinates
};

static std::vector<Spectrum> spectra(const Problem& P) {
  const u32 U = u32(1) << P.k;
  std::vector<Spectrum> out(P.zsize);
  for (int z = 0; z < P.zsize; ++z) {
    std::vector<i64> hat(U);
    for (u32 u = 0; u < U; ++u) hat[u] = i64(P.w[u | (u32(z) << P.k)]);
    for (u32 h = 1; h < U; h <<= 1)
      for (u32 i = 0; i < U; i += 2 * h)
        for (u32 j = i; j < i + h; ++j) {
          i64 a = hat[j], b = hat[j + h];
          hat[j] = a + b;
          hat[j + h] = a - b;
        }
    Spectrum& sp = out[z];
    u32 piv[32] = {0};
    for (u32 a = 1; a < U; ++a) {
      if (!hat[a]) continue;
      u32 v = a;
      while (v) {
        int h = 31 - __builtin_clz(v);
        if (!piv[h]) { piv[h] = v; sp.basis.push_back(a); break; }
        v ^= piv[h];
      }
    }
    sp.dim = int(sp.basis.size());
    for (u32 c = 0; c < (u32(1) << sp.dim); ++c) {
      u32 a = 0;
      for (int r = 0; r < sp.dim; ++r)
        if (c >> r & 1) a ^= sp.basis[r];
      sp.first.push_back(hat[a]);
      sp.second.push_back((c == 0 ? i64(P.s) * i64(U) : 0) - hat[a]);
    }
  }
  return out;
}

// ---------------------------------------------------------------- flow space

struct Flows {
  int kappa = 0;                 // dimension of the flow space
  u8 zpair[EMAX];                // z_i + z_j of every pair
  int len[KERNEL_MAX];
  u8 edge[KERNEL_MAX][EMAX];
  u8 mask[KERNEL_MAX][EMAX];
};

static void solve_flows(const Problem& P, const std::vector<Spectrum>& sp, const Case& c, Flows& F) {
  u64 pv[64] = {0}, comb_of[64];
  u8 var_edge[64], var_bit[64];
  int npiv = 0, e = 0;
  F.kappa = 0;
  for (int i = 0; i < P.T; ++i) {
    for (int j = i + 1; j < P.T; ++j, ++e) {
      const u8 zp = u8(c.z[i] ^ c.z[j]);
      F.zpair[e] = zp;
      for (int r = 0; r < sp[zp].dim; ++r) {
        u64 b = sp[zp].basis[r];
        u64 v = (b << (P.k * i)) ^ (b << (P.k * j));
        u64 comb = 0;
        while (v) {
          int h = 63 - __builtin_clzll(v);
          if (!pv[h]) break;
          v ^= pv[h];
          comb ^= comb_of[h];
        }
        if (v) {
          int h = 63 - __builtin_clzll(v);
          pv[h] = v;
          comb_of[h] = comb ^ (u64(1) << npiv);
          var_edge[npiv] = u8(e);
          var_bit[npiv] = u8(r);
          ++npiv;
        } else {
          if (F.kappa >= KERNEL_MAX) die("flow space too large for this program");
          u8 m[EMAX] = {0};
          m[e] ^= u8(1 << r);
          for (u64 rest = comb; rest; rest &= rest - 1) {
            int id = __builtin_ctzll(rest);
            m[var_edge[id]] ^= u8(1 << var_bit[id]);
          }
          int l = 0;
          for (int q = 0; q < P.M; ++q)
            if (m[q]) { F.edge[F.kappa][l] = u8(q); F.mask[F.kappa][l] = m[q]; ++l; }
          F.len[F.kappa++] = l;
        }
      }
    }
  }
}

// ---------------------------------------------------------------- arithmetic mod p

struct Mod {
  u64 p, inv;  // inv = floor(2^64 / p), p odd and below 2^31
  explicit Mod(u64 prime) : p(prime), inv(u64((u128(1) << 64) / prime)) {}
  u64 mul(u64 a, u64 b) const {  // a, b < p
    u64 x = a * b;
    u64 q = u64((u128(x) * inv) >> 64);
    u64 r = x - q * p;
    return r >= p ? r - p : r;
  }
  u64 add(u64 a, u64 b) const { u64 r = a + b; return r >= p ? r - p : r; }
  u64 of(i64 v) const { i64 r = v % i64(p); return u64(r < 0 ? r + i64(p) : r); }
  u64 power(u64 a, u64 e) const {
    u64 r = 1;
    for (; e; e >>= 1, a = mul(a, a))
      if (e & 1) r = mul(r, a);
    return r;
  }
};

struct Tables {
  // values[z][c] for the two colors
  std::vector<std::array<std::vector<u64>, 2>> v;
};

// sum over all flows of [ prod_e first(a_e) + prod_e second(a_e) ], mod p
static u64 flow_sum(const Problem& P, const Mod& md, const Tables& tb, const Flows& F) {
  bool active[EMAX] = {false};
  for (int g = 0; g < F.kappa; ++g)
    for (int i = 0; i < F.len[g]; ++i) active[F.edge[g][i]] = true;
  u64 c0 = 1, c1 = 1;
  const u64 *t0[EMAX], *t1[EMAX];
  u8 slot[EMAX];
  int na = 0;
  for (int e = 0; e < P.M; ++e) {
    const auto& pair = tb.v[F.zpair[e]];
    if (active[e]) {
      slot[e] = u8(na);
      t0[na] = pair[0].data();
      t1[na] = pair[1].data();
      ++na;
    } else {
      c0 = md.mul(c0, pair[0][0]);
      c1 = md.mul(c1, pair[1][0]);
    }
  }
  u8 coord[EMAX] = {0};
  u64 sum0 = 0, sum1 = 0;
  const u64 count = u64(1) << F.kappa;
  for (u64 step = 0;;) {
    u64 a = c0, b = c1;
    for (int q = 0; q < na; ++q) {
      a = md.mul(a, t0[q][coord[q]]);
      b = md.mul(b, t1[q][coord[q]]);
    }
    sum0 = md.add(sum0, a);
    sum1 = md.add(sum1, b);
    if (++step == count) break;
    const int g = __builtin_ctzll(step);  // Gray code: one basis vector changes
    for (int i = 0; i < F.len[g]; ++i) coord[slot[F.edge[g][i]]] ^= F.mask[g][i];
  }
  return md.add(sum0, sum1);
}

static bool is_prime(u64 x) {
  if (x < 2) return false;
  for (u64 d = 2; d * d <= x; ++d)
    if (x % d == 0) return false;
  return true;
}

int main(int argc, char** argv) {
  int threads = 1, k = -1, part = 0, nparts = 1;
  const char* mapfile = nullptr;
  const char* outfile = nullptr;
  bool dry = false;
  std::vector<std::string> pos;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto value = [&]() -> const char* {
      if (i + 1 >= argc) die("missing value for " + a);
      return argv[++i];
    };
    if (a == "-t") threads = std::atoi(value());
    else if (a == "-k") k = std::atoi(value());
    else if (a == "-m") mapfile = value();
    else if (a == "-o") outfile = value();
    else if (a == "--part") { part = std::atoi(value()); nparts = std::atoi(value()); }
    else if (a == "--dry") dry = true;
    else pos.push_back(a);
  }
  if (pos.size() != 2)
    die("usage: count [-t threads] [-k bits] [-m maps] [-o out] [--part i c] [--dry] table T");

  Problem P;
  std::vector<u64> nums = read_numbers(pos[0].c_str());
  if (nums.size() < 2) die("empty table");
  P.n = int(nums[0]);
  P.s = nums[1];
  if (P.n < 1 || P.n > 16) die("n must be 1..16");
  if (P.s < 1 || P.s > (u64(1) << 30)) die("s must be 1..2^30");
  if (nums.size() != 2 + (size_t(1) << P.n)) die("the table needs exactly 2^n numbers");
  P.w.assign(nums.begin() + 2, nums.end());
  for (u64 v : P.w)
    if (v > P.s) die("entry above s");
  P.T = std::atoi(pos[1].c_str());
  if (P.T < 3 || P.T > TMAX) die("T must be 3..8");
  P.M = P.T * (P.T - 1) / 2;
  P.k = k < 0 ? (P.n + 1) / 2 : k;
  if (P.k > P.n || P.k > 8 || P.n - P.k > 8 || P.k * P.T > 64) die("unsupported split k");
  P.zsize = 1 << (P.n - P.k);
  if (threads < 1 || threads > 256) die("bad thread count");
  if (nparts < 1 || part < 0 || part >= nparts) die("bad part");

  std::vector<std::vector<u32>> maps;
  if (mapfile) {
    std::vector<u64> m = read_numbers(mapfile);
    if (m.size() % size_t(P.n)) die("maps file: n numbers per map");
    for (u64 v : m)
      if (v >> P.n) die("map image out of range");
    for (size_t i = 0; i < m.size(); i += size_t(P.n)) maps.emplace_back(m.begin() + i, m.begin() + i + P.n);
  }
  build_group(P, maps);

  const auto t0 = std::chrono::steady_clock::now();
  auto seconds = [&]() {
    return (long long)std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
  };

  std::vector<Spectrum> sp = spectra(P);
  std::vector<Case> cases = make_cases(P, threads);

  // The weights must add up to |Z|^(T-1); times |U|^(T-1) this is N^(T-1).
  u64 weight_sum = 0;
  for (const Case& c : cases) weight_sum += c.weight;
  const u64 want = u64(1) << ((P.n - P.k) * (P.T - 1));
  if (weight_sum != want) die("the weights do not add up");
  std::printf("maps checked on all %u entries: %zu, group on Z: %zu\n", 1u << P.n, maps.size(), P.group.size());
  std::printf("cases %zu, weights add to %llu = 2^%d, times |U|^(T-1) gives N^(T-1) = 2^%d\n", cases.size(),
              (unsigned long long)weight_sum, (P.n - P.k) * (P.T - 1), P.n * (P.T - 1));
  std::printf("cases built after %lld ms\n", seconds());
  std::fflush(stdout);

  if (dry) {
    std::vector<u64> hist(KERNEL_MAX + 1, 0);
    Flows F;
    for (size_t i = size_t(part); i < cases.size(); i += size_t(nparts)) {
      solve_flows(P, sp, cases[i], F);
      ++hist[F.kappa];
    }
    u64 total = 0;
    for (int d = 0; d <= KERNEL_MAX; ++d)
      if (hist[d]) {
        std::printf("flow dimension %d: %llu cases\n", d, (unsigned long long)hist[d]);
        total += hist[d] << d;
      }
    std::printf("flows in all: %llu\n", (unsigned long long)total);
    std::printf("done after %lld ms\n", seconds());
    return 0;
  }

  // Primes: 0 <= J <= N^(T-1) s^M < 2^bits, every prime used is above 2^30.
  int sbits = 0;
  while ((P.s >> sbits) != 0) ++sbits;
  const int bits = P.n * (P.T - 1) + P.M * sbits;
  const int nprimes = bits / 30 + 1;
  std::vector<u64> primes;
  for (u64 x = (u64(1) << 31) - 1; int(primes.size()) < nprimes + 1; x -= 2) {
    if (x <= (u64(1) << 30)) die("ran out of primes");
    if (is_prime(x)) primes.push_back(x);
  }

  // A finished remainder stays on disk. A new start with the same input goes on
  // after the remainders that are already in the output file.
  u64 input = 14695981039346656037ULL;  // FNV-1a over everything that was read
  auto mix = [&](u64 v) {
    for (int i = 0; i < 8; ++i) input = (input ^ ((v >> (8 * i)) & 255)) * 1099511628211ULL;
  };
  mix(u64(P.n));
  mix(u64(P.T));
  mix(P.s);
  mix(u64(P.k));
  for (u64 v : P.w) mix(v);
  for (const auto& m : maps)
    for (u32 v : m) mix(v);
  const std::vector<std::string> head = {
      "n " + std::to_string(P.n),
      "T " + std::to_string(P.T),
      "s " + std::to_string(P.s),
      "k " + std::to_string(P.k),
      "input " + std::to_string(input),
      "group " + std::to_string(P.group.size()),
      "cases " + std::to_string(cases.size()),
      "bound_bits " + std::to_string(bits),
      "part " + std::to_string(part) + " " + std::to_string(nparts)};
  auto label = [&](size_t pi) {
    return std::string(pi + 1 == primes.size() ? "spare " : "prime ") + std::to_string(primes[pi]) + " ";
  };

  std::vector<std::string> have;  // finished remainder lines, in the order of the primes
  if (outfile) {
    if (std::FILE* old = std::fopen(outfile, "r")) {
      std::string line;
      size_t at = 0;
      for (int ch = std::fgetc(old); ch != EOF; ch = std::fgetc(old)) {
        if (ch != '\n') { line += char(ch); continue; }  // a cut last line is dropped
        if (at < head.size()) {
          if (line != head[at]) die("the output file belongs to another run: " + line);
        } else if (have.size() < primes.size()) {
          const std::string want_start = label(have.size());
          const std::string rest = line.substr(std::min(line.size(), want_start.size()));
          if (line.compare(0, want_start.size(), want_start) != 0 || rest.empty() ||
              rest.find_first_not_of("0123456789") != std::string::npos ||
              std::strtoull(rest.c_str(), nullptr, 10) >= primes[have.size()])
            die("bad line in the output file: " + line);
          have.push_back(line);
        } else if (line != "done") {
          die("bad line in the output file: " + line);
        }
        ++at;
        line.clear();
      }
      std::fclose(old);
    }
  }

  std::FILE* out = nullptr;
  if (outfile) {
    const std::string tmp = std::string(outfile) + ".tmp";
    std::FILE* fresh = std::fopen(tmp.c_str(), "w");
    if (!fresh) die("cannot write output");
    for (const auto& line : head) std::fprintf(fresh, "%s\n", line.c_str());
    for (const auto& line : have) std::fprintf(fresh, "%s\n", line.c_str());
    if (std::fclose(fresh) != 0 || std::rename(tmp.c_str(), outfile) != 0) die("cannot write output");
    out = std::fopen(outfile, "a");
    if (!out) die("cannot write output");
  }
  auto emit = [&](const std::string& line) {
    if (out) {
      std::fprintf(out, "%s\n", line.c_str());
      if (std::fflush(out) != 0 || fsync(fileno(out)) != 0) die("cannot write output");
    }
    std::printf("%s\n", line.c_str());
    std::fflush(stdout);
  };
  for (const auto& line : head) std::printf("%s\n", line.c_str());
  for (const auto& line : have) std::printf("%s\n", line.c_str());
  if (!have.empty()) std::printf("going on: %zu of %zu remainders were on disk\n", have.size(), primes.size());
  std::fflush(stdout);

  for (size_t pi = have.size(); pi < primes.size(); ++pi) {
    const Mod md(primes[pi]);
    Tables tb;
    tb.v.resize(size_t(P.zsize));
    for (int z = 0; z < P.zsize; ++z) {
      for (i64 v : sp[z].first) tb.v[z][0].push_back(md.of(v));
      for (i64 v : sp[z].second) tb.v[z][1].push_back(md.of(v));
    }
    std::atomic<size_t> next{0};
    std::vector<u64> sums(size_t(threads), 0);
    const size_t todo = cases.size() > size_t(part) ? (cases.size() - size_t(part) + size_t(nparts) - 1) / size_t(nparts) : 0;
    auto work = [&](int id) {
      Flows F;
      u64 acc = 0;
      const size_t block = 16;  // the large cases are near each other in the list
      for (size_t lo = next.fetch_add(block); lo < todo; lo = next.fetch_add(block)) {
        for (size_t q = lo; q < std::min(todo, lo + block); ++q) {
          const Case& c = cases[size_t(part) + q * size_t(nparts)];
          solve_flows(P, sp, c, F);
          acc = md.add(acc, md.mul(c.weight % md.p, flow_sum(P, md, tb, F)));
        }
      }
      sums[size_t(id)] = acc;
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(work, t);
    for (auto& th : pool) th.join();
    u64 total = 0;
    for (u64 v : sums) total = md.add(total, v);
    // sum over u_2..u_T = 2^(k(T-1)) * 2^(-kM) * sum over flows
    const u64 up = md.power(2, u64(P.k) * u64(P.T - 1));
    const u64 down = md.power(md.power(2, u64(P.k) * u64(P.M)), md.p - 2);
    total = md.mul(total, md.mul(up, down));
    emit(label(pi) + std::to_string(total));
    std::printf("prime %zu of %zu done after %lld ms\n", pi + 1, primes.size(), seconds());
    std::fflush(stdout);
  }
  emit("done");
  if (out) std::fclose(out);
  return 0;
}
