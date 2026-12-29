// check_k9: counts exactly how often nine random points of a red and blue pattern have all 36 connections in one color.
//   ./check_k9 test              small patterns, compared with the count over every tuple
//   ./check_k9 published         the older published pattern, whose value is known: 0.603008335238...
//   ./check_k9 count FILE        the pattern in FILE, 128 rows "z p(z) h(z)"
//   Add "-t 4" for 4 threads. The result does not depend on the number of threads.
// The pattern: a part has a label (u,z), two numbers of N bits. For two parts take the XOR of their labels, again called (u,z).
// The connection is red if u.p(z) + h(z) is even, blue if it is odd. u.p is the number of ones in u AND p.
// WHY.md proves that the count below equals the definition. The step numbers in the comments are the ones used there.
#include <array>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
typedef uint64_t Word; typedef unsigned __int128 Big;  // Big: whole numbers up to 2^128, known to g++ and clang++ on 64-bit computers
struct Pattern { int N; std::vector<int> p, h; };
int ones(Word a) { return __builtin_popcountll(a); }
int color(const Pattern& g, int u, int z) { return (ones(u & g.p[z]) + g.h[z]) & 1; }  // 0 red, 1 blue
std::string text(Big v) { std::string s; do { s.insert(s.begin(), char('0' + int(v % 10))); v /= 10; } while (v); return s; }

struct Fraction {  // top / 2^power, in lowest terms
  Big top; int power;
  Fraction(Big t, int k) : top(t), power(k) { while (power > 0 && top % 2 == 0) { top /= 2; power--; } }
  bool operator==(const Fraction& o) const { return top == o.top && power == o.power; }
  std::string show() const { return text(top) + " / 2^" + std::to_string(power); }
  std::string decimal(bool up) const {  // 12 digits, cut off or rounded up
    Big one = Big(1) << power, v = top * 1000000000000ull; v = (up ? v + one - 1 : v) >> power;
    std::string s = text(v % 1000000000000ull); return text(v / 1000000000000ull) + "." + std::string(12 - s.size(), '0') + s;
  }
};
// Step 3. Write z = (e,x): x is the lowest L bits, e the others. A shear adds bits of e to x and repairs u. This checks on EVERY label that
// each basic shear leaves the color unchanged. All other shears are made of basic ones, so nothing about p and h is taken on trust.
bool shearsKeepColors(const Pattern& g, int L) {
  for (int j = L; j < g.N; j++) for (int i = 0; i < L; i++) for (int z = 0; z < 1 << g.N; z++) for (int u = 0; u < 1 << g.N; u++) {
    int bit = z >> j & 1, z2 = z ^ bit << i, u2 = u ^ (u >> i & 1) << j;
    if (i == 0) u2 ^= bit << j;
    if (color(g, u2, z2) != color(g, u, z)) return false;
  }
  return true;
}
// Step 2. Equations over 0 and 1 for the bits of the u's, solved by elimination. Bits 2 and up of a row are the unknowns.
// Bit 0 is the right side if all connections shall be red, bit 1 if all shall be blue.
struct Equations {
  Word row[64] = {}, pivots = 0;  // row[k] has its highest unknown at bit k, and counts only if bit k of pivots is set
  int bad = 0;                    // bit 0: all red is impossible. bit 1: all blue is impossible
  void add(Word a) {
    while (a >> 2) {
      int k = 63 - __builtin_clzll(a);
      if (!(pivots >> k & 1)) { row[k] = a; pivots |= Word(1) << k; return; }
      a ^= row[k];
    }
    bad |= int(a);  // no unknown is left: 0 = 1 is a contradiction
  }
};
struct Place {     // what we know after some points have their z
  int points = 1;  // point 0 sits at z = 0 (step 1)
  int inGroup = 0, sameX = 0, pins = 0;  // points in the group of the last e, how often the last x came, pinned points so far
  bool pinned = false;                   // has the group of the last e a pinned point?
  Word span = 1, divisor = 1;            // the e's that are sums of earlier ones, as a set of bits. The divisor of step 4
};
struct Start { Place s; std::array<int, 9> z; Equations eq; };
struct alignas(128) Counter {  // one for each thread, alignas keeps their memory apart
  const Pattern& g; int T, L; std::vector<Start>* starts;  // with starts: only collect the beginnings with three points
  std::array<int, 9> z{}; Equations eq; Word orders = 1, lists = 0; Big sum = 0, weight = 0;
  Counter(const Pattern& q, int t, int l, std::vector<Start>* c) : g(q), T(t), L(l), starts(c) { for (int i = 2; i < T; i++) orders *= i; }
  void connect(int v) {  // the equations between point v and all earlier points
    for (int i = 0; i < v && eq.bad != 3; i++) {
      int d = z[v] ^ z[i]; Word a = Word(g.p[d]) << (g.N * (v - 1) + 2);
      if (i > 0) a |= Word(g.p[d]) << (g.N * (i - 1) + 2);
      eq.add(a | (g.h[d] ? 1 : 2));
    }
  }
  void finish(const Place& s) {  // a complete list of z's
    Word w = (orders << (L * s.pins)) / s.divisor; int colors = 2 - ones(eq.bad);
    lists++; weight += w;
    if (colors) sum += Big(w * colors) << (T * (T - 1) / 2 - ones(eq.pivots));
  }
  void go(const Place& s) {  // step 4: every list of z's once, sorted by e and then by x
    int v = s.points;
    if (v == T) { finish(s); return; }
    if (starts && v == 3) { starts->push_back({s, z, eq}); return; }
    int last = z[v - 1], lastE = last >> L;
    for (int e = lastE; e < 1 << (g.N - L); e++) {
      bool fresh = e != lastE, pin = fresh && !(s.span >> e & 1);  // step 3: a new direction, its first point sits at x = 0
      int from = fresh || s.sameX == 0 ? 0 : last & ((1 << L) - 1), to = pin ? 1 : 1 << L;
      for (int x = from; x < to; x++) {
        Place t = s; t.points++; z[v] = e << L | x;
        if (fresh) { t.pinned = pin; t.inGroup = 1; t.sameX = pin ? 0 : 1; t.pins += pin; }
        else {
          t.inGroup++; t.sameX = s.sameX > 0 && z[v] == last ? s.sameX + 1 : 1; t.divisor *= t.sameX;
          if (s.pinned) t.divisor = t.divisor / s.inGroup * t.inGroup;
        }
        if (pin && t.points < T) for (int a = 0; a < 1 << (g.N - L); a++) if (s.span >> a & 1) t.span |= Word(1) << (a ^ e);
        Word pivots = eq.pivots; int bad = eq.bad;
        connect(v); go(t);
        eq.pivots = pivots; eq.bad = bad;  // take point v away again
      }
    }
  }
};
struct Answer { Fraction value; Word lists; bool complete; };
Answer count(const Pattern& g, int T, int L, int threads, bool talk) {
  std::vector<Start> starts; Counter first(g, T, L, &starts); first.go(Place());
  std::vector<Counter> job(threads, Counter(g, T, L, nullptr)); std::vector<std::thread> pool;
  std::atomic<size_t> next(0), done(0); auto t0 = std::chrono::steady_clock::now();
  for (Counter& c : job) pool.emplace_back([&starts, &next, &done, &c] {
    for (size_t k; (k = next++) < starts.size(); done++) { c.z = starts[k].z; c.eq = starts[k].eq; c.go(starts[k].s); }
  });
  for (int tick = 1; talk && done < starts.size(); tick++) {
    std::this_thread::sleep_for(std::chrono::milliseconds(100));
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (tick % 100 == 0) std::fprintf(stderr, "  %zu of %zu pieces, %.0f s (the pieces differ in size)\n", done.load(), starts.size(), s);
  }
  for (std::thread& t : pool) t.join();
  Big sum = 0, weight = 0; Word lists = 0; for (Counter& c : job) { sum += c.sum; weight += c.weight; lists += c.lists; }
  return {Fraction(sum, g.N * (T - 1) + 1), lists, weight == Big(1) << (g.N * (T - 1))};
}
// The definition itself, for small patterns: choose T parts in every possible way, equal ones allowed, and look at all connections.
typedef std::bitset<256> Set;
Word tuples(const std::vector<Set>& near, int left, const Set& free) {
  if (left == 1) return free.count();
  Word n = 0; for (size_t y = 0; y < near.size(); y++) { if (free[y]) n += tuples(near, left - 1, free & near[y]); } return n;
}
Fraction everyTuple(const Pattern& g, int T, int turned) {  // turned: the color for this XOR of labels is changed on purpose, -1 for none
  int size = 1 << 2 * g.N; Word n = 0;
  for (int c = 0; c < 2; c++) {
    std::vector<Set> near(size); Set all; all.set();
    for (int a = 0; a < size; a++) for (int b = 0, d; b < size; b++) { d = a ^ b; near[a][b] = (color(g, d % (1 << g.N), d >> g.N) ^ (d == turned)) == c; }
    n += tuples(near, T, all);
  }
  return Fraction(Big(n) << (T * (T - 1) / 2 - 1), 2 * g.N * T);
}
Pattern randomPattern(int N, int L, int seed) {  // anything for z below 2^L, the form that the shears need for the others
  std::mt19937 r(seed); Pattern g{N, {}, {}}; int inside = 1 << L; std::vector<int> extra;
  for (int e = 0; e < 1 << (N - L); e++) extra.push_back(r() & 1);
  for (int z = 0; z < 1 << N; z++) { g.p.push_back(z < inside ? z : z ^ 1); g.h.push_back(z < inside ? r() & 1 : (z & 1) ^ extra[z >> L]); }
  for (int i = inside - 1; i > 0; i--) std::swap(g.p[i], g.p[r() % (i + 1)]);
  return g;
}
int test(int threads) {
  int cases = 0, wrong = 0, noticed = 0;
  for (int N = 2; N <= 4; N++) for (int T = 4; T <= (N == 2 ? 9 : N == 3 ? 7 : 5); T++) for (int L = 1; L <= N; L++) for (int seed = 1; seed < 3; seed++) {
    Pattern g = randomPattern(N, L, 1000 * N + 100 * T + 10 * L + seed);
    Answer a = count(g, T, L, threads, false); Fraction all = everyTuple(g, T, -1);
    bool ok = shearsKeepColors(g, L) && a.complete && a.value == all; cases++; wrong += !ok;
    noticed += !(a.value == everyTuple(g, T, 1 + seed));  // one color changed: now the two counts should differ
    std::printf("%d points, %3d parts, L = %d: every tuple %s, fast count %s, %s\n",
                T, 1 << 2 * N, L, all.show().c_str(), a.value.show().c_str(), ok ? "equal" : "WRONG");
  }
  std::printf("%d cases, %d wrong. With one color changed on purpose, %d of %d no longer agree.\n", cases, wrong, noticed, cases);
  bool pass = wrong == 0 && noticed > 0; std::puts(pass ? "test passed" : "TEST FAILED"); return pass ? 0 : 1;
}
int stop(const std::string& why) { std::printf("Stopped: %s\n", why.c_str()); return 1; }
int nine(const Pattern& g, int threads, bool control) {
  int L = 1; while (!shearsKeepColors(g, L)) L++;  // it ends: for L = 7 there is no shear left to check
  if (L > 5) return stop("this pattern does not have the form that the shortcut of step 3 in WHY.md needs, and without it the count takes days.");
  std::printf("The shears keep every color for L = %d.\n", L); std::fflush(stdout);
  auto t0 = std::chrono::steady_clock::now(); Answer a = count(g, 9, L, threads, true);
  if (!a.complete) return stop("the weights of the lists do not add up to 2^56, so lists are missing. This is a mistake in the program.");
  double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("%llu lists of z, their weights add up to 2^56, %.0f s\n", (unsigned long long)a.lists, s);
  std::printf("value = %s (times 2^-35)\n", a.value.show().c_str());
  if (!control) { std::printf("      <= %s (rounded up)\n", a.value.decimal(true).c_str()); return 0; }
  bool ok = a.value.decimal(false) == "0.603008335238";
  std::printf("      = %s... (cut off), published 0.603008335238: %s\n", a.value.decimal(false).c_str(), ok ? "control passed" : "CONTROL FAILED"); return ok ? 0 : 1;
}
int main(int n, char** a) {
  std::vector<std::string> word; int threads = std::thread::hardware_concurrency();
  for (int i = 1; i < n; i++) if (std::string(a[i]) == "-t" && i + 1 < n) threads = std::atoi(a[++i]); else word.push_back(a[i]);
  if (threads < 1) threads = 1;  // also when the number of processors is not known
  if (word.size() == 1 && word[0] == "test") return test(threads);
  if (word.size() == 1 && word[0] == "published") {  // p(z) = z with the last bit turned, h = last bit + a function of degree 4 of the other six
    Pattern g{7, {}, {}};
    for (int z = 0; z < 128; z++) {
      int A = (z >> 1 & 3) == 3, B = (z >> 3 & 3) == 3, C = (z >> 5 & 3) == 3;
      g.p.push_back(z ^ 1); g.h.push_back((z & 1) ^ (A & B) ^ (A & C) ^ (B & C));
    }
    return nine(g, threads, true);
  }
  if (word.size() != 2 || word[0] != "count") { std::puts("Use: check_k9 test | published | count FILE   [-t THREADS]"); return 2; }
  std::ifstream in(word[1]); std::string line; Pattern g{7, {}, {}}; std::vector<bool> used(128, false);
  if (!in) return stop("cannot open " + word[1]);
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line); int z, p, h; std::string more; int row = int(g.p.size());
    if (!(is >> z >> p >> h) || is >> more || row > 127 || z != row || p < 0 || p > 127 || h < 0 || h > 1)
      return stop("row " + std::to_string(row) + " must be \"z p(z) h(z)\", z counting up from 0 to 127, p from 0 to 127, h 0 or 1.");
    if (used[p]) return stop("p takes the value " + std::to_string(p) + " twice.");
    used[p] = true; g.p.push_back(p); g.h.push_back(h);
  }
  if (g.p.size() != 128) return stop("the file has " + std::to_string(g.p.size()) + " rows, not 128.");
  return nine(g, threads, false);
}
