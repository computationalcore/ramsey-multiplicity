// check_k9: counts exactly how often nine random points of a red and blue pattern have all 36 connections in one color.
//   ./check_k9 test              small patterns, compared with the count over every tuple
//   ./check_k9 published         the older published pattern, whose value is known: 0.603008335238...
//   ./check_k9 count FILE        the pattern in FILE, 128 rows "z p(z) h(z)"
//   ./check_k9 count FILE -red 32-127 0.99934     the same, but the red places of the rows z = 32 to 127 are red only with this chance
//   ./check_k9 count FILE -blue 5 0.01            the blue places of row 5 are red with this chance. Both can be given for several rows
//   Add "-t 4" for 4 threads. The result does not depend on the number of threads.
// The pattern: a part has a label (u,z), two numbers of N bits. For two parts take the XOR of their labels, again called (u,z).
// The connection is red if u.p(z) + h(z) is even, blue if it is odd. u.p is the number of ones in u AND p.
// WHY.md proves that the count below equals the definition. The step numbers in the comments are the ones used there.
#include <algorithm>
#include <array>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <regex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>
typedef uint64_t Word; typedef unsigned __int128 Big;  // Big: whole numbers up to 2^128, known to g++ and clang++ on 64-bit computers
struct Pattern {
  int N; std::vector<int> p, h;
  int whole = 1;  // the chances are whole numbers out of this one
  std::vector<std::pair<int, int>> kinds = {{1, 0}};  // chance to be red for the red places and for the blue places of a row. Kind 0: no chance
  std::vector<int> kind = std::vector<int>(1 << N, 0);  // the kind of each row z
  bool chances() const { return kinds.size() > 1; }
};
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
bool same(const Pattern& g, int u, int z, int u2, int z2) { return color(g, u, z) == color(g, u2, z2) && g.kind[z] == g.kind[z2]; }
bool shearsKeepColors(const Pattern& g, int L) {
  for (int j = L; j < g.N; j++) for (int i = 0; i < L; i++) for (int z = 0; z < 1 << g.N; z++) for (int u = 0; u < 1 << g.N; u++) {
    int bit = z >> j & 1, z2 = z ^ bit << i, u2 = u ^ (u >> i & 1) << j;
    if (i == 0) u2 ^= bit << j;
    if (!same(g, u, z, u2, z2)) return false;
  }
  return true;
}
// Step 6. With two bits in e there are three groups besides e = 0. This checks on every label that the groups 1 and 2, and the groups 2 and 3,
// can change places without a change of color. Then all three can, and only lists with sizes in falling order are needed.
bool groupsCanChangePlaces(const Pattern& g, int L) {
  if (g.N - L != 2) return false;
  for (int z = 0; z < 1 << g.N; z++) for (int u = 0; u < 1 << g.N; u++) {
    int low = (1 << L) - 1, e0 = z >> L & 1, e1 = z >> (L + 1), v0 = u >> L & 1, v1 = u >> (L + 1);
    if (!same(g, u, z, (u & low) | v1 << L | v0 << (L + 1), (z & low) | e1 << L | e0 << (L + 1))) return false;
    if (!same(g, u, z, u ^ v0 << (L + 1), z ^ e1 << L)) return false;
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
struct Plain {  // the sheet for a pattern without chances: both colors at once
  struct Mark { Word pivots; int bad; };
  Equations eq; Big sum = 0;
  Mark mark() const { return {eq.pivots, eq.bad}; }
  void back(const Mark& m) { eq.pivots = m.pivots; eq.bad = m.bad; }
  void start(const Plain& o) { eq = o.eq; }
  void connect(const Pattern& g, const std::array<int, 9>& z, int v) {  // the equations between point v and all earlier points
    for (int i = 0; i < v && eq.bad != 3; i++) {
      int d = z[v] ^ z[i]; Word a = Word(g.p[d]) << (g.N * (v - 1) + 2);
      if (i > 0) a |= Word(g.p[d]) << (g.N * (i - 1) + 2);
      eq.add(a | (g.h[d] ? 1 : 2));
    }
  }
  void finish(Word w, int pairs) {  // a complete list of z's that stands for w lists
    int colors = 2 - ones(eq.bad);
    if (colors) sum += Big(w * colors) << (pairs - ones(eq.pivots));
  }
};
// Step 7. The sheet for a pattern with chances, for one color. Every pair of points has two weights: the chance of this color if f = 0 and if f = 1.
// One weight is 0: f is fixed, and this is an equation as before. No weight is 0: the pair stays open, and we keep a mark for it. When the unknowns
// of some equations cancel, the open pairs in them have a fixed sum of f. finish() goes through all such sets of open pairs.
struct Chance {
  struct Mark { Word pivots; int bad, sets, fixed; };
  std::vector<std::array<int, 2>> weight;  // for each kind of row
  Word row[64] = {}, marks[64] = {}, pivots = 0;      // as in Equations, with the right side in bit 0. marks: the open pairs that were added up
  int bad = 0, sets = 0, fixed = 0;                   // fixed: how many equations with a fixed f say something new
  Word set[36] = {}; int kindOf[36] = {};             // set: open pairs whose sum of f is fixed, this sum in bit 63
  std::unordered_map<Word, __int128> sum;             // for each kind the number of its pairs and of those in the set, 6 bits each
  Chance(const Pattern& g, int c) {  // c: 0 red, 1 blue
    for (auto k : g.kinds) weight.push_back({c ? g.whole - k.first : k.first, c ? g.whole - k.second : k.second});
  }
  Mark mark() const { return {pivots, bad, sets, fixed}; }
  void back(const Mark& m) { pivots = m.pivots; bad = m.bad; sets = m.sets; fixed = m.fixed; }
  void start(Chance o) { o.sum.swap(sum); *this = std::move(o); }  // everything but the sum
  void connect(const Pattern& g, const std::array<int, 9>& z, int v) {
    for (int i = 0, id = v * (v - 1) / 2; i < v && !bad; i++, id++) {
      int d = z[v] ^ z[i]; Word a = Word(g.p[d]) << (g.N * (v - 1) + 2), m = 0; const auto& w = weight[kindOf[id] = g.kind[d]];
      if (i > 0) a |= Word(g.p[d]) << (g.N * (i - 1) + 2);
      if (w[0] && w[1]) { m = Word(1) << id; a |= g.h[d]; }
      else if (w[0] || w[1]) { fixed++; a |= g.h[d] ^ (w[0] ? 0 : 1); }
      else { bad = 1; return; }
      while (a >> 2) {
        int k = 63 - __builtin_clzll(a);
        if (!(pivots >> k & 1)) { row[k] = a; marks[k] = m; pivots |= Word(1) << k; break; }
        a ^= row[k]; m ^= marks[k];
      }
      if (a >> 2) continue;
      if (m) set[sets++] = m | a << 63;
      else if (a) bad = 1;  // 0 = 1, a contradiction
      else fixed--;         // this equation says nothing new
    }
  }
  void finish(Word w, int pairs) {
    if (bad) return;
    Word base[36]; int n = 0, rank = fixed; const Word sign = Word(1) << 63;
    for (int i = 0; i < sets; i++) {  // independent sets only
      Word s = set[i]; for (int k = 0; k < n; k++) if (((s ^ base[k]) & ~sign) < (s & ~sign)) s ^= base[k];
      if (s & ~sign) base[n++] = s; else if (s) return; else rank--;  // no open pair is left: a contradiction, or an equation we had already
    }
    Word all[8] = {}, key = 0; int kinds = int(weight.size());
    for (int id = 0; id < pairs; id++) all[kindOf[id]] |= Word(1) << id;
    for (int k = 1; k < kinds; k++) key |= Word(ones(all[k])) << (12 * k - 6);
    __int128 one = __int128(w) << (pairs - rank); Word s = 0;
    for (Word t = 1;; t++) {  // every sum of the sets once, one set is added or taken away in each round
      Word at = key; for (int k = 1; k < kinds; k++) at |= Word(ones(s & all[k])) << (12 * k - 12);
      sum[at] += s & sign ? -one : one;
      if (t >> n) return;
      s ^= base[__builtin_ctzll(t)];
    }
  }
};
struct Place {     // what we know after some points have their z
  int points = 1;  // point 0 sits at z = 0 (step 1)
  int inGroup = 0, sameX = 0, pins = 0;  // points in the group of the last e, how often the last x came, pinned points so far
  bool pinned = false;                   // has the group of the last e a pinned point?
  Word span = 1, divisor = 1;            // the e's that are sums of earlier ones, as a set of bits. The divisor of step 4
  std::array<int, 4> size{};             // for step 6: how many of the points 1 and up are in each group
};
template <class Sheet> struct Start { Place s; std::array<int, 9> z; Sheet sheet; };
template <class Sheet> struct alignas(128) Counter {  // one for each thread, alignas keeps their memory apart
  const Pattern& g; int T, L; bool falling; std::vector<Start<Sheet>>* starts;  // with starts: only collect the beginnings with three points
  std::array<int, 9> z{}; Sheet sheet; Word orders = 1, lists = 0; Big weight = 0;
  Counter(const Pattern& q, int t, int l, bool f, const Sheet& e, std::vector<Start<Sheet>>* c) : g(q), T(t), L(l), falling(f), starts(c), sheet(e) { for (int i = 2; i < T; i++) orders *= i; }
  void finish(const Place& s) {  // a complete list of z's
    Word w = (orders << (L * s.pins)) / s.divisor;
    if (falling) { int equal = (s.size[1] == s.size[2]) + (s.size[2] == s.size[3]); w *= equal == 0 ? 6 : equal == 1 ? 3 : 1; }
    lists++; weight += w; sheet.finish(w, T * (T - 1) / 2);
  }
  void go(const Place& s) {  // step 4: every list of z's once, sorted by e and then by x
    int v = s.points;
    if (v == T) { finish(s); return; }
    if (starts && v == 3) { starts->push_back({s, z, sheet}); return; }
    int last = z[v - 1], lastE = last >> L;
    for (int e = lastE; e < 1 << (g.N - L); e++) {
      if (falling && e > 1 && s.size[e] == s.size[e - 1]) continue;  // step 6
      bool fresh = e != lastE, pin = fresh && !(s.span >> e & 1);  // step 3: a new direction, its first point sits at x = 0
      int from = fresh || s.sameX == 0 ? 0 : last & ((1 << L) - 1), to = pin ? 1 : 1 << L;
      for (int x = from; x < to; x++) {
        Place t = s; t.points++; z[v] = e << L | x; if (falling) t.size[e]++;
        if (fresh) { t.pinned = pin; t.inGroup = 1; t.sameX = pin ? 0 : 1; t.pins += pin; }
        else {
          t.inGroup++; t.sameX = s.sameX > 0 && z[v] == last ? s.sameX + 1 : 1; t.divisor *= t.sameX;
          if (s.pinned) t.divisor = t.divisor / s.inGroup * t.inGroup;
        }
        if (pin && t.points < T) for (int a = 0; a < 1 << (g.N - L); a++) if (s.span >> a & 1) t.span |= Word(1) << (a ^ e);
        auto before = sheet.mark();
        sheet.connect(g, z, v); go(t);
        sheet.back(before);  // take point v away again
      }
    }
  }
};
// Goes through all lists with several threads. Returns one counter for each thread.
template <class Sheet> std::vector<Counter<Sheet>> walk(const Pattern& g, int T, int L, bool falling, const Sheet& empty, int threads, bool talk) {
  std::vector<Start<Sheet>> starts; Counter<Sheet> first(g, T, L, falling, empty, &starts); first.go(Place());
  std::vector<Counter<Sheet>> job(threads, Counter<Sheet>(g, T, L, falling, empty, nullptr)); std::vector<std::thread> pool;
  std::atomic<size_t> next(0), done(0); auto t0 = std::chrono::steady_clock::now();
  for (Counter<Sheet>& c : job) pool.emplace_back([&starts, &next, &done, &c] {
    for (size_t k; (k = next++) < starts.size(); done++) { c.z = starts[k].z; c.sheet.start(starts[k].sheet); c.go(starts[k].s); }
  });
  for (int tick = 1; talk && done < starts.size(); tick++) {
    std::this_thread::sleep_for(std::chrono::milliseconds(100));
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (tick % 100 == 0) std::fprintf(stderr, "  %zu of %zu pieces, %.0f s (the pieces differ in size)\n", done.load(), starts.size(), s);
  }
  for (std::thread& t : pool) t.join();
  return job;
}
struct Answer { Fraction value; Word lists; bool complete; };
Answer count(const Pattern& g, int T, int L, int threads, bool talk) {
  Big sum = 0, weight = 0; Word lists = 0;
  for (auto& c : walk(g, T, L, false, Plain(), threads, talk)) { sum += c.sheet.sum; weight += c.weight; lists += c.lists; }
  return {Fraction(sum, g.N * (T - 1) + 1), lists, weight == Big(1) << (g.N * (T - 1))};
}
// With chances the exact value has more than a hundred digits. This is a whole number of any length, 32 bits in each part, the lowest first.
struct Long {
  std::vector<uint32_t> part;
  Long(Big v = 0) { for (; v; v >>= 32) part.push_back(uint32_t(v)); }
  void times(uint32_t f) { Word c = 0; for (auto& x : part) { c += Word(x) * f; x = uint32_t(c); c >>= 32; } if (c) part.push_back(uint32_t(c)); trim(); }
  uint32_t divide(uint32_t f) { Word r = 0; for (size_t i = part.size(); i-- > 0;) { r = r << 32 | part[i]; part[i] = uint32_t(r / f); r %= f; } trim(); return uint32_t(r); }  // returns the rest
  void add(const Long& o) { part.resize(std::max(part.size(), o.part.size()) + 1); Word c = 0; for (size_t i = 0; i < part.size(); i++) { c += Word(part[i]) + (i < o.part.size() ? o.part[i] : 0); part[i] = uint32_t(c); c >>= 32; } trim(); }
  void subtract(const Long& o) { int64_t c = 0; for (size_t i = 0; i < part.size(); i++) { c += int64_t(part[i]) - (i < o.part.size() ? o.part[i] : 0); part[i] = uint32_t(c); c >>= 32; } trim(); }  // o is not larger
  void trim() { while (!part.empty() && !part.back()) part.pop_back(); }
  std::string show() const { Long v = *this; std::string s; while (!v.part.empty()) s.insert(s.begin(), char('0' + v.divide(10))); return s.empty() ? "0" : s; }
};
struct LongFraction {  // top / (2^twos * 5^fives), in lowest terms
  Long top; int twos, fives;
  LongFraction(Long t, int a, int b) : top(t), twos(a), fives(b) { lower(2, twos); lower(5, fives); }
  void lower(int f, int& power) { for (Long v = top; power > 0 && v.divide(f) == 0; power--) top = v; }
  bool operator==(const LongFraction& o) const { return top.part == o.top.part && twos == o.twos && fives == o.fives; }
  std::string show() const { return top.show() + " / (2^" + std::to_string(twos) + " * 5^" + std::to_string(fives) + ")"; }
  std::string decimal() const {  // 12 digits, rounded up
    Long v = top; v.times(1000000); v.times(1000000); bool rest = false;
    for (int i = 0; i < twos; i++) rest |= v.divide(2) > 0;
    for (int i = 0; i < fives; i++) rest |= v.divide(5) > 0;
    if (rest) v.add(Long(1));
    std::string s = v.show(); if (s.size() < 13) s.insert(0, 13 - s.size(), '0'); return s.insert(s.size() - 12, ".");
  }
};
int power(int whole, int f) { int n = 0; while (whole % f == 0) { whole /= f; n++; } return n; }
struct LongAnswer { LongFraction value; Word lists; bool complete, falling; };
LongAnswer countWithChances(const Pattern& g, int T, int L, int threads, bool talk) {
  int pairs = T * (T - 1) / 2; Long plus, minus; Word lists = 0; bool complete = true, falling = groupsCanChangePlaces(g, L);
  for (int c = 0; c < 2; c++) {  // red, then blue
    Chance empty(g, c); std::unordered_map<Word, __int128> sum; Big weight = 0;
    for (auto& w : walk(g, T, L, falling, empty, threads, talk)) { weight += w.weight; lists += w.lists; for (auto& x : w.sheet.sum) sum[x.first] += x.second; }
    complete = complete && weight == Big(1) << (g.N * (T - 1));
    for (auto& x : sum) {  // put the chances in. All terms get the same bottom, (2 * whole)^pairs
      Long term(Big(x.second < 0 ? -x.second : x.second)); bool negative = x.second < 0; int left = pairs;
      for (size_t k = 1; k < empty.weight.size(); k++) {
        int all = x.first >> (12 * k - 6) & 63, in = x.first >> (12 * k - 12) & 63, a = empty.weight[k][0], b = empty.weight[k][1];
        for (int i = 0; i < all; i++, left--) {
          int f = !a || !b ? 2 * (a + b) : i < in ? a - b : a + b;
          if (f < 0) { negative = !negative; f = -f; }
          term.times(f);
        }
      }
      while (left-- > 0) term.times(2 * g.whole);
      (negative ? minus : plus).add(term);
    }
  }
  plus.subtract(minus);
  return {LongFraction(plus, g.N * (T - 1) + 1 + pairs * (1 + power(g.whole, 2)), pairs * power(g.whole, 5)), lists, complete, falling};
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
// The definition with chances: every choice of T parts, equal ones allowed. The order plays no role, so each choice is taken once, times its orders.
struct Definition {
  int T, whole, scale; std::vector<int> red; Big sum = 0; int part[10] = {};
  Definition(const Pattern& g, int t, int turned) : T(t), whole(g.whole), scale(2 * g.N * t) {  // turned: the chance for this XOR of labels is changed on purpose, -1 for none
    for (int d = 0; d < 1 << 2 * g.N; d++) { int z = d >> g.N; auto k = g.kinds[g.kind[z]]; red.push_back(color(g, d % (1 << g.N), z) ? k.second : k.first); }
    if (turned >= 0) red[turned] = (red[turned] + 1) % (whole + 1);
  }
  void go(int v, int run, Word orders, Big allRed, Big allBlue) {
    if (v == T) { sum += (allRed + allBlue) * orders; return; }
    for (int y = part[v - 1]; y < int(red.size()); y++) {
      Big r = allRed, b = allBlue; int same = y == part[v - 1] ? run + 1 : 1;
      for (int i = 0; i < v; i++) { int c = red[part[i] ^ y]; r *= c; b *= whole - c; }
      if (r || b) { part[v] = y; go(v + 1, same, orders * (v + 1) / same, r, b); }
    }
  }
  LongFraction value(int threads) {
    std::atomic<int> next(0); std::vector<Definition> job(threads, *this); std::vector<std::thread> pool;  // the threads share out the choices of the first part
    for (Definition& d : job) pool.emplace_back([&next, &d] { while ((d.part[0] = next++) < int(d.red.size())) d.go(1, 1, 1, 1, 1); });
    for (std::thread& t : pool) t.join();
    for (Definition& d : job) sum += d.sum;
    int pairs = T * (T - 1) / 2; Long top(sum); for (int i = 1; i < pairs; i++) top.times(2);
    return LongFraction(top, scale + pairs * power(whole, 2), pairs * power(whole, 5));
  }
};
Pattern randomPattern(int N, int L, int seed) {  // anything for z below 2^L, the form that the shears need for the others
  std::mt19937 r(seed); Pattern g{N, {}, {}, 1, {{1, 0}}, std::vector<int>(1 << N, 0)}; int inside = 1 << L; std::vector<int> extra;
  for (int e = 0; e < 1 << (N - L); e++) extra.push_back(r() & 1);
  for (int z = 0; z < 1 << N; z++) { g.p.push_back(z < inside ? z : z ^ 1); g.h.push_back(z < inside ? r() & 1 : (z & 1) ^ extra[z >> L]); }
  for (int i = inside - 1; i > 0; i--) std::swap(g.p[i], g.p[r() % (i + 1)]);
  return g;
}
void addRandomChances(Pattern& g, int L, int seed) {  // chances in fifths: one for all rows from 2^L on, others for some rows below
  std::mt19937 r(seed); g.whole = 5; g.kinds = {{5, 0}, {1 + int(r() % 4), 0}, {int(r() % 6), int(r() % 6)}, {5, 1 + int(r() % 4)}};
  for (int z = 0; z < 1 << g.N; z++) g.kind[z] = z >> L ? 1 : r() % 2 ? 0 : 1 + r() % 3;
  if (seed % 2) for (int z = 1 << L; z < 1 << g.N; z++) g.h[z] = z & 1;  // then the groups can change places
}
int testChances(int threads) {
  int cases = 0, wrong = 0, noticed = 0, places = 0;
  for (int N = 2; N <= 4; N++) for (int T = 4; T <= (N == 2 ? 8 : N == 3 ? 5 : 4); T++) for (int L = 1; L <= N; L++) for (int seed = 1; seed < 3; seed++) {
    int number = 1000 * N + 100 * T + 10 * L + seed; Pattern g = randomPattern(N, L, number); addRandomChances(g, L, number);
    LongAnswer a = countWithChances(g, T, L, threads, false); LongFraction all = Definition(g, T, -1).value(threads);
    bool ok = shearsKeepColors(g, L) && a.complete && a.value == all; cases++; wrong += !ok; places += a.falling;
    noticed += !(a.value == Definition(g, T, 1 + seed).value(threads));  // the chance of one place changed: now the two should differ
    std::printf("%d points, %3d parts, L = %d, with chances: by the definition %s, fast count %s, %s\n",
                T, 1 << 2 * N, L, all.decimal().c_str(), a.value.decimal().c_str(), ok ? "equal as fractions" : "WRONG");
  }
  std::printf("%d cases with chances, %d wrong. Step 6 was used in %d. With the chance of one place changed on purpose, %d of %d no longer agree.\n", cases, wrong, places, noticed, cases);
  return wrong == 0 && places > 0 && noticed == cases ? 0 : 1;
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
  bool pass = testChances(threads) == 0 && wrong == 0 && noticed > 0; std::puts(pass ? "test passed" : "TEST FAILED"); return pass ? 0 : 1;
}
int stop(const std::string& why) { std::printf("Stopped: %s\n", why.c_str()); return 1; }
int nineWithChances(const Pattern& g, int L, int threads) {
  std::puts("Red is counted first, then blue."); std::fflush(stdout);
  auto t0 = std::chrono::steady_clock::now(); LongAnswer a = countWithChances(g, 9, L, threads, true);
  if (!a.complete) return stop("the weights of the lists do not add up to 2^56, so lists are missing. This is a mistake in the program.");
  double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("%llu lists of z for both colors, the weights add up to 2^56 for each, %.0f s\n", (unsigned long long)a.lists, s);
  std::printf("value = %s (times 2^-35)\n      <= %s (rounded up)\n", a.value.show().c_str(), a.value.decimal().c_str()); return 0;
}
int nine(const Pattern& g, int threads, bool control) {
  int L = 1; while (!shearsKeepColors(g, L)) L++;  // it ends: for L = 7 there is no shear left to check
  if (L > 5) return stop("this pattern does not have the form that the shortcut of step 3 in WHY.md needs, and without it the count takes days.");
  std::printf("The shears keep every color for L = %d.\n", L); std::fflush(stdout);
  if (g.chances()) return nineWithChances(g, L, threads);
  auto t0 = std::chrono::steady_clock::now(); Answer a = count(g, 9, L, threads, true);
  if (!a.complete) return stop("the weights of the lists do not add up to 2^56, so lists are missing. This is a mistake in the program.");
  double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("%llu lists of z, their weights add up to 2^56, %.0f s\n", (unsigned long long)a.lists, s);
  std::printf("value = %s (times 2^-35)\n", a.value.show().c_str());
  if (!control) { std::printf("      <= %s (rounded up)\n", a.value.decimal(true).c_str()); return 0; }
  bool ok = a.value.decimal(false) == "0.603008335238";
  std::printf("      = %s... (cut off), published 0.603008335238: %s\n", a.value.decimal(false).c_str(), ok ? "control passed" : "CONTROL FAILED"); return ok ? 0 : 1;
}
const int million = 1000000;
struct Rule { bool blue; int from, to, chance; };  // -red 32-127 0.99934: the red places of these rows are red with this chance
bool readRule(const std::string& name, const std::string& rows, const std::string& chance, Rule& r) {
  std::smatch m; r.blue = name == "-blue";
  if (!std::regex_match(rows, m, std::regex("([0-9]{1,3})(-([0-9]{1,3}))?"))) return false;
  r.from = std::stoi(m[1]); r.to = m[3].matched ? std::stoi(m[3]) : r.from;
  if (!std::regex_match(chance, m, std::regex("([01])([.]([0-9]{1,6}))?"))) return false;
  std::string digits = m[3]; digits.resize(6, '0'); r.chance = std::stoi(m[1]) * million + std::stoi(digits);
  return r.from <= r.to && r.to < 128 && r.chance <= million;
}
bool putChances(Pattern& g, const std::vector<Rule>& rules) {
  if (rules.empty()) return true;
  std::vector<std::pair<int, int>> row(128, {million, 0}); g.whole = million; g.kinds = {{million, 0}};
  for (const Rule& r : rules) for (int z = r.from; z <= r.to; z++) (r.blue ? row[z].second : row[z].first) = r.chance;
  if (std::all_of(row.begin(), row.end(), [](auto k) { return k == std::make_pair(million, 0); })) g.kinds.push_back(row[0]);  // chances 1 and 0: count this way too
  for (int z = 0; z < 128; z++) {
    size_t k = 0; while (k < g.kinds.size() && g.kinds[k] != row[z]) k++;
    if (k == g.kinds.size()) g.kinds.push_back(row[z]);
    g.kind[z] = int(k);
  }
  return g.kinds.size() <= 6;
}
int main(int n, char** a) {
  std::vector<std::string> word; std::vector<Rule> rules; int threads = std::thread::hardware_concurrency();
  for (int i = 1; i < n; i++) if (std::string(a[i]) == "-red" || std::string(a[i]) == "-blue") {
    Rule r; if (i + 2 >= n || !readRule(a[i], a[i + 1], a[i + 2], r)) return stop(std::string(a[i]) + " needs rows and a chance, like 32-127 0.99934, with at most 6 digits.");
    rules.push_back(r); i += 2;
  } else if (std::string(a[i]) == "-t" && i + 1 < n) threads = std::atoi(a[++i]); else word.push_back(a[i]);
  if (threads < 1) threads = 1;  // also when the number of processors is not known
  if (word.size() == 1 && word[0] == "test") return test(threads);
  if (word.size() == 1 && word[0] == "published") {  // p(z) = z with the last bit turned, h = last bit + a function of degree 4 of the other six
    Pattern g{7, {}, {}, 1, {{1, 0}}, std::vector<int>(128, 0)};
    for (int z = 0; z < 128; z++) {
      int A = (z >> 1 & 3) == 3, B = (z >> 3 & 3) == 3, C = (z >> 5 & 3) == 3;
      g.p.push_back(z ^ 1); g.h.push_back((z & 1) ^ (A & B) ^ (A & C) ^ (B & C));
    }
    return nine(g, threads, true);
  }
  if (!rules.empty() && word.size() != 2) return stop("chances go with count FILE.");
  if (word.size() != 2 || word[0] != "count") { std::puts("Use: check_k9 test | published | count FILE [-red ROWS CHANCE] [-blue ROWS CHANCE]   [-t THREADS]"); return 2; }
  std::ifstream in(word[1]); std::string line; Pattern g{7, {}, {}, 1, {{1, 0}}, std::vector<int>(128, 0)}; std::vector<bool> used(128, false);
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
  if (!putChances(g, rules)) return stop("at most 5 different kinds of rows with chances.");
  return nine(g, threads, false);
}
