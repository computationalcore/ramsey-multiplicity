// check_k9_first: check_k9 with one more option, -first. It counts exactly how often nine random points of a red and blue pattern have all 36 connections in one color.
//   ./check_k9_first test              small patterns, compared with the count over every tuple. "test long" has more cases and takes much longer
//   ./check_k9_first published         the older published pattern, whose value is known: 0.603008335238...
//   ./check_k9_first count FILE        the pattern in FILE, 128 rows "z p(z) h(z)"
//   ./check_k9_first count FILE -red 32-127 0.99934     the same, but the red places of the rows z = 32 to 127 are red only with this chance
//   ./check_k9_first count FILE -blue 5 0.01            the blue places of row 5 are red with this chance. Both can be given for several rows
//   ./check_k9_first count FILE -first 3 0.25           in the row z = 0 the places u with u mod 16 = 3 are red with this chance. u = 0 keeps its color
//                                                 -first 0 0.7 changes only u = 16, 32, 48, 64, 80, 96 and 112. A count of nine points with -first takes about 40 to 70 minutes with 3 threads
//   Add "-points 7" to a count with chances for groups of 7 points instead of 9.
//   Add "-t 4" for 4 threads. The result does not depend on the number of threads.
// The pattern: a part has a label (u,z), two numbers of N bits. For two parts take the XOR of their labels, again called (u,z).
// The connection is red if u.p(z) + h(z) is even, blue if it is odd. u.p is the number of ones in u AND p.
// WHY.md proves that the count below equals the definition, WHY-FIRST.md does it for -first. The step numbers in the comments are the ones used there.
#include <algorithm>
#include <array>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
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
  bool groups = false; int low = 4, zero = 0; std::vector<int> first;  // row 0: first[m] is the chance to be red for u mod 2^low = m, zero the one for u = 0
  int place(int u, int z) const { return !groups || z ? -1 : u ? u & ((1 << low) - 1) : -2; }  // which of these chances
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
bool same(const Pattern& g, int u, int z, int u2, int z2) { return color(g, u, z) == color(g, u2, z2) && g.kind[z] == g.kind[z2] && g.place(u, z) == g.place(u2, z2); }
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
  void finish(Word w, int pairs, const std::array<int, 9>&) {  // a complete list of z's that stands for w lists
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
      int d = z[v] ^ z[i]; if (g.groups && !d) continue;  // row 0 is left to Groups
      Word a = Word(g.p[d]) << (g.N * (v - 1) + 2), m = 0; const auto& w = weight[kindOf[id] = g.kind[d]];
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
  void finish(Word w, int pairs, const std::array<int, 9>&) {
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
    lists++; weight += w; sheet.finish(w, T * (T - 1) / 2, z);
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
// ---- Chances for groups inside row 0. WHY-FIRST.md has the reasons, its letters A to F are used here.
// Whole numbers modulo 2^1024, also for negative ones. Every total is known to lie between 0 and 2^1024.
struct Wide {
  Word part[16] = {};
  Wide(__int128 v = 0) { part[0] = Word(v); part[1] = Word(v >> 64); for (int i = 2; i < 16; i++) part[i] = v < 0 ? ~Word(0) : 0; }
  void times(Word f) { Word c = 0; for (Word& x : part) { Big t = Big(x) * f + c; x = Word(t); c = Word(t >> 64); } }
  Wide operator+(const Wide& o) const { Wide r; Word c = 0; for (int i = 0; i < 16; i++) { Big t = Big(part[i]) + o.part[i] + c; r.part[i] = Word(t); c = Word(t >> 64); } return r; }
  Wide operator-() const { Wide r; Word c = 1; for (int i = 0; i < 16; i++) { Big t = Big(~part[i]) + c; r.part[i] = Word(t); c = Word(t >> 64); } return r; }
  Wide operator-(const Wide& o) const { return *this + -o; }
  Wide operator*(const Wide& o) const {
    Wide r; for (int i = 0; i < 16; i++) { if (!part[i]) continue; Word c = 0; for (int j = 0; i + j < 16; j++) { Big t = Big(part[i]) * o.part[j] + r.part[i + j] + c; r.part[i + j] = Word(t); c = Word(t >> 64); } } return r;
  }
  void shift(int k) { for (; k >= 32; k -= 32) times(Word(1) << 32); times(Word(1) << k); }
  Long plain() const { Long l; for (Word x : part) { l.part.push_back(uint32_t(x)); l.part.push_back(uint32_t(x >> 32)); } l.trim(); return l; }
};
Wide power(const Wide& a, int n) { Wide r(1); while (n-- > 0) r = r * a; return r; }
struct Term {  // one kind of summand: which head, the low characters of its points (4 bits each), and how many open pairs of each type are in the set
  Word head, low, in[2];
  bool operator==(const Term& o) const { return head == o.head && low == o.low && in[0] == o.in[0] && in[1] == o.in[1]; }
};
struct TermHash { size_t operator()(const Term& t) const { Word h = t.head * 0x9E3779B97F4A7C15ull; for (Word x : {t.low, t.in[0], t.in[1]}) h = (h ^ h >> 29 ^ x) * 0xBF58476D1CE4E5B9ull; return h ^ h >> 32; } };
typedef std::unordered_map<Term, __int128, TermHash> Terms;
struct Split { std::vector<int> size; Word ways; };  // the points of a block put into classes with equal u: the sizes, falling, and in how many ways
std::vector<Split> splits(int m) {
  std::vector<Split> all; std::vector<int> now; Word whole = 1; for (int i = 2; i <= m; i++) whole *= i;
  auto go = [&](auto& self, int left, int most) -> void {
    if (!left) {
      Word d = 1; int run = 0; for (size_t i = 0; i < now.size(); i++) { run = i && now[i] == now[i - 1] ? run + 1 : 1; d *= run; for (int k = 2; k <= now[i]; k++) d *= k; }
      all.push_back({now, whole / d}); return;
    }
    for (int s = std::min(left, most); s; s--) { now.push_back(s); self(self, left - s, s); now.pop_back(); }
  };
  go(go, m, m); return all;
}
// The span P of the fixed directions of a block, fully reduced, the highest bit first. rest() is linear, 0 on P and only there.
struct Span {
  int row[8] = {}, n = 0;
  int rest(int a) const { for (int i = 0; i < n; i++) if (a >> top(row[i]) & 1) a ^= row[i]; return a; }
  static int top(int a) { return 31 - __builtin_clz(a); }
  void add(int a) { a = rest(a); if (!a) return; for (int i = 0; i < n; i++) if (row[i] >> top(a) & 1) row[i] ^= a; row[n++] = a; }
  int inside(int bits) const {  // the vectors of P that have only the lowest bits, as a set of bits
    int set = 0; for (int a = 0; a < 1 << bits; a++) if (!rest(a)) set |= 1 << a; return set;
  }
};
struct Groups : Chance {  // the sheet. Lists with nine different z's are left to Chance
  const Pattern* g; std::vector<std::vector<Split>> split; std::unordered_map<std::string, Word> number; Terms terms;
  Groups(const Pattern& q, int c) : Chance(q, c), g(&q) { for (int m = 0; m <= 9; m++) split.push_back(splits(m)); }
  void start(const Groups& o) { Chance::start(static_cast<const Chance&>(o)); }
  int blocks = 0, size[9] = {}, at[9] = {}; Span span[9]; int inLow[9] = {}; const Split* chosen[9] = {};
  Word fixedRow[64] = {}, fixedSign[64] = {}, fixedPivots = 0; int fixedRank = 0, fixedPairs[8] = {};
  void finish(Word w, int pairs, const std::array<int, 9>& z) {
    if (bad) return;
    int T = 1; while (T * (T - 1) / 2 < pairs) T++;
    blocks = 0; for (int i = 0; i < T; i++) { if (i && z[i] == z[i - 1]) size[blocks - 1]++; else { at[blocks] = z[i]; size[blocks++] = 1; } }
    if (blocks == T) { Chance::finish(w, pairs, z); return; }
    // B: the equations for the first points of the blocks, and the fixed directions of every block
    fixedPivots = 0; fixedRank = 0; for (int& k : fixedPairs) k = 0;
    for (int b = 0; b < blocks; b++) span[b] = Span();
    for (int b = 1; b < blocks; b++) for (int a = 0; a < b; a++) {
      int d = at[a] ^ at[b], k = g->kind[d]; const auto& t = weight[k]; if (t[0] && t[1]) continue;
      if (!t[0] && !t[1]) return;
      fixedPairs[k] += size[a] * size[b]; span[a].add(g->p[d]); span[b].add(g->p[d]);
      Word x = first(a, b, g->p[d]), s = g->h[d] ^ (t[0] ? 0 : 1);
      while (x) { int i = 63 - __builtin_clzll(x); if (!(fixedPivots >> i & 1)) { fixedPivots |= Word(1) << i; fixedRow[i] = x; fixedSign[i] = s; fixedRank++; break; } x ^= fixedRow[i]; s ^= fixedSign[i]; }
      if (!x && s) return;
    }
    for (int b = 0; b < blocks; b++) inLow[b] = span[b].inside(g->low);
    choose(0, w, T);
  }
  Word first(int a, int b, int p) const { return (a ? Word(p) << (g->N * (a - 1)) : 0) | (b ? Word(p) << (g->N * (b - 1)) : 0); }
  void choose(int b, Word w, int T) {  // A: every way to put the points of each block into classes with equal u
    if (b == blocks) { add(w, T); return; }
    for (const Split& s : split[size[b]]) { chosen[b] = &s; choose(b + 1, w * s.ways, T); }
  }
  void add(__int128 w, int T) {
    int order[9], from[9], n = 0, used = g->N * T + fixedRank, open = g->N * (blocks - 1), quotient[9]; std::string text[9], head; const int high = g->N - g->low;
    for (int b = 0; b < blocks; b++) {
      const auto& s = chosen[b]->size; int m = int(s.size()); order[b] = b; used += span[b].n * (m - 1) - g->N * m;
      if (s[0] > 1 || m > 1) { text[b] = {char(m), char(inLow[b] & 255), char(inLow[b] >> 8)}; for (int x : s) text[b] += char(x); }
    }
    std::stable_sort(order, order + blocks, [&](int a, int b) { return text[a] > text[b]; });
    for (int i = 0; i < blocks; i++) { int b = order[i], m = int(chosen[b]->size.size()); from[b] = n; for (int j = 0; j < m; j++, n++) if (j) { quotient[n] = open; open += high; } }
    // D: the open pairs. Unknowns: the first points, and for the other points the part of the direction that is neither fixed nor low
    int type[20], all[20], types = 0; Word mask[20], row[64], marks[64], low[64], have = fixedPivots, set[36], setLow[36]; int sets = 0, id = 0;
    for (int b = 1; b < blocks; b++) for (int a = 0; a < b; a++) {
      int d = at[a] ^ at[b], k = g->kind[d], p = g->p[d]; if (!weight[k][0] || !weight[k][1]) continue;
      Word start = first(a, b, p), sign = Word(g->h[d]) << 63; int ends[2] = {a, b}; int rest[2] = {span[a].rest(p), span[b].rest(p)};
      for (size_t i = 0; i < chosen[a]->size.size(); i++) for (size_t j = 0; j < chosen[b]->size.size(); j++, id++) {
        Word x = start, m = sign | Word(1) << id, l = 0; size_t who[2] = {i, j};
        for (int e = 0; e < 2; e++) if (int c = ends[e]; who[e]) {
          int v = from[c] + int(who[e]); x ^= Word(rest[e] >> g->low) << quotient[v];
          l ^= Word(rest[e] & ((1 << g->low) - 1)) * (Word(1) << 4 * v | Word(1) << 4 * from[c]);  // the first point gets the sum of the others
        }
        int name = k << 8 | chosen[a]->size[i] * chosen[b]->size[j], t = 0; while (t < types && type[t] != name) t++;
        if (t == types) { if (types == 20) { std::puts("too many types of pairs"); std::exit(1); } type[types] = name; all[types] = 0; mask[types++] = 0; }
        all[t]++; mask[t] |= Word(1) << id;
        while (x) {
          int i2 = 63 - __builtin_clzll(x);
          if (!(have >> i2 & 1)) { have |= Word(1) << i2; row[i2] = x; marks[i2] = m; low[i2] = l; break; }
          if (fixedPivots >> i2 & 1) { x ^= fixedRow[i2]; m ^= fixedSign[i2] << 63; } else { x ^= row[i2]; m ^= marks[i2]; l ^= low[i2]; }
        }
        if (!x) { set[sets] = m; setLow[sets++] = l; }
      }
    }
    for (int i = 1; i < types; i++) for (int j = i; j && type[j] < type[j - 1]; j--) { std::swap(type[j], type[j - 1]); std::swap(all[j], all[j - 1]); std::swap(mask[j], mask[j - 1]); }
    head += char(used); for (size_t k = 0; k < weight.size(); k++) head += char(fixedPairs[k]);
    head += char(types); for (int t = 0; t < types; t++) { head += char(type[t] >> 8); head += char(type[t] & 255); head += char(all[t]); }
    bool sorting = false; for (int i = 0; i < blocks; i++) { head += text[order[i]]; sorting |= chosen[i]->size.size() > 2; }
    Word h = number.emplace(head, number.size()).first->second, s = 0, l = 0;
    for (Word t = 1;; t++) {  // every sum of the sets once
      Term k{h, l, {0, 0}}; for (int i = 0; i < types; i++) k.in[i / 10] |= Word(ones(s & mask[i])) << (6 * (i % 10));
      if (sorting && l) for (int b = 0; b < blocks; b++) {  // points of one block with the same size can change places
        const auto& c = chosen[b]->size; for (size_t i = 1; i < c.size(); i++) for (size_t j = i; j && c[j] == c[j - 1]; j--) {
          int q = 4 * (from[b] + int(j)); Word y = (k.low >> q ^ k.low >> (q - 4)) & 15; if ((k.low >> q & 15) >= (k.low >> (q - 4) & 15)) break; k.low ^= y << q | y << (q - 4);
        }
      }
      terms[k] += s >> 63 ? -w : w;
      if (t >> sets) return;
      int i = __builtin_ctzll(t); s ^= set[i]; l ^= setLow[i];
    }
  }
};
// C and E: the sum over the low bits inside one block, for one color. chance[l]: the weight for two points with low bits l apart and different u.
struct Inside {
  int low; std::vector<Word> chance; std::vector<Wide> merged;  // merged[s]: the correction for s points with equal u
  typedef std::pair<std::vector<int>, int> Shape;               // the sizes of the classes, and the fixed low directions
  std::map<Shape, std::map<Word, Wide>> value;                  // the second key: the characters of all points of the block
  Inside(const Pattern& g, int c) : low(g.low), merged(10) {
    for (int r : g.first) chance.push_back(Word(c ? g.whole - r : r));
    Word same = Word(c ? g.whole - g.zero : g.zero);
    for (int s = 1; s <= 9; s++) {
      Wide v = power(Wide(same), s * (s - 1) / 2);
      for (const Split& p : splits(s)) if (p.size.size() > 1) {
        int left = s * (s - 1) / 2; Wide t(p.ways); for (int x : p.size) { left -= x * (x - 1) / 2; t = t * merged[x]; }
        v = v - t * power(Wide(chance[0]), left);
      }
      merged[s] = v;
    }
  }
  std::vector<int> places(int q) const { std::vector<int> r; for (int l = 0; l < 1 << low; l++) { bool ok = true; for (int a = 0; a < 1 << low; a++) if (q >> a & 1 && ones(a & l) & 1) ok = false; if (ok) r.push_back(l); } return r; }
  void direct(const Shape& s, Word chars, Wide& sum) const {  // points with equal size and character: only rising places, times the orders
    struct Point { int size, chi; }; std::vector<Point> p; int m = int(s.first.size()); for (int i = 1; i < m; i++) p.push_back({s.first[i], int(chars >> 4 * i & 15)});
    std::sort(p.begin(), p.end(), [](Point a, Point b) { return std::make_pair(a.size, a.chi) < std::make_pair(b.size, b.chi); });
    std::vector<int> free = places(s.second); int where[9] = {}; sum = Wide(0);
    auto go = [&](auto& self, size_t i, const Wide& v, bool minus, int run, int group, Word orders) -> void {
      if (i == p.size()) { Wide t = v; t.times(orders); sum = minus ? sum - t : sum + t; return; }
      bool like = i && p[i].size == p[i - 1].size && p[i].chi == p[i - 1].chi; int g = like ? group + 1 : 1;
      for (int f = like ? where[i - 1] : 0; f < int(free.size()); f++) {
        Wide t = v; int l = free[f]; bool zero = false; Word hold = 1;
        auto put = [&](Word c, int n) { zero |= !c; while (n-- > 0 && !zero) { if (hold >> 43) { t.times(hold); hold = 1; } hold *= c; } };
        put(chance[l], s.first[0] * p[i].size); for (size_t j = 0; j < i; j++) put(chance[l ^ free[where[j]]], p[i].size * p[j].size);
        if (zero) continue;
        t.times(hold); where[i] = f; int r = like && f == where[i - 1] ? run + 1 : 1;
        self(self, i + 1, t, minus ^ (ones(l & p[i].chi) & 1), r, g, orders * g / r);
      }
    };
    go(go, 0, Wide(1), false, 0, 0, 1);
  }
  void transform(const Shape& s, std::map<Word, Wide>& want) const {  // all characters at once
    int m = int(s.first.size()), bits = low * (m - 1); std::vector<Wide> a(size_t(1) << bits); std::vector<int> free = places(s.second); std::vector<int> l(m, 0);
    auto go = [&](auto& self, int i, size_t to, const Wide& v) -> void {
      if (i == m) { a[to] = v; return; }
      for (int x : free) { l[i] = x; Wide t = v; for (int j = 0; j < i; j++) for (int n = s.first[i] * s.first[j]; n > 0; n--) t.times(chance[x ^ l[j]]); self(self, i + 1, to | size_t(x) << low * (i - 1), t); }
    };
    go(go, 1, 0, Wide(1));
    for (int b = 0; b < bits; b++) for (size_t i = 0; i < a.size(); i++) if (!(i >> b & 1)) { Wide x = a[i], y = a[i | size_t(1) << b]; a[i] = x + y; a[i | size_t(1) << b] = x - y; }
    for (auto& w : want) { size_t i = 0; for (int k = 1; k < m; k++) i |= size_t(w.first >> 4 * k & 15) << low * (k - 1); w.second = a[i]; }
  }
  void fill() { for (auto& s : value) { int m = int(s.first.first.size()); if (m > 6 || s.second.size() < 3) for (auto& w : s.second) direct(s.first, w.first, w.second); else transform(s.first, s.second); } }
};
LongAnswer countWithGroups(const Pattern& g, int T, int L, int threads, bool talk) {  // F: everything over 2^(2 N (T-1) + 1 + pairs) * whole^pairs
  int pairs = T * (T - 1) / 2; Wide total; Word lists = 0; bool complete = true, falling = groupsCanChangePlaces(g, L);
  for (int c = 0; c < 2; c++) {
    Groups empty(g, c); Big weight = 0; std::unordered_map<Word, __int128> sum; Inside inside(g, c); const auto& t = empty.weight;
    std::unordered_map<std::string, Word> number; std::vector<std::string> heads; Terms terms;
    for (auto& w : walk(g, T, L, falling, empty, threads, talk)) {
      weight += w.weight; lists += w.lists; for (auto& x : w.sheet.sum) sum[x.first] += x.second;
      std::vector<Word> name(w.sheet.number.size());
      for (auto& x : w.sheet.number) { auto r = number.emplace(x.first, heads.size()); if (r.second) heads.push_back(x.first); name[x.second] = r.first->second; }
      for (auto& x : w.sheet.terms) { Term k = x.first; k.head = name[k.head]; terms[k] += x.second; }
      Terms().swap(w.sheet.terms);
    }
    complete = complete && weight == Big(1) << (g.N * (T - 1));
    for (auto& x : sum) {  // lists with different z's: the sum of step 8
      Wide term(x.second); int left = pairs;
      for (size_t k = 1; k < t.size(); k++) {
        int all = x.first >> (12 * k - 6) & 63, in = x.first >> (12 * k - 12) & 63, a = t[k][0], b = t[k][1];
        for (int i = 0; i < all; i++, left--) { int f = !a || !b ? 2 * (a + b) : i < in ? a - b : a + b; if (f < 0) term = -term; term.times(Word(std::abs(f))); }
      }
      while (left-- > 0) term.times(2 * Word(g.whole));
      term.shift(g.N * (T - 1)); total = total + term;
    }
    struct Head { int used; Wide fixed; std::vector<std::array<int, 3>> type; std::vector<Inside::Shape> block; }; std::vector<Head> read;
    for (const std::string& s : heads) {
      Head h; size_t i = 0; auto next = [&] { return int((unsigned char)s[i++]); }; h.used = next(); h.fixed = Wide(1);
      for (size_t k = 0; k < t.size(); k++) for (int n = next(); n > 0; n--) h.fixed.times(Word(t[k][0] + t[k][1]));
      for (int n = next(); n > 0; n--) { int k = next(), m = next(), a = next(); h.type.push_back({k, m, a}); h.used += a; }
      while (i < s.size()) { int m = next(), q = next(); q |= next() << 8; std::vector<int> sizes; for (int j = 0; j < m; j++) { sizes.push_back(next()); h.fixed = h.fixed * inside.merged[sizes.back()]; } h.block.push_back({sizes, q}); h.used += (g.low - ones(ones(q) - 1)) * (m - 1); }
      read.push_back(h);
    }
    auto each = [&](const Term& k, auto what) { int v = 0; for (auto& b : read[k.head].block) { int m = int(b.first.size()); if (m > 1) what(b, k.low >> 4 * v & ((Word(1) << 4 * m) - 1)); v += m; } };
    for (auto& x : terms) if (x.second) each(x.first, [&](const Inside::Shape& b, Word chars) { inside.value[b][chars]; });
    if (talk) { size_t n = 0; for (auto& s : inside.value) n += s.second.size(); std::fprintf(stderr, "  %zu kinds of summands, %zu heads, %zu sums inside a block\n", terms.size(), heads.size(), n); }
    inside.fill();
    std::map<std::array<int, 3>, Wide> known; auto open = [&](int k, int m, int in) -> const Wide& {
      auto r = known.emplace(std::array<int, 3>{k, m, in}, Wide()); if (r.second) { Wide a = power(Wide(t[k][0]), m), b = power(Wide(t[k][1]), m); r.first->second = in ? a - b : a + b; } return r.first->second;
    };
    std::map<std::array<int, 4>, Wide> runs; auto run = [&](int k, int m, int all, int in) -> const Wide& {
      auto r = runs.emplace(std::array<int, 4>{k, m, all, in}, Wide()); if (r.second) r.first->second = power(open(k, m, 1), in) * power(open(k, m, 0), all - in); return r.first->second;
    };
    for (auto& x : terms) if (x.second) {
      const Head& h = read[x.first.head]; Wide v = h.fixed * Wide(x.second);
      for (size_t i = 0; i < h.type.size(); i++) v = v * run(h.type[i][0], h.type[i][1], h.type[i][2], int(x.first.in[i / 10] >> (6 * (i % 10)) & 63));
      each(x.first, [&](const Inside::Shape& b, Word chars) { v = v * inside.value[b][chars]; });
      int up = g.N * (T - 1) + 2 * pairs - h.used; if (up < 0) { std::puts("a negative power of 2, this is a mistake in the program"); std::exit(1); }
      v.shift(up); total = total + v;
    }
  }
  return {LongFraction(total.plain(), 2 * g.N * (T - 1) + 1 + pairs * (1 + power(g.whole, 2)), pairs * power(g.whole, 5)), lists, complete, falling};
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
  int T, whole, scale; std::vector<int> red; Big sum = 0; int part[10] = {}; bool origin;
  Definition(const Pattern& g, int t, int turned, bool o = false) : T(t), whole(g.whole), scale(2 * g.N * (o ? t - 1 : t)), origin(o) {  // turned: the chance for this XOR of labels is changed on purpose, -1 for none
    for (int d = 0; d < 1 << 2 * g.N; d++) { int z = d >> g.N; auto k = g.kinds[g.kind[z]]; red.push_back(color(g, d % (1 << g.N), z) ? k.second : k.first); if (g.groups && !z) red.back() = d ? g.first[d & ((1 << g.low) - 1)] : g.zero; }
    if (turned >= 0) red[turned] = (red[turned] + 1) % (whole + 1);
  }
  void go(int v, int run, Word orders, Big allRed, Big allBlue) {
    if (v == T) { sum += (allRed + allBlue) * orders; return; }
    for (int y = origin && v == 1 ? 0 : part[v - 1]; y < int(red.size()); y++) {
      Big r = allRed, b = allBlue; int same = y == part[v - 1] && !(origin && v == 1) ? run + 1 : 1;
      for (int i = 0; i < v; i++) { int c = red[part[i] ^ y]; r *= c; b *= whole - c; }
      if (r || b) { part[v] = y; go(v + 1, same, orders * (origin ? v : v + 1) / same, r, b); }
    }
  }
  LongFraction value(int threads) {
    std::atomic<int> next(0); std::vector<Definition> job(threads, *this); std::vector<std::thread> pool;  // the threads share out the choices of the first part
    for (Definition& d : job) pool.emplace_back([&next, &d] { while ((d.part[0] = next++) < (d.origin ? 1 : int(d.red.size()))) d.go(1, 1, 1, 1, 1); });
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
// The definition with chances of six digits and up to nine points, for few parts. The numbers get too long for Big, so only their remainders for two primes
// are kept: a wrong fraction would pass with a chance of about 2^-62. Point 0 sits at the label 0 (step 1). The others are chosen as in Definition.
const Word primes[2] = {2147483647, 2147483629};
struct Remainders {
  int T, parts; Word prime, chance[2][256], left[10][256], total = 0;  // left[v][y]: the product of the chances of y with the points before v
  Remainders(const Pattern& g, int t, Word q) : T(t), parts(1 << 2 * g.N), prime(q) {
    for (int d = 0; d < parts; d++) {
      int z = d >> g.N, u = d % (1 << g.N), blue = color(g, u, z); auto k = g.kinds[g.kind[z]]; int red = blue ? k.second : k.first;
      if (g.groups && !z) red = u ? g.first[u & ((1 << g.low) - 1)] : g.zero;
      chance[0][d] = Word(red) % q; chance[1][d] = Word(g.whole - red) % q;
    }
  }
  void go(const Word* f, int v, int last, int run, Word orders, Word product) {
    if (v == T) { total = (total + product * (orders % prime)) % prime; return; }
    for (int y = last; y < parts; y++) {
      Word w = product * left[v][y] % prime; int same = v > 1 && y == last ? run + 1 : 1; if (!w) continue;
      if (v + 1 < T) for (int x = y; x < parts; x++) left[v + 1][x] = left[v][x] * f[x ^ y] % prime;
      go(f, v + 1, y, same, orders * v / same, w);
    }
  }
  Word value() { for (auto& f : chance) { for (int x = 0; x < parts; x++) left[1][x] = f[x]; go(f, 1, 0, 0, 1, 1); } return total; }
};
Word powerOf(Word a, Word n, Word q) { Word r = 1; for (a %= q; n; n >>= 1, a = a * a % q) if (n & 1) r = r * a % q; return r; }
bool fits(const Pattern& g, int T, const LongFraction& f, const Word (&want)[2]) {  // is f the fraction whose S times parts^(T-1) * whole^pairs has these remainders?
  int pairs = T * (T - 1) / 2; bool ok = true;
  for (int i = 0; i < 2; i++) {
    Word q = primes[i], top = 0; for (size_t k = f.top.part.size(); k-- > 0;) top = ((top << 32) + f.top.part[k]) % q;
    top = top * powerOf(2, 2 * g.N * (T - 1), q) % q * powerOf(g.whole, pairs, q) % q;
    ok = ok && top == want[i] * powerOf(2, f.twos + pairs - 1, q) % q * powerOf(5, f.fives, q) % q;
  }
  return ok;
}
bool sameAsRemainders(const Pattern& g, int T, const LongFraction& f) { Word want[2] = {Remainders(g, T, primes[0]).value(), Remainders(g, T, primes[1]).value()}; return fits(g, T, f, want); }
Pattern otherChance(const Pattern& g, int m) { Pattern o = g; o.first[m] += o.first[m] < g.whole ? 1 : -1; return o; }  // one chance in row 0 changed on purpose
int testGroups(int threads, bool all) {  // chances for groups in row 0: by the definition, and by the fast count. all: also the cases that take long
  int cases = 0, wrong = 0, noticed = 0, places = 0, rows = 0, alone = 0;
  for (int N = 2; N <= 5; N++) for (int T = 4; T <= (N == 2 ? 7 : N == 3 ? 6 : N == 4 ? 5 : 4); T++) for (int low = 1; low <= std::min(N, 4); low++) for (int L = low; L <= N; L++) for (int seed = 1; seed < 5; seed++) {
    if (N >= 4 && seed > 2) continue;
    if (N == 5 && (low < 3 || L < 4)) continue;
    if (!all && (N == 5 || N + T > 9 || (N + T == 9 && seed > 1) || (N == 2 && T > 5 && seed > 2))) continue;
    int number = 10000 * N + 1000 * T + 100 * L + 10 * low + seed; std::mt19937 r(number); Pattern g = randomPattern(N, L, number);
    if (seed % 2) addRandomChances(g, L, number / 2 * 2 + (seed == 1)); else { g.whole = 5; g.kinds = {{5, 0}}; }
    if (seed == 4 && T == 4 && N < 4) { g.whole = 100000; g.kinds = {{100000, 0}, {99934, 0}}; for (int z = 1 << L; z < 1 << N; z++) g.kind[z] = 1; }
    int i = 0; do i = r() % (1 << L); while (g.p[i] >> low); std::swap(g.p[0], g.p[i]);  // p(0) has only low bits
    g.kind[0] = 0; g.groups = true; g.low = low; g.zero = color(g, 0, 0) ? 0 : g.whole;
    for (int u = 0; u < 1 << low; u++) g.first.push_back(r() % 4 ? int(r() % (g.whole + 1)) : color(g, u, 0) ? 0 : g.whole);
    bool shears = shearsKeepColors(g, L); LongAnswer a = countWithGroups(g, T, L, threads, false); bool origin = all ? N > 3 && N + T > 8 : N + T > 7;
    LongFraction value = Definition(g, T, -1, origin).value(threads); bool ok = shears && a.complete && a.value == value; cases++; wrong += !ok; places += a.falling; bool other = false; for (int z = 1; z < 1 << N; z++) for (int c : {g.kinds[g.kind[z]].first, g.kinds[g.kind[z]].second}) other |= c > 0 && c < g.whole; (other ? rows : alone)++;
    noticed += !(a.value == Definition(otherChance(g, 1 + r() % ((1 << low) - 1)), T, -1, origin).value(threads));  // now the two should differ
    std::printf("%d points, %4d parts, L = %d, groups by u mod %2d, %s chances in other rows: by the definition%s %s, fast count %s, %s\n", T, 1 << 2 * N, L, 1 << low, other ? "with" : "  no",
                origin ? " (point 0 at 0)" : "", value.decimal().c_str(), a.value.decimal().c_str(), ok ? "equal as fractions" : "WRONG"); std::fflush(stdout);
  }
  std::printf("%d cases with groups in row 0, %d wrong. %d with chances in other rows too, %d without. Step 6 was used in %d. With one chance in row 0 changed on purpose, %d of %d no longer agree.\n", cases, wrong, rows, alone, places, noticed, cases);
  return !wrong && places && noticed == cases ? 0 : 1;
}
int testMorePoints(int threads, bool all) {  // eight and nine points, chances of six digits. At most one row besides row 0 is open, else the fast count is slow here
  int cases = 0, wrong = 0, noticed = 0;
  for (int T = 8; T <= 9; T++) for (int form = 0; form < 3; form++) for (int open = 0; open < (form < 2 ? 2 : 1); open++) for (int seed = 1; seed <= (all ? 6 : 2); seed++) {
    int L = form < 2 ? 2 : 1, low = form ? 1 : 2, number = 1000 * T + 100 * form + 10 * open + seed; std::mt19937 r(number); Pattern g = randomPattern(2, L, number);
    int i = 0; do i = r() % (1 << L); while (g.p[i] >> low); std::swap(g.p[0], g.p[i]);
    g.whole = 1000000; g.kinds = {{1000000, 0}, {900000 + int(r() % 100000), 0}}; if (open) g.kind[3] = 1;
    g.groups = true; g.low = low; g.zero = color(g, 0, 0) ? 0 : g.whole; for (int u = 0; u < 1 << low; u++) g.first.push_back(1 + int(r() % 999999));
    LongAnswer a = countWithGroups(g, T, L, threads, false); bool ok = shearsKeepColors(g, L) && a.complete && sameAsRemainders(g, T, a.value); cases++; wrong += !ok;
    noticed += !sameAsRemainders(otherChance(g, 1), T, a.value);
    std::printf("%d points,   16 parts, L = %d, groups by u mod %d, %d open rows: fast count %s, %s\n", T, L, 1 << low, open, a.value.decimal().c_str(), ok ? "the same remainders as the definition" : "WRONG"); std::fflush(stdout);
  }
  {  // more than ten types of pairs: 8 points, five open kinds of rows. The definition takes minutes here, so its remainders stand in the program and only "test long" counts them again
    Pattern g{3, {0, 3, 2, 3, 6, 5, 0, 2}, {0, 0, 1, 0, 0, 1, 0, 1}, 1000000, {{1000000, 0}, {704504, 718736}, {379313, 834293}, {363915, 762376}, {11447, 999238}, {85210, 832722}}, {0, 1, 2, 3, 4, 5, 1, 2}};
    g.groups = true; g.low = 3; g.zero = 1000000; g.first = {816473, 275804, 492003, 420820, 464993, 215352, 120186, 102748};
    const Word want[2] = {210099498, 266522371}; LongAnswer a = countWithGroups(g, 8, 3, threads, false); bool ok = a.complete && fits(g, 8, a.value, want);
    if (all) ok = ok && sameAsRemainders(g, 8, a.value);
    cases++; wrong += !ok; const Word off[2] = {want[0] + 1, want[1]}; noticed += !fits(g, 8, a.value, off);
    std::printf("8 points,   64 parts, five open kinds of rows: fast count %s, %s\n", a.value.decimal().c_str(), !ok ? "WRONG" : all ? "the same remainders as the definition" : "the stored remainders of the definition"); std::fflush(stdout);
  }
  std::printf("%d cases with 8 and 9 points, %d wrong. With one number changed on purpose, %d of %d no longer agree.\n", cases, wrong, noticed, cases);
  return !wrong && noticed == cases ? 0 : 1;
}
int testCommandLine(int threads);
int test(int threads, bool all) {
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
  bool more = testGroups(threads, all) == 0; more = testMorePoints(threads, all) == 0 && more; more = testCommandLine(threads) == 0 && more;
  bool pass = testChances(threads) == 0 && more && wrong == 0 && noticed > 0; std::puts(pass ? "test passed" : "TEST FAILED"); return pass ? 0 : 1;
}
Pattern empty128() { return Pattern{7, {}, {}}; }
int stop(const std::string& why) { std::printf("Stopped: %s\n", why.c_str()); return 1; }
int nineWithChances(const Pattern& g, int L, int threads, int T) {
  std::puts("Red is counted first, then blue."); std::fflush(stdout);
  auto t0 = std::chrono::steady_clock::now(); LongAnswer a = g.groups ? countWithGroups(g, T, L, threads, true) : countWithChances(g, T, L, threads, true);
  if (!a.complete) return stop("the weights of the lists do not add up to the number of all lists, so lists are missing. This is a mistake in the program.");
  double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("%llu lists of z for both colors, the weights add up to 2^%d for each, %.0f s\n", (unsigned long long)a.lists, g.N * (T - 1), s);
  std::printf("value = %s (times 2^-%d)\n      <= %s (rounded up)\n", a.value.show().c_str(), T * (T - 1) / 2 - 1, a.value.decimal().c_str()); return 0;
}
int nine(const Pattern& g, int threads, bool control, int T = 9) {
  int L = 1; while (!shearsKeepColors(g, L)) L++;  // it ends: for L = 7 there is no shear left to check
  if (L > 5 && (g.chances() || g.groups)) {
    Pattern plain = g; plain.kinds = {{g.whole, 0}}; plain.kind.assign(128, 0); plain.groups = false;
    if (shearsKeepColors(plain, 5)) return stop("the pattern has the form that the shortcut of step 3 needs, but the chances do not: all rows from 32 on must have the same ones.");
  }
  if (L > 5) return stop("this pattern does not have the form that the shortcut of step 3 in WHY.md needs, and without it the count takes days.");
  std::printf("The shears keep every color for L = %d.\n", L); std::fflush(stdout);
  if (g.chances() || g.groups) return nineWithChances(g, L, threads, T);
  if (T != 9) return stop("-points goes with chances.");
  auto t0 = std::chrono::steady_clock::now(); Answer a = count(g, 9, L, threads, true);
  if (!a.complete) return stop("the weights of the lists do not add up to the number of all lists, so lists are missing. This is a mistake in the program.");
  double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("%llu lists of z, their weights add up to 2^56, %.0f s\n", (unsigned long long)a.lists, s);
  std::printf("value = %s (times 2^-35)\n", a.value.show().c_str());
  if (!control) { std::printf("      <= %s (rounded up)\n", a.value.decimal(true).c_str()); return 0; }
  bool ok = a.value.decimal(false) == "0.603008335238";
  std::printf("      = %s... (cut off), published 0.603008335238: %s\n", a.value.decimal(false).c_str(), ok ? "control passed" : "CONTROL FAILED"); return ok ? 0 : 1;
}
const int million = 1000000;
struct Rule { bool blue = false; int from = 0, to = 0, chance = 0; };  // -red 32-127 0.99934: the red places of these rows are red with this chance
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
bool putGroups(Pattern& g, const std::vector<Rule>& groups, const std::vector<Rule>& rules, std::string& why) {
  if (groups.empty()) return true;
  if (g.p[0] > 15) { why = "-first needs p(0) below 16, so that the color in row 0 depends only on u mod 16."; return false; }
  for (const Rule& r : rules) if (r.from == 0) { why = "-first does not go with -red or -blue for row 0."; return false; }
  g.groups = true; g.whole = million; if (!g.chances()) g.kinds = {{million, 0}};
  for (int u = 0; u < 16; u++) g.first.push_back(color(g, u, 0) ? 0 : million);
  g.zero = g.first[0]; std::vector<bool> named(16, false);
  for (const Rule& r : groups) { if (named[r.from]) { why = "-first names u mod 16 = " + std::to_string(r.from) + " twice."; return false; } named[r.from] = true; g.first[r.from] = r.chance; }
  return true;
}
struct Order {  // the command line
  std::vector<std::string> word; std::vector<Rule> rules, groups; int points = 0, threads = std::max(1u, std::thread::hardware_concurrency()); std::string all, wrong;
  Order(const std::vector<std::string>& a) {
    for (size_t i = 0; i < a.size() && wrong.empty(); i++) {
      all += " " + a[i]; std::string one = i + 1 < a.size() ? a[i + 1] : "", two = i + 2 < a.size() ? a[i + 2] : "";
      if (a[i] == "-red" || a[i] == "-blue") {
        Rule r; if (!readRule(a[i], one, two, r)) wrong = a[i] + " needs rows from 0 to 127 and a chance from 0 to 1 with at most 6 digits after the point, like " + a[i] + " 32-127 0.99934.";
        rules.push_back(r); all += " " + one + " " + two; i += 2;
      } else if (a[i] == "-first") {
        Rule r; if (!readRule(a[i], one, two, r) || r.from != r.to || r.from > 15 || one.find('-') != std::string::npos) wrong = "-first needs one number from 0 to 15 and a chance from 0 to 1 with at most 6 digits after the point, like -first 3 0.25.";
        groups.push_back(r); all += " " + one + " " + two; i += 2;
      } else if (a[i] == "-t") { if (!small(one, 1, 999, threads)) wrong = "-t needs a number of threads from 1 to 999."; all += " " + one; i++; }
      else if (a[i] == "-points") { if (!small(one, 4, 9, points)) wrong = "-points needs one number from 4 to 9."; all += " " + one; i++; }
      else word.push_back(a[i]);
    }
  }
  static bool small(const std::string& s, int from, int to, int& v) { if (s.empty() || s.size() > 3 || s.find_first_not_of("0123456789") != std::string::npos) return false; v = std::stoi(s); return v >= from && v <= to; }
};
std::string readPattern(const std::string& file, Pattern& g) {  // returns what is wrong, or nothing
  std::istringstream in(file); std::string line; std::vector<bool> used(128, false);
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line); int z, p, h; std::string more; int row = int(g.p.size());
    if (!(is >> z >> p >> h) || is >> more || row > 127 || z != row || p < 0 || p > 127 || h < 0 || h > 1)
      return "row " + std::to_string(row) + " must be \"z p(z) h(z)\", z counting up from 0 to 127, p from 0 to 127, h 0 or 1.";
    if (used[p]) return "p takes the value " + std::to_string(p) + " twice.";
    used[p] = true; g.p.push_back(p); g.h.push_back(h);
  }
  return g.p.size() == 128 ? "" : "the file has " + std::to_string(g.p.size()) + " rows, not 128.";
}
std::string putAll(Pattern& g, const Order& o) {
  std::string why; if (!putChances(g, o.rules)) return "at most 5 different kinds of rows with chances.";
  putGroups(g, o.groups, o.rules, why); return why;
}
std::string sha256(std::string s) {  // the usual checksum, the same as from sha256sum
  auto part = [](long double x) { return uint32_t((x - std::floor(x)) * 4294967296.0L); }; auto turn = [](uint32_t x, int n) { return x >> n | x << (32 - n); };
  uint32_t k[64], h[8]; int n = 0; for (int q = 2; n < 64; q++) { bool prime = true; for (int d = 2; d * d <= q; d++) prime = prime && q % d; if (!prime) continue; if (n < 8) h[n] = part(sqrtl(q)); k[n++] = part(cbrtl(q)); }
  Word bits = 8 * s.size(); s += char(128); while (s.size() % 64 != 56) s += char(0); for (int i = 56; i >= 0; i -= 8) s += char(bits >> i & 255);
  for (size_t at = 0; at < s.size(); at += 64) {
    uint32_t w[64], v[8]; std::copy(h, h + 8, v); for (int i = 0; i < 16; i++) { w[i] = 0; for (int j = 0; j < 4; j++) w[i] = w[i] << 8 | (unsigned char)s[at + 4 * i + j]; }
    for (int i = 16; i < 64; i++) w[i] = w[i - 16] + (turn(w[i - 15], 7) ^ turn(w[i - 15], 18) ^ w[i - 15] >> 3) + w[i - 7] + (turn(w[i - 2], 17) ^ turn(w[i - 2], 19) ^ w[i - 2] >> 10);
    for (int i = 0; i < 64; i++) {
      uint32_t a = v[7] + (turn(v[4], 6) ^ turn(v[4], 11) ^ turn(v[4], 25)) + ((v[4] & v[5]) ^ (~v[4] & v[6])) + k[i] + w[i], b = (turn(v[0], 2) ^ turn(v[0], 13) ^ turn(v[0], 22)) + ((v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]));
      for (int j = 7; j; j--) v[j] = v[j - 1];
      v[4] += a; v[0] = a + b;
    }
    for (int i = 0; i < 8; i++) h[i] += v[i];
  }
  char out[65]; for (int i = 0; i < 8; i++) std::snprintf(out + 8 * i, 9, "%08x", h[i]); return out;
}
std::string sixDigits(int c) { char s[16]; std::snprintf(s, 16, "%d.%06d", c / million, c % million); return s; }
void describe(const Pattern& g, const Order& o, const std::string& file) {  // what is counted, read from the table that the count uses, not from the command
  std::printf("Command: check_k9_first%s\nPattern file %s, sha256 %s\nGroups of %d points.\n", o.all.c_str(), o.word[1].c_str(), sha256(file).c_str(), o.points);
  for (int z = 0, to; z < 128; z = to + 1) {
    to = z; while (to < 127 && g.kind[to + 1] == g.kind[z] && !(g.groups && !z)) to++;
    if (g.groups && !z) {
      std::printf("Row 0: u = 0 is %s. The other places are red with these chances:\n", g.zero ? "red" : "blue");
      for (int m = 0; m < 16; m++) { bool named = std::any_of(o.groups.begin(), o.groups.end(), [&](const Rule& r) { return r.from == m; }); std::printf("  u mod 16 = %2d: %s%s\n", m, sixDigits(g.first[m]).c_str(), named ? "  (-first)" : "  (color of the pattern)"); }
      continue;
    }
    auto k = g.kinds[g.kind[z]]; if (to > z) std::printf("Rows %d to %d: ", z, to); else std::printf("Row %d: ", z);
    if (k.second == 0 && k.first == g.whole) std::puts("the colors of the pattern, no chance.");
    else std::printf("red places are red with chance %s, blue places are red with chance %s.\n", sixDigits(k.first).c_str(), sixDigits(k.second).c_str());
  }
  std::fflush(stdout);
}
// One count through the same steps as from the command line, with the pattern of pattern-k9.txt. Its fraction also stands in WHY-FIRST.md. It is not from this program
// alone: definition_4.cpp counts it from the definition and agrees. Then every chance and every single row or residue of the command is changed once, and the fraction must change.
int testCommandLine(int threads) {
  const int p[32] = {15, 3, 14, 1, 13, 8, 7, 6, 5, 12, 11, 10, 9, 4, 2, 0, 17, 16, 19, 18, 21, 20, 23, 22, 25, 24, 27, 26, 29, 28, 31, 30}, h[32] = {1, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1};
  std::string file = "# z p(z) h(z)\n"; for (int z = 0; z < 128; z++) file += std::to_string(z) + " " + std::to_string(z < 32 ? p[z] : z ^ 1) + " " + std::to_string(z < 32 ? h[z] : z & 1) + "\n";
  const std::vector<std::string> command = {"count", "pattern-k9.txt", "-red", "32-127", "0.93", "-blue", "8", "0.42", "-first", "0", "0.7", "-first", "3", "0.25", "-first", "10", "0.123456", "-points", "4"};
  const std::string want = "13360769904321300061417810982323 / (2^43 * 5^26)";
  auto value = [&](const std::vector<std::string>& c) -> std::string {
    Order o(c); Pattern g = empty128(); std::string why = o.wrong; if (why.empty()) why = readPattern(file, g); if (why.empty()) why = putAll(g, o);
    return !why.empty() ? why : !shearsKeepColors(g, 5) ? "the shears do not keep the chances" : countWithGroups(g, o.points, 5, threads, false).value.show();
  };
  std::string got = value(command); bool ok = got == want; int changed = 0, tried = 0, refused = 0;
  for (size_t i : {4, 7, 10, 13, 16}) { auto c = command; c[i] = "0.5"; tried++; std::string v = value(c); changed += v != want && v.find('/') != std::string::npos; }
  for (size_t i : {6, 9, 12, 15}) { auto c = command; c[i] = "7"; tried++; changed += value(c) != want; }
  const std::vector<std::vector<std::string>> bad = {{"-first", "3"}, {"-first", "3", ".5"}, {"-first", "16", "0.5"}, {"-first", "3-4", "0.5"}, {"-first", "3", "1.5"}, {"-red", "200", "0.4"}, {"-points", "4x"}, {"-points", "10"}, {"-t", "0"}};
  for (auto& b : bad) refused += !Order(b).wrong.empty();
  bool sums = sha256("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" && sha256(file) == "191932c722b44dab2f7609f0bf6c4e5f24a3863cde202d70ea543cb45d9c2a98";
  std::printf("The command line, 4 points, 16384 parts: %s, %s\n%d of %d changed commands give another value, %d of %d wrong ones are refused. The checksums are %s.\n", got.c_str(), ok ? "the known fraction" : "WRONG", changed, tried, refused, int(bad.size()), sums ? "right" : "WRONG");
  return ok && changed == tried && refused == int(bad.size()) && sums ? 0 : 1;
}
int main(int n, char** a) {
  Order o(std::vector<std::string>(a + 1, a + n)); if (!o.wrong.empty()) return stop(o.wrong);
  const auto& word = o.word; bool chances = !(o.rules.empty() && o.groups.empty());
  if (!word.empty() && word[0] != "count" && (chances || o.points)) return stop("chances and -points go with count FILE.");
  if (!o.points) o.points = 9;
  if (word.size() == 1 && word[0] == "test") return test(o.threads, false);
  if (word.size() == 2 && word[0] == "test" && word[1] == "long") return test(o.threads, true);
  if (word.size() == 1 && word[0] == "published") {  // p(z) = z with the last bit turned, h = last bit + a function of degree 4 of the other six
    Pattern g = empty128();
    for (int z = 0; z < 128; z++) {
      int A = (z >> 1 & 3) == 3, B = (z >> 3 & 3) == 3, C = (z >> 5 & 3) == 3;
      g.p.push_back(z ^ 1); g.h.push_back((z & 1) ^ (A & B) ^ (A & C) ^ (B & C));
    }
    return nine(g, o.threads, true);
  }
  if (word.size() != 2 || word[0] != "count") { std::puts("Use: check_k9_first test [long] | published | count FILE [-red ROWS CHANCE] [-blue ROWS CHANCE] [-first M CHANCE] [-points 4..9]   [-t THREADS]"); return 2; }
  std::ifstream in(word[1], std::ios::binary); if (!in) return stop("cannot open " + word[1]);
  std::ostringstream all; all << in.rdbuf(); Pattern g = empty128(); std::string why = readPattern(all.str(), g);
  if (why.empty()) why = putAll(g, o);
  if (!why.empty()) return stop(why);
  describe(g, o, all.str()); return nine(g, o.threads, false, o.points);
}
