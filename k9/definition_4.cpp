// definition_4: counts from the definition how often FOUR random points of a pattern with chances have all 6 connections in one color.
//   ./definition_4 pattern-k9.txt -red 32-127 0.93 -blue 8 0.42 -first 0 0.7 -first 3 0.25 -first 10 0.123456
// The options mean the same as in check_k9_first, and the fraction must be the one that "check_k9_first count" prints with "-points 4".
// It covers four points and not nine, so it does not check the value for nine points. It shares no code with check_k9_first, and it knows
// nothing of the steps in WHY.md and WHY-FIRST.md, except that point 0 may sit at the label 0.
//
// The definition: a part has a label (u,z), here the number 128 z + u. Two points whose labels have the XOR d are joined in red with the chance
// red[d], in blue otherwise, independently of all other pairs. S is the chance that four random points have 6 red or 6 blue connections.
// Adding (XOR) one label to all four changes no XOR of two labels. So point 0 can sit at 0, and the others go through all labels x, y, w:
//   S = the sum over both colors and over all x, y, w of  f(x) f(y) f(w) f(x^y) f(x^w) f(y^w) / 16384^3,   with f = red or f = 1 - red.
// These are 4 million million choices. One known formula shortens this. For a fixed x let g(y) = f(y) f(x^y). Then
//   the sum over y and w of g(y) g(w) f(y^w) = the sum over k of G(k) G(k) F(k) / 16384,
// where F and G are the transforms F(k) = the sum over d of (-1)^(ones in k AND d) f(d), and the same for G and g.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
typedef uint64_t Word;
const int size = 16384, million = 1000000;  // the chances are whole numbers out of one million

void stop(const std::string& why) { std::printf("Stopped: %s\n", why.c_str()); std::exit(1); }
int number(const std::string& s, int most) {
  if (s.empty() || s.size() > 3 || s.find_first_not_of("0123456789") != std::string::npos || std::stoi(s) > most) stop("\"" + s + "\" is not a number from 0 to " + std::to_string(most) + ".");
  return std::stoi(s);
}
int chance(const std::string& s) {  // "0.25" becomes 250000
  bool good = !s.empty() && s.size() <= 8 && (s[0] == '0' || s[0] == '1') && (s.size() == 1 || (s.size() > 2 && s[1] == '.'));
  for (size_t i = 2; i < s.size(); i++) good = good && s[i] >= '0' && s[i] <= '9';
  if (!good) stop("\"" + s + "\" is not a chance from 0 to 1 with at most 6 digits after the point.");
  std::string digits = s.size() > 2 ? s.substr(2) : ""; digits.resize(6, '0');
  int c = (s[0] - '0') * million + std::stoi(digits); if (c > million) stop("a chance is larger than 1.");
  return c;
}
std::vector<int> readTable(int n, char** a) {  // the 16384 chances to be red, from the pattern file and the options
  std::vector<int> p, h, red(size); std::ifstream in(a[1]); std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line); int z, pz, hz;
    if (!(is >> z >> pz >> hz) || z != int(p.size()) || pz < 0 || pz > 127 || hz < 0 || hz > 1 || !(is >> std::ws).eof()) stop("the pattern file needs rows \"z p(z) h(z)\".");
    p.push_back(pz); h.push_back(hz);
  }
  if (p.size() != 128) stop("the pattern file needs 128 rows.");
  for (int v = 0; v < 128; v++) if (std::count(p.begin(), p.end(), v) != 1) stop("p(z) has a value twice.");
  auto blue = [&](int u, int z) { return (__builtin_popcount(u & p[z]) + h[z]) % 2 == 1; };  // f(u, z) = 1
  for (int z = 0; z < 128; z++) for (int u = 0; u < 128; u++) red[128 * z + u] = blue(u, z) ? 0 : million;
  bool rowZero = false, first[16] = {};
  for (int i = 2; i < n; i += 3) {
    std::string name = a[i]; if (i + 2 >= n || (name != "-red" && name != "-blue" && name != "-first")) stop("the options are -red ROWS CHANCE, -blue ROWS CHANCE and -first M CHANCE.");
    std::string where = a[i + 1]; int c = chance(a[i + 2]);
    if (name == "-first") {  // row 0, the places with u mod 16 = m. u = 0 keeps its color
      int m = number(where, 15); if (first[m]) stop("-first names one number twice."); first[m] = true;
      for (int u = m; u < 128; u += 16) if (u) red[u] = c;
    } else {  // the red or the blue places of some rows
      size_t dash = where.find('-'); int from = number(where.substr(0, dash), 127), to = dash == std::string::npos ? from : number(where.substr(dash + 1), 127);
      if (from > to) stop("the rows must go up, like 32-127.");
      rowZero = rowZero || from == 0;
      for (int z = from; z <= to; z++) for (int u = 0; u < 128; u++) if (blue(u, z) == (name == "-blue")) red[128 * z + u] = c;
    }
  }
  for (bool f : first) if (f && rowZero) stop("-first does not go with -red or -blue for row 0.");
  return red;
}

// Everything is counted as a whole number, modulo a prime q below 2^31.
Word power(Word a, Word n, Word q) { Word r = 1; for (a %= q; n; n /= 2, a = a * a % q) if (n % 2) r = r * a % q; return r; }
void transform(std::vector<uint32_t>& a, uint32_t q) {
  for (int half = 1; half < size; half *= 2) for (int i = 0; i < size; i += 2 * half) for (int j = i; j < i + half; j++) {
    uint32_t x = a[j], y = a[j + half], sum = x + y, less = x + q - y;
    a[j] = sum >= q ? sum - q : sum; a[j + half] = less >= q ? less - q : less;
  }
}
Word count(const std::vector<int>& red, uint32_t q) {  // the remainder of S * 16384^3 * million^6, which is a whole number
  Word total = 0; std::vector<uint32_t> f(size), F, g(size);
  for (int color = 0; color < 2; color++) {
    for (int d = 0; d < size; d++) f[d] = color ? million - red[d] : red[d];
    F = f; transform(F, q);
    for (int x = 0; x < size; x++) if (f[x]) {
      for (int y = 0; y < size; y++) g[y] = Word(f[y]) * f[x ^ y] % q;
      transform(g, q);
      Word sum = 0; for (int k = 0; k < size; k++) sum = (sum + Word(g[k]) * g[k] % q * F[k]) % q;
      total = (total + sum * f[x]) % q;
    }
  }
  return total * power(size, q - 2, q) % q;  // divided by 16384
}

struct Long {  // a whole number of 256 bits, 32 in each part, the lowest first
  Word part[8] = {};
  void timesPlus(Word m, Word more) { for (Word& x : part) { more += x * m; x = more & 0xffffffff; more >>= 32; } }
  Word divide(Word m) { Word rest = 0; for (int i = 7; i >= 0; i--) { rest = rest << 32 | part[i]; part[i] = rest / m; rest %= m; } return rest; }  // returns the rest
  bool zero() const { for (Word x : part) if (x) return false; return true; }
};
int main(int n, char** a) {
  if (n < 2) { std::puts("Use: definition_4 FILE [-red ROWS CHANCE] [-blue ROWS CHANCE] [-first M CHANCE]"); return 2; }
  std::vector<int> red = readTable(n, a);
  // The whole number W = S * 16384^3 * million^6 is at most 2^42 * 10^36, less than 2^162. Its remainders for six primes near 2^31 fix it.
  std::vector<Word> prime, digit;  // W = digit[0] + prime[0] * (digit[1] + prime[1] * (digit[2] + ...))
  for (uint32_t q = 2147483647; prime.size() < 6; q -= 2) {
    bool isPrime = true; for (uint32_t d = 3; Word(d) * d <= q; d += 2) isPrime = isPrime && q % d;
    if (!isPrime) continue;
    Word rest = count(red, q); std::printf("remainder of S * 16384^3 * 10^36 for the prime %u: %llu\n", q, (unsigned long long)rest); std::fflush(stdout);
    for (size_t i = 0; i < prime.size(); i++) rest = (rest + q - digit[i] % q) % q * power(prime[i], q - 2, q) % q;
    prime.push_back(q); digit.push_back(rest);
  }
  Long top; for (int i = 5; i >= 0; i--) top.timesPlus(prime[i], digit[i]);
  int twos = 42 + 36 - 5, fives = 36;  // the value is 2^5 S = W / (2^73 * 5^36). Now in lowest terms
  if (top.zero()) { std::puts("value = 0"); return 0; }
  for (Long t = top; twos > 0 && t.divide(2) == 0; twos--) top = t;
  for (Long t = top; fives > 0 && t.divide(5) == 0; fives--) top = t;
  std::string digits; while (!top.zero()) digits.insert(digits.begin(), char('0' + top.divide(10)));
  std::printf("value = %s / (2^%d * 5^%d) (times 2^-5)\n", digits.c_str(), twos, fives);
}
