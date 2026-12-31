// The value of a table for groups of 8 points, once in decimals and once in whole numbers modulo eight primes below 2^61.
//
//     g++ -O3 -march=native -std=c++17 -pthread count8.cpp -o count8
//     ./count8 TABLE THREADS [SKIP]     then: python join8.py OUTPUT
//
// TABLE has 2^12 entries (64 z + u) or 2^13 entries (4096 b + 64 z + u): the chance of red, in units of 1/q.
// The bit b is used as a seventh bit of u. SKIP leaves out the first parts, for tests only. The method is that of count.cpp, only the arithmetic is wider.
//
// The method. One point has the label 0. The numbers z of the other seven run over all sorted lists, and each list is
// counted as often as it can be ordered. For one list we need the mean, over all u, of the product of 28 chances.
// For a fixed z the chance depends on u through a small tree of questions "is the sum of these bits of u odd?".
// The program asks a question only when a chance needs it. The answer is either already fixed by the earlier answers, or
// it is free, and then each answer holds for half of all u. A branch ends as soon as a chance is 0.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
using namespace std;
typedef uint64_t u64;

const int BITS = 7;                              // bits of u, with the extra bit
const int K = 8;
const u64 PRIMES[K] = {2305843009213693951, 2305843009213693921, 2305843009213693907, 2305843009213693723,
                       2305843009213693693, 2305843009213693669, 2305843009213693613, 2305843009213693561};
const u64 SPACE = (1ull << 7 * BITS) - 1;        // the 49 bits of the u of seven points
const u64 ODD = 1ull << 7 * BITS;                // the answer that belongs to an equation

typedef unsigned __int128 u128;
u64 minusInverse[K];                             // -1/p modulo 2^64, for products in the form of Montgomery
inline u64 mul(u64 a, u64 b, int k) {            // a b / 2^64 modulo the prime k
    u128 t = (u128)a * b;
    u64 x = (u64)((t + (u128)((u64)t * minusInverse[k]) * PRIMES[k]) >> 64);
    return x >= PRIMES[k] ? x - PRIMES[k] : x;
}
u64 in(u64 a, int k) { return (u64)(((u128)(a % PRIMES[k]) << 64) % PRIMES[k]); }
struct Rest { u64 r[K]; };
inline Rest mul(const Rest& a, const Rest& b) { Rest c; for (int k = 0; k < K; k++) c.r[k] = mul(a.r[k], b.r[k], k); return c; }
Rest whole(u64 a) { Rest c; for (int k = 0; k < K; k++) c.r[k] = in(a, k); return c; }
Rest inverse(const Rest& a) {
    Rest c = whole(1);
    for (int k = 0; k < K; k++) { u64 b = a.r[k]; for (u64 e = PRIMES[k] - 2; e; e >>= 1, b = mul(b, b, k)) if (e & 1) c.r[k] = mul(c.r[k], b, k); }
    return c;
}
Rest halves[50], ordersRest[5041];

// A node asks for the parity of the bits "form" of u. A leaf has form 0 and holds the chance.
struct Node { int form, child[2]; double chance; bool one; Rest rest; };
vector<Node> tree;
int top[2][64];                                  // the tree of a color and a z

int grow(const vector<int>& set, const vector<int>& entry, int q) {
    bool flat = true;
    for (int u : set) flat &= entry[u] == entry[set[0]];
    if (flat) {
        tree.push_back({0, {0, 0}, (double)entry[set[0]] / q, entry[set[0]] == q, mul(whole(entry[set[0]]), inverse(whole(q)))});
        return tree.size() - 1;
    }
    double best = 1e300;                         // the question that leaves the least mixture behind
    int form = 0;
    for (int f = 1; f < 1 << BITS; f++) {
        vector<int> half[2];
        for (int u : set) half[__builtin_parity(u & f)].push_back(entry[u]);
        if (half[0].empty() || half[1].empty()) continue;
        double mixture = 0;
        for (auto& v : half) {
            sort(v.begin(), v.end());
            double same = 0;
            for (size_t i = 0, j; i < v.size(); i = j) {
                for (j = i; j < v.size() && v[j] == v[i]; j++) {}
                same += (double)(j - i) * (j - i);
            }
            mixture += v.size() - same / v.size();
        }
        if (mixture < best - 1e-9) best = mixture, form = f;
    }
    vector<int> half[2];
    for (int u : set) half[__builtin_parity(u & form)].push_back(u);
    int me = tree.size();
    tree.push_back({form, {0, 0}, 0, false, whole(0)});
    int a = grow(half[0], entry, q), b = grow(half[1], entry, q);
    tree[me].child[0] = a;
    tree[me].child[1] = b;
    return me;
}

struct Counter {
    int color, z[8], first, second;              // z[1] and z[2] are given, the others run
    u64 equation[7 * BITS + 1];                  // one for each bit in "used", with that bit as its lowest
    double sum = 0, half[50];
    u128 total[K] = {};
    long ends = 0;

    Counter() {
        for (int i = 0; i < 50; i++) half[i] = ldexp(1., -i);
    }
    void next(int m, int i, u64 used, double w, const Rest& y, int run, int orders) {
        if (i + 1 < m) read(m, i + 1, top[color][z[i + 1] ^ z[m]], used, w, y, run, orders);
        else place(m + 1, used, w, y, run, orders);
    }
    // Points 0 to m are placed. Read the chance between the points i and m, standing at a node of its tree.
    void read(int m, int i, int node, u64 used, double w, const Rest& y, int run, int orders) {
        const Node& n = tree[node];
        if (!n.form) {
            if (n.chance == 0) return;
            w *= n.chance;
            if (n.one) return next(m, i, used, w, y, run, orders);
            return next(m, i, used, w, mul(y, n.rest), run, orders);
        }
        u64 e = (u64)n.form << BITS * (m - 1);
        if (i) e ^= (u64)n.form << BITS * (i - 1);
        for (u64 common; (common = e & used);) e ^= equation[__builtin_ctzll(common)];
        if (!(e & SPACE)) return read(m, i, n.child[e ? 1 : 0], used, w, y, run, orders);
        int bit = __builtin_ctzll(e);
        for (int odd = 0; odd < 2; odd++) {
            equation[bit] = odd ? e ^ ODD : e;
            read(m, i, n.child[odd], used | 1ull << bit, w, y, run, orders);
        }
    }
    // Place point m. "run" is how often its z stands in the list so far, "orders" how many orders the list has.
    void place(int m, u64 used, double w, const Rest& y, int run, int orders) {
        if (m == 8) {
            int free = __builtin_popcountll(used);
            sum += w * orders * half[free];
            Rest x = mul(mul(y, ordersRest[orders]), halves[free]);
            for (int k = 0; k < K; k++) total[k] += x.r[k];
            ends++;
            return;
        }
        double before = sum;                     // each level adds up its own part, so small numbers are not lost
        sum = 0;
        int from = m == 1 ? first : m == 2 ? second : z[m - 1], to = m == 1 ? first : m == 2 ? second : 63;
        for (int x = from; x <= to; x++) {
            int r = m > 1 && x == z[m - 1] ? run + 1 : 1;
            z[m] = x;
            read(m, 0, top[color][x], used, w, y, r, orders / r);
        }
        sum += before;
    }
};

int main(int n, char** arg) {
    if (n != 3 && n != 4) return puts("count8 TABLE THREADS [SKIP]"), 1;
    for (int k = 0; k < K; k++) { u64 v = 1; for (int i = 0; i < 6; i++) v *= 2 - PRIMES[k] * v; minusInverse[k] = -v; }
    halves[0] = whole(1);
    for (int i = 1; i < 50; i++) halves[i] = mul(halves[i - 1], inverse(whole(2)));
    for (int i = 0; i < 5041; i++) ordersRest[i] = whole(i);
    ifstream file(arg[1]);
    int size = 0, q = 0, bits = 0, two;
    file >> size >> q >> bits;
    for (int i = 0; i < bits; i++) file >> two;
    if (!file || size != 8 || q < 1 || (bits != 12 && bits != 13)) return puts("not a table for 8 points with 12 or 13 bits"), 1;
    vector<int> table(1 << bits);
    for (int& x : table) if (!(file >> x) || x < 0 || x > q) return puts("bad entry"), 1;
    int threads = atoi(arg[2]);
    if (threads < 1) return puts("bad number of threads"), 1;

    vector<int> all(1 << BITS);
    for (size_t u = 0; u < all.size(); u++) all[u] = u;
    for (int color = 0; color < 2; color++) for (int z = 0; z < 64; z++) {
        vector<int> entry(all.size());
        for (int u : all) {
            int x = table[(bits == 13 ? 4096 * (u >> 6) : 0) + 64 * z + (u & 63)];
            entry[u] = color ? q - x : x;
        }
        top[color][z] = grow(all, entry, q);
    }

    struct Task { int color, first, second; };
    vector<Task> task;
    for (int b = 0; b < 64; b++) for (int a = 0; a <= b; a++) for (int color = 1; color >= 0; color--) task.push_back({color, a, b});
    vector<double> part(task.size());
    vector<Rest> partRest(task.size(), whole(0));
    size_t skip = n == 4 ? atol(arg[3]) : 0;
    atomic<size_t> next(skip), done(skip);
    atomic<long> ends(0);
    mutex talk;
    auto start = chrono::steady_clock::now();
    auto seconds = [&] { return chrono::duration<double>(chrono::steady_clock::now() - start).count(); };
    double spoke = 0;
    vector<thread> worker;
    for (int t = 0; t < threads; t++) worker.emplace_back([&] {
        for (size_t j; (j = next++) < task.size();) {
            Counter c;
            c.color = task[j].color, c.first = task[j].first, c.second = task[j].second, c.z[0] = 0;
            c.place(1, 0, 1., whole(1), 0, 5040);
            for (int k = 0; k < K; k++) partRest[j].r[k] = (u64)(c.total[k] % PRIMES[k]);
            part[j] = c.sum, ends += c.ends, done++;
            lock_guard<mutex> lock(talk);
            if (seconds() - spoke > 60) spoke = seconds(), fprintf(stderr, "%zu of %zu parts, %.0f s\n", (size_t)done, task.size(), spoke);
        }
    });
    for (auto& w : worker) w.join();

    double value = 0;
    u128 rest[K] = {};
    for (size_t j = 0; j < task.size(); j++) { value += part[j]; for (int k = 0; k < K; k++) rest[k] += partRest[j].r[k]; }
    // value and rest are 2^42 times the share. The known unit is 2^-27.
    printf("value %.15f * 2^-27, %ld branches, %.0f s%s\n", ldexp(value, 27 - 42), (long)ends, seconds(), skip ? ", NOT ALL PARTS" : "");
    for (int k = 0; k < K; k++) {
        u64 x = mul(mul((u64)(rest[k] % PRIMES[k]), halves[15].r[k], k), 1, k);
        printf("modulo %llu: %llu\n", (unsigned long long)PRIMES[k], (unsigned long long)x);
    }
}
