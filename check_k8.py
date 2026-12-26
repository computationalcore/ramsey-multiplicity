#!/usr/bin/env python3
"""Exact density of monochromatic K8 for a random colouring given by a table of edge probabilities. Needs Python 3.9 or later and NumPy.

  python3 check_k8.py words FILE                  does FILE hold the pattern that the paper defines in its tables?
  python3 check_k8.py verify FILE P/Q [PROCESSES] does P/Q agree with the exact value modulo two random primes of 29 or 28 bits?
  python3 check_k8.py decimal FILE [PROCESSES]    the value in floating point, without an error bound
  python3 check_k8.py exact FILE [PROCESSES]      the exact fraction
  python3 check_k8.py test                        small tables against the sum over all ordered 8-tuples of parts, term by term
FILE can also be a name: U is Shanahan's pattern U (doi 10.5281/zenodo.25575628, Definition 6.1, published value 0.63099477825...), only
with decimal. MITCHELL is the base colouring of the three patterns, without probabilities strictly between 0 and 1 (value 682832997/2^30).

Format. The first line holds 8, s, n and then n times the number 2. The second line holds N = 2^n integers W[0..N-1] between 0 and s.
There are N parts of equal size, numbered 0 to N-1. A vertex in part x and a vertex in part y are joined by a red edge with probability
W[x^y]/s and by a blue edge otherwise, independently for every pair, also when x = y. (x^y is the sum in F_2^n, that is, bitwise xor.)

What is computed. Eight vertices are placed independently and uniformly in the parts, repetitions allowed. The value is 2^27 times the
probability that all 28 edges have the same colour:
    2^27 * N^-7 * sum over x2..x8, with x1 = 0, of [ product W[xi^xj] + product (s - W[xi^xj]) ] / s^28.

Method. By translation one vertex is in part 0. Linear maps of the labels that preserve the table are found by a search in the table, and
every map that is used is checked on all N entries. With these maps, equal cases for the vertices 2 to 5 are counted once with their number.
A symmetry that the search misses costs time and never changes the value. The last three vertices are summed with matrix products.
The exact modes use integers modulo primes below 2^29, or below 2^28 for a table as large as k8-32768.txt. Every matrix product in floating
point stays below 2^53 and is exact, and the integer products of the last step stay below 2^62. A table that is too large for this is refused. "exact" takes so many primes that their
product is larger than any possible sum (13 for the patterns with 4,096 and 8,192 parts), combines them by the Chinese remainder theorem, and uses one
more prime as a check."""
import os
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import itertools, math, random, sys, time
from fractions import Fraction
from multiprocessing import Pool
import numpy as np

EDGES, FACTOR = 28, 2 ** 27
SEARCH = 5e6                                                          # cost of a search for more symmetries, per part


# ---------------------------------------------------------------- tables

def bits(x):
    return bin(x).count("1")

THREE = {"a": (1000, 1000, 0, 1000, 943, 1000, 1000, 1000), "b": (886, 1000, 1000, 886, 886, 1000, 1000, 886),
         "c": (1000, 1000, 0, 732, 717, 1000, 1000, 732), "d": (958, 846, 1000, 1000, 958, 1000, 1000, 914),
         "e": (502, 690, 64, 0, 502, 32, 64, 531)}                    # classes (a) to (e) of the paper, by the number of its three bits

def described(n):
    """the table with 2^n parts, n = 12, 13 or 15, from the tables of the paper, in thousandths"""
    table = []
    for i in range(2 ** n):
        u, z, t, c = i & 15, i >> 4 & 15, i >> 8 & 15, i >> 12       # the difference (u,z,t,b) of the paper, c is the number of b
        ones = bits(t) + bits(t) % 2                                  # |t|, the fifth bit makes it even
        f = (bits(u & z) + (ones == 2) + 1) % 2
        uw = u >> 3 & 1                                               # u.w for w = (0,0,0,1)
        common = bits(t & 15) % 2                                     # t.s for s = 11110
        pick = lambda name, one, equal, different: one if n == 12 else THREE[name][c] if n == 15 else (equal if c == 0 else different)
        if z == 0 and t == 0:
            r = 1000 if u == 0 or uw else pick("a", 872, 1000, 737)
        elif z == 0:
            if ones == 2: r = 0
            elif t != 15: r = pick("b", 943, 943, 943)
            else: r = 1000 if uw else pick("c", 776, 1000, 548)
        elif z == 8 and common == 0:
            r = pick("e", 296, 469, 127) if f else pick("d", 962, 920, 1000)
        else:
            r = 0 if f else 1000
        table.append(r)
    return table

def shanahan(p, r):
    """probabilities of red in U: p on blue differences with z.w = 1, 1 - r where z = 0 and |t| = 4"""
    table = []
    for i in range(4096):
        u, z, t = i & 15, i >> 4 & 15, i >> 8
        ones = bits(t) + bits(t) % 2
        f = (bits(u & z) + (ones == 2) + (z != 0)) % 2
        table.append(p if f and z >> 3 else 1 - r if z == 0 and ones == 4 else Fraction(1 - f))
    return table

def load(name):
    """integers and their common denominator"""
    if name in ("U", "MITCHELL"):
        w = shanahan(Fraction(12592, 979757), Fraction(11400, 222721)) if name == "U" else shanahan(Fraction(0), Fraction(0))
        s = math.lcm(*(x.denominator for x in w))
        return [int(x * s) for x in w], s
    with open(name) as h:
        try: head, body = [[int(x) for x in h.readline().split()] for _ in range(2)]
        except ValueError: head = body = []
    n = len(head) - 3
    if n < 1 or head[0] != 8 or head[1] < 1 or head[2:] != [n] + [2] * n or len(body) != 2 ** n or min(body) < 0 or max(body) > head[1]:
        raise SystemExit("not a table in the form described above")
    return body, head[1]


# ---------------------------------------------------------------- symmetries of the table

class Symmetries:
    def __init__(self, w, seed):
        self.N = len(w)
        self.kind = np.unique(np.array(w, object).astype(str), return_inverse=True)[1].reshape(-1)
        self.X = np.arange(self.N)
        self.rng = np.random.default_rng(seed)

    def find(self, fixed):
        """a random linear map g with W[g(x)] = W[x] for all x that leaves the points of fixed in place"""
        X, N, kind = self.X, self.N, self.kind
        A = np.zeros(1, np.int64)
        for x in fixed:
            if x not in A: A = np.concatenate([A, A ^ x])
        def extend(A, G):                                             # A is mapped to G so far
            if len(A) == N: return A, G
            inside = np.zeros(N, bool); inside[A] = True
            taken = np.zeros(N, bool); taken[G] = True
            e = int(order[~inside[order]][0]); c = X[~taken]
            for a, g in zip(A, G):
                c = c[kind[c ^ g] == kind[e ^ a]]
                if not len(c): return None
            for y in self.rng.permutation(c)[:60]:
                r = extend(np.concatenate([A, A ^ e]), np.concatenate([G, G ^ y]))
                if r is not None: return r
                self.dead += 1
                if self.dead > 300: return None
            return None
        for _ in range(40):
            self.dead = 0; order = self.rng.permutation(N); r = extend(A, A.copy())
            if r is not None: break
        else:
            return None
        g = np.empty(N, np.int64); g[r[0]] = r[1]
        linear = np.zeros(N, np.int64)
        for i in range(N.bit_length() - 1): linear ^= np.where(X >> i & 1, g[1 << i], 0)
        if not ((linear == g).all() and (np.sort(g) == X).all() and (kind[g] == kind).all() and all(g[x] == x for x in fixed)):
            raise SystemExit("a map failed its check")
        return g

def orbits(job):
    """orbits of the maps that fix the given points, with the way from every point back to the first of its orbit"""
    w, fixed = job
    S = Symmetries(w, [9, *fixed])
    maps = [g for g in (S.find(fixed) for _ in range(10)) if g is not None]
    inverse = [np.argsort(g).tolist() for g in maps]; maps = [g.tolist() for g in maps]
    first, via, before = [-1] * S.N, [-1] * S.N, [-1] * S.N
    size = {}
    for r in range(S.N):
        if first[r] >= 0: continue
        first[r] = r; queue = [r]
        for x in queue:
            for i, g in enumerate(maps):
                y = g[x]
                if first[y] < 0: first[y], via[y], before[y] = r, i, x; queue.append(y)
        size[r] = len(queue)
    return first, via, before, inverse, size

def sizes(job, tries=10):
    """first point and size of every orbit of the maps that fix the given points"""
    w, fixed = job
    S = Symmetries(w, [9, *fixed]); first = S.X.copy()
    maps = [g for g in (S.find(fixed) for _ in range(tries)) if g is not None]
    while True:
        old = first.copy()
        for g in maps:
            low = np.minimum(first, first[g]); first = low.copy(); np.minimum.at(first, g, low)
        if (first == old).all(): break
    return dict(zip(*(x.tolist() for x in np.unique(first, return_counts=True))))

def back(node, x, others):
    """moves x to the first point of its orbit and the others with it"""
    first, via, before, inverse, _ = node
    while via[x] >= 0:
        g = inverse[via[x]]; others = [g[y] for y in others]; x = before[x]
    return x, others


# ---------------------------------------------------------------- the sum

def mod(x, p):
    r = x - np.floor(x / p) * p                                       # exact below 2^53, the quotient can be off by one
    r[r < 0] += p
    r[r >= p] -= p
    return r

def cases(job):
    """sum over some cases (0, a, b, c, d), each times its number, for every prime (None: floating point)"""
    w, s, chunk, primes = job
    X = np.arange(len(w)); total = [0] * len(primes); known = {}
    for ip, p in enumerate(primes):
        C = np.array([float(Fraction(x, s)) for x in w]) if p is None else np.array(w, np.float64)
        for fixed, number in chunk:
            pts = (0,) + fixed
            head = 1.0 if p is None else 1
            for i, j in itertools.combinations(range(5), 2):
                head = head * C[pts[i] ^ pts[j]] if p is None else head * int(w[pts[i] ^ pts[j]]) % p
            v = C.copy()                                              # product of the five edges to a further point
            for x in fixed: v = v * C[X ^ x] if p is None else mod(v * C[X ^ x], p)
            k = np.flatnonzero(v); v = v[k]
            if not len(k): continue
            # large cases: the sixth point runs over the orbits of the maps that fix the first five
            if len(k) ** 3 * len(primes) > SEARCH * len(w) and fixed not in known: known[fixed] = sizes((w, fixed), 5)
            if fixed in known:
                rows = np.array([i for i, x in enumerate(k.tolist()) if x in known[fixed]])
                times = [known[fixed][x] for x in k[rows].tolist()]
            else:
                rows = np.arange(len(k)); times = [1] * len(k)
            M = C[k[:, None] ^ k[None, :]]; L = M[rows]
            if p is None:
                total[ip] += number * head * float((((L * v) @ M) * L @ v) @ (v[rows] * np.array(times)))
                continue
            R = mod(mod(mod(L * v, p) @ M, p) * L, p).astype(np.int64)
            a = v.astype(np.int64)
            q = ((R @ (a >> 15) % p << 15) + R @ (a & 32767)) % p
            total[ip] = (total[ip] + number * head * sum(int(x) * int(y) * m for x, y, m in zip(q, a[rows], times))) % p
    return total, len(chunk)

def is_prime(n):
    return n > 2 and n % 2 == 1 and all(n % d for d in range(3, math.isqrt(n) + 1, 2))

def colour(w, s, primes, pool, say):
    """sum over x2..x8 of the product of the 28 weights, for every prime"""
    go = pool.imap if pool else map
    t0 = time.time(); N = len(w)
    tree = {(): orbits((w, ()))}; level = [((), 1)]
    for depth in range(3):
        if depth: tree.update(zip([f for f, _ in level], go(orbits, [(w, f) for f, _ in level])))
        level = [(f + (x,), m * k) for f, m in level for x, k in tree[f][4].items() if w[x] and all(w[x ^ y] for y in f)]
    # the four points 0, a, b, c in another order are the same case
    up = {f: f for f, _ in level}
    def top(f):
        while up[f] != f: f = up[f]
        return f
    def normal(a, b, c):
        a, (b, c) = back(tree[()], a, [b, c]); b, (c,) = back(tree[(a,)], b, [c])
        return a, b, tree[(a, b)][0][c]
    for a, b, c in list(up):
        for q in ((a, b ^ a, c ^ a), (b, a, c), (a, c, b)):
            x, y = top(normal(*q)), top((a, b, c)); up[max(x, y)] = min(x, y)
    joined = {}
    for f, m in level: joined[top(f)] = joined.get(top(f), 0) + m
    joined = sorted(joined.items()); five = []
    for (f, m), size in zip(joined, go(sizes, [(w, f) for f, _ in joined])):
        five += [(f + (x,), m * k) for x, k in size.items() if w[x] and all(w[x ^ y] for y in f)]
    random.Random(1).shuffle(five)
    total = [0] * len(primes); done = 0; step = 8; shown = time.time()
    say("  %d cases of five points found, %.0f s" % (len(five), time.time() - t0))
    jobs = [(w, s, five[i:i + step], primes) for i in range(0, len(five), step)]
    for part, number in (pool.imap_unordered(cases, jobs) if pool else map(cases, jobs)):
        done += number
        total = [a + b if p is None else (a + b) % p for a, b, p in zip(total, part, primes)]
        if time.time() - shown > 60: shown = time.time(); say("  %d of %d cases, %.0f s" % (done, len(five), shown - t0))
    if done != len(five): raise SystemExit("cases are missing, no value")
    say("  all %d cases done, %.0f s" % (len(five), time.time() - t0))
    return total

def below(w, s):
    """the primes are below this power of 2, so that every matrix product stays below 2^53"""
    for bits in (29, 28):
        if len(w) * 2 ** bits * s < 2 ** 53: return 2 ** bits
    raise SystemExit("the numbers of this table are too large for the exact modes, use decimal")

def both(w, s, primes, processes, say=lambda t: print(t, flush=True)):
    if any(p is not None and (len(w) * p * s >= 2 ** 53 or len(w) * 2 ** 44 >= 2 ** 62) for p in primes):
        raise SystemExit("the numbers of this table are too large for the exact modes, use decimal")
    pool = Pool(processes) if processes > 1 else None
    out = [colour(c, s, primes, pool, say) for c in (w, [s - x for x in w])]
    if pool: pool.close(); pool.join()
    return out

def exact(w, s, processes, **more):
    N = len(w); bound = N ** 7 * s ** EDGES                           # neither colour can be larger
    primes = []; product = 1; p = below(w, s) - 1
    while product <= bound or len(primes) < 2:
        if is_prime(p): primes.append(p); product *= p
        p -= 2
    while not is_prime(p): p -= 2
    primes.append(p); value = 0
    for residues in both(w, s, primes, processes, **more):
        x, m = 0, 1
        for r, p in zip(residues[:-1], primes): x += m * ((r - x) * pow(m, -1, p) % p); m *= p
        if x % primes[-1] != residues[-1] or x > bound: raise SystemExit("the extra prime does not agree, no value")
        value += x
    return Fraction(value * FACTOR, N ** 7 * s ** EDGES)

def verify(w, s, claimed, processes):
    chosen = []
    while len(chosen) < 2:
        p = random.SystemRandom().randrange(below(w, s) // 2 + 1, below(w, s), 2)
        if is_prime(p) and p not in chosen and claimed.denominator % p and s % p: chosen.append(p)
    first, second = both(w, s, chosen, processes); good = True
    for a, b, p in zip(first, second, chosen):
        left = (a + b) * FACTOR * claimed.denominator % p
        right = claimed.numerator * pow(len(w), 7, p) * pow(s, EDGES, p) % p
        print("  modulo %d: %s" % (p, "agrees" if left == right else "DIFFERS")); good &= left == right
    return good

def test():
    """no point is moved to part 0 on the slow side. The fast side runs with and without the orbits of the sixth point"""
    global SEARCH
    rng = random.Random(3); usual = SEARCH
    for n, s, same in ((1, 3, 0), (2, 7, 0), (2, 1000, 1)):
        N = 2 ** n; w = [rng.randrange(s + 1) for _ in range(N)]
        if same: w[2] = w[1]
        total = 0
        for x in itertools.product(range(N), repeat=8):
            red = blue = 1
            for i, j in itertools.combinations(range(8), 2): red *= w[x[i] ^ x[j]]; blue *= s - w[x[i] ^ x[j]]
            total += red + blue
        want = Fraction(total * FACTOR, N ** 8 * s ** EDGES); ok = True
        for SEARCH in (usual, 0):
            got = exact(w, s, 1, say=lambda t: None); dec = both(w, s, [None], 1, say=lambda t: None)
            ok &= got == want and abs((dec[0][0] + dec[1][0]) * FACTOR / float(N) ** 7 / float(want) - 1) < 1e-12
        SEARCH = usual
        print("%d parts, probabilities in %dths: %s" % (N, s, "same as the sum over all %d ordered 8-tuples" % N ** 8 if ok else "WRONG"), flush=True)
        if not ok: raise SystemExit(1)

def main():
    a = sys.argv[1:]
    if a == ["test"]: return test()
    need = {"words": 2, "decimal": 2, "exact": 2, "verify": 3}.get(a[0] if a else "")
    if not need or len(a) not in (need, need + 1): raise SystemExit(__doc__)
    try:
        processes = int(a[need]) if len(a) > need else os.cpu_count() or 1
        claimed = Fraction(a[2]) if a[0] == "verify" else None
    except (ValueError, ZeroDivisionError): raise SystemExit("PROCESSES is an integer and P/Q a fraction without spaces")
    if processes < 1: raise SystemExit("at least one process")
    t0 = time.time(); w, s = load(a[1])
    print("%s: %d parts, probabilities in %dths" % (os.path.basename(a[1]), len(w), s), flush=True)
    if a[0] == "words":
        wrong = sum(x != y for x, y in zip(w, described(len(w).bit_length() - 1))) if len(w) in (4096, 8192, 32768) and s == 1000 else len(w)
        print("entries that differ from the tables of the paper: %d of %d" % (wrong, len(w))); return wrong > 0
    if a[0] == "decimal":
        r, b = both(w, s, [None], processes); print("value %.15f" % ((r[0] + b[0]) * FACTOR / float(len(w)) ** 7))
    elif a[0] == "verify":
        good = verify(w, s, claimed, processes); print("the fraction", "agrees modulo both primes" if good else "is WRONG")
    else:
        v = exact(w, s, processes); up = math.ceil(v * 10 ** 12)
        print("value %d/%d" % (v.numerator, v.denominator)); print("rounded up at 12 decimals: %d.%012d" % (up // 10 ** 12, up % 10 ** 12))
    print("%.0f s with %d processes" % (time.time() - t0, processes))
    return a[0] == "verify" and not good

if __name__ == "__main__":
    sys.exit(main())
