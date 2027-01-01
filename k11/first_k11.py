"""The exact value for eleven points from the output of first_k11_high and first_k11_low. WHY.md has the proofs. Only whole numbers and fractions, no decimals before the last print.
MIT License, Copyright (c) 2026 Vin Busquet, see LICENSE in the main folder

python3 first_k11.py check PATTERN LIST                     is the pattern the one the two programs count, and is the list of arrangements complete?
python3 first_k11.py primes N                               the N largest primes under 2^31
python3 first_k11.py value PATTERN LIST HIGH LOW K K2 C0 [FRACTION]
        HIGH and LOW are the outputs of the two programs, K K2 C0 the numbers given to first_k11_low. FRACTION is a file with the fraction a/b of the largest part, to compare."""
import sys, re, hashlib
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial as f, lcm
from collections import Counter
if not __debug__: sys.exit("Start Python without -O: with it the checks of this program are off.")

# ---- the pattern
PRODUCTS = ["1 2 4 8", "2 8 16 64", "1 4 16 64", "4 8 32 64", "1 4 32 64", "1 2 32 64"]   # part of degree 4 of h, as the two programs have it, by the values of the bits of z
PLACES = {("red", "p16=1", "*", "*", "*"): 0, ("blue", "p16=1", "*", "*", "*"): 1, ("red", "!0&p16=0", "*", "*", "*"): 2, ("blue", "!0&p16=0", "*", "*", "*"): 3, ("red", "=0", "!0", "=0", "=1"): 4}
def pattern(name):
    ch = [F(0)] * 5; h = None; labels = None; seen = set()
    for l in open(name):
        t = l.split("#")[0].split()
        if not t: continue
        if t[0] == "h": h = [int(x) for x in t[1]]
        elif t[0] == "labels": labels = int(t[1])
        else:
            k = (t[1], *(x.split("=", 1)[1] for x in t[2:6])); assert t[0] == "rule" and k in PLACES and k not in seen, "a rule these programs do not know: " + l
            seen.add(k); ch[PLACES[k]] = F(t[6])
    assert len(h) == 128 and h[0] == 0 and labels == 2; an = h[:]
    for i in range(7):
        for x in range(128):
            if x >> i & 1: an[x] ^= an[x ^ 1 << i]
    assert max(bin(x).count("1") for x in range(128) if an[x]) == 4, "h has not degree 4"
    assert {x for x in range(128) if an[x] and bin(x).count("1") == 4} == {sum(map(int, p.split())) for p in PRODUCTS}, "another part of degree 4"
    d = lcm(*(x.denominator for x in ch)); return ch, d

# ---- the list of arrangements: a weight and eleven values z in each line
def read(name):
    ys = []
    for l in open(name):
        w, *z = map(int, l.split()); ys.append((w, z, max(z).bit_length()))
    return ys
def span(b):
    s = [0]
    for x in b: s += [x ^ y for y in s]
    return s
def dependencies(z): # a basis of the even sets of points whose z add up to 0, and all these sets
    ba = []; s = {0}
    for m in range(1, 2048):
        if bin(m).count("1") & 1 or m in s: continue
        x = 0
        for i in range(11):
            if m >> i & 1: x ^= z[i]
        if not x: ba.append(m); s |= {m ^ y for y in s}
    return ba, s
def symmetries(col): # in how many ways the points can change places so that a linear map takes every column to the new one
    C = Counter(col); pts = sorted((x for x in C if x), key=lambda x: (sum(C[y] == C[x] for y in C), x)); basis = []; s = {0}
    for x in pts:
        if x not in s: basis.append(x); s |= {x ^ y for y in s}
    def go(k, im): # im: the linear map on the span of the first k basis columns
        if k == len(basis): return 1
        n = 0; used = set(im.values())
        for y in C:
            if y in used or C[y] != C[basis[k]]: continue
            new = {x ^ basis[k]: v ^ y for x, v in im.items()}
            if all(C[x] == C[v] for x, v in new.items()): n += go(k + 1, {**im, **new})
        return n
    n = go(0, {0: 0})
    for c in C.values(): n *= f(c)
    return n
def complete(ys):
    total = 0; marks = set(); ranks = [0] * 8
    for w, z, r in ys:
        ba, s = dependencies(z); assert z[0] == 0 and len(z) == 11 and len(ba) == 10 - r   # so the z span all of F_2^r
        emb = 1
        for i in range(r): emb *= 128 - 2**i
        col = [x | 1 << r for x in z] if r + 1 < 10 - r else [sum((m >> i & 1) << k for k, m in enumerate(ba)) for i in range(11)]
        assert w * symmetries(col) == f(11) * emb, "wrong weight"
        rows = [[Counter() for _ in range(11)] for _ in range(11)]   # how many dependencies of each size hold the points i and j
        for m in s:
            p = [i for i in range(11) if m >> i & 1]
            for i in p:
                for j in p: rows[i][j][len(p)] += 1
        t = [[tuple(sorted(c.items())) for c in row] for row in rows]
        marks.add((r, tuple(sorted((t[i][i], tuple(sorted((t[i][j], t[j][j]) for j in range(11) if j != i))) for i in range(11))))); total += w; ranks[r] += 1
    assert len(marks) == len(ys), "two lines may be the same arrangement"; assert total == 2**70, "the list is not complete"
    return ranks

# ---- ranks 0 to 4: the chances put into the whole numbers of first_k11_low
def parts(n, m):
    if n == 0: yield (); return
    for a in range(min(n, m), 0, -1):
        for r in parts(n - a, a): yield (a,) + r
@lru_cache(None)
def side(i, j, mu, q): # i points with one bit a, j with the other, all u in one set of mu values: mean of (1-q)^(pairs with different u)
    if not i: return F(1)
    o = F(0)
    for l in parts(i, i):
        if len(l) > mu: continue
        w = f(i)
        for x in l: w //= f(x)
        for x in Counter(l).values(): w //= f(x)
        for k in range(len(l)): w *= mu - k
        o += F(w, mu**i) * ((sum((1-q)**(i-x) for x in l) + (mu - len(l)) * (1-q)**i) / mu)**j
    return o
@lru_cache(None)
def inner(rows, mu, q): # the same for a group of equal z, by the sizes of the classes of equal rows
    st = {(0, 0): F(1)}
    for n in rows:
        new = {}
        for (I, J), v in st.items():
            for i in range(n + 1):
                k = (I + i, J + n - i); new[k] = new.get(k, 0) + v * comb(n, i) * side(min(i, n-i), max(i, n-i), mu, q) * (1-q)**(I*(n-i) + J*i)
        st = new
    return sum(st.values()) / 2**sum(rows)
SUMS = {(8, 5, 2): "5094f61e4c86aa205ccb2397ac9cc805f69a365cb8e9b10a02d9ff6bc680b906", (2, 2, 1): "c53bcc5c167f8e57465a50c8a59a06929683931b0643dda1a03e4f13c7f3e7e9"}   # SHA-256 of the full output for K, K2, C0. The chances are not in it
def whole(name, ys, K, K2, C0): # a missing line would make the bound too low, so refuse a file that is not whole
    data = open(name, "rb").read(); known = SUMS.get((K, K2, C0))
    if known: assert hashlib.sha256(data).hexdigest() == known, name + " is not the full output of first_k11_low for this K, K2 and C0: another SHA-256"; return
    lines = data.decode().split("\n"); assert lines.pop() == "" and [l[:4] for l in lines[:2]] == ["L 0 ", "L 1 "] and all(a < b for a, b in zip(lines[2:], lines[3:])), name + " is cut off or out of order"
    want = set()
    for y, (_, z, r) in enumerate(ys):
        if r > 4: continue
        apart = 55 - sum(comb(z.count(x), 2) for x in set(z))
        for c in range(1 << r): n = sum(bin(c & x).count("1") & 1 for x in z); want.add((y, int(c > 0), n * (11 - n), apart - n * (11 - n)))
    assert want == {tuple(map(int, l.split()[1:5])) for l in lines[2:]}, name + " has no line for some arrangement"
    print("WARNING: no SHA-256 is known for %d %d %d. A missing line would make the bound too low and is not always seen. Run first_k11_low twice and compare." % (K, K2, C0))
def low(name, ys, ch, K, K2, C0):
    whole(name, ys, K, K2, C0)
    p, s, p0, s0, q = ch; L = {}; R = [F(0)]*5; B = [F(0)]*5; top = {}
    for l in open(name):
        t = l.split()
        if t[0] == "L": L[int(t[1])] = int(t[2]) + int(t[3]); continue
        w, _, r = ys[int(t[1])]; m = 10 - r; c = int(t[2]); h, h0, k, k0 = map(int, t[3:7]); mu = 128 >> r
        x = F(w * int(t[-1]) * 2**(m*(m+1)//2 - 1), 2**70 * 127 * 4**m * (L[c] if r == 4 else 1)); e = top.setdefault(r > 2, [0, 0]); e[0] = max(e[0], k + C0 * k0); e[1] = max(e[1], k0)
        if t[0] == "R":
            x *= s**k * (1-p)**(h-k) * s0**k0 * (1-p0)**(h0-k0)
            if t[7] != "-":
                for g in t[7].strip("/").split("/"): x *= inner(tuple(map(int, g.split("."))), mu, q)
            R[r] += x
        else: B[r] += x * p**k * (1-s)**(h-k) * p0**k0 * (1-s0)**(h0-k0) * (q/2)**int(t[7]) * (1 - F(1, mu))**int(t[8])
    assert top == {False: [K2, K2 // C0 if C0 else 0], True: [K, K // C0 if C0 else 0]}, "the output of first_k11_low was not made with these K, K2 and C0"   # the dearest sets it holds
    return R, B

# ---- the bound for the sets left out in ranks 0 to 4, WHY.md, step 7
def bound(ys, ch, K, K2, C0):
    p1, s1, p0, s0, q = ch; memo = {}
    def over(n1, n0, k, turn, stay): # sum over the sets that cost more than k
        return sum(comb(n1, i) * comb(n0, j) * turn[1]**i * stay[1]**(n1-i) * turn[0]**j * stay[0]**(n0-j) for i in range(n1+1) for j in range(n0+1) if i + C0 * j > k)
    def tail(n1, n0, k, red):
        key = (n1, n0, k, red)
        if key not in memo: memo[key] = over(n1, n0, k, (s0, s1), (1-p0, 1-p1)) if red else over(n1, n0, k, (p0, p1), (1-s0, 1-s1))
        return memo[key]
    o = F(0)
    for w, z, r in ys:
        if r > 4: continue
        m = 10 - r; s = m * (m + 1) // 2; g = [z.count(x) for x in set(z)]; same = sum(comb(n, 2) for n in g); k = K if r > 2 else K2
        A = F(1)
        for n in g: A *= sum(F(f(n), f(n-2*e) * 2**e * f(e)) * (q/2)**e for e in range(n//2 + 1)) # all matchings inside the groups
        top = F(6, 4**m) * 2**(s-1) * F(w, 2**70)
        for c in range(1 << r):
            n = sum(bin(c & x).count("1") & 1 for x in z); n1 = n * (11 - n); n0 = 55 - same - n1
            o += top * F(2**(7-r) - (c == 0), 127) * (tail(n1, n0, k, True) + A * tail(n1, n0, k, False))
    return F(-(-o.numerator * 10**15 // o.denominator), 10**15)   # rounded up

# ---- ranks 5 to 7: one fraction from its remainders, the bottom is known to divide 2^187 * DEN^55
def high(name, den):
    text = open(name).read(); assert all(re.fullmatch(r"prime \d+ value \d+ rest \S+", l) for l in text.splitlines() if l.startswith("prime")), "a damaged line with a prime"
    L = [(int(a), int(b)) for a, b in re.findall(r"prime (\d+) value (\d+)", text)]; assert len({p for p, _ in L}) == len(L) and all(prime(p) for p, _ in L)
    D = 2**187 * den**55; M, x, n = 1, 0, 0
    for p, v in L:
        if M > D * 2**54: break                  # the number lies between 0 and 2^54
        v = v * D % p; x += M * ((v - x) * pow(M, -1, p) % p); M *= p; n += 1
    assert M > D * 2**54, "too few primes"; hi = F(x, D)
    assert all((hi.numerator - w * hi.denominator) % p == 0 for p, w in L[n:]), "the other primes do not fit, so a remainder is wrong"
    print("largest part: %d primes, %d needed, the other %d fit" % (len(L), n, len(L) - n)); return hi
def prime(n): return n > 1 and all(n % d for d in range(2, int(n**.5) + 1))
def up(x, n): a = -(-x.numerator * 10**n // x.denominator); return "%d.%0*d" % (a // 10**n, n, a % 10**n)
def main(a):
    if a[:1] == ["primes"] and len(a) == 2:
        o = []; n = 2**31 - 1
        while len(o) < int(a[1]): o += [n] * prime(n); n -= 2
        print(",".join(map(str, o)))
    elif a[:1] == ["check"] and len(a) == 3:
        ch, d = pattern(a[1]); print("pattern: known form, h has degree 4 and the six products"); print("chances P1 S1 P0 S0 Q DEN:", *(int(x * d) for x in ch), d)
        r = complete(read(a[2])); print("list: %d arrangements, all different, every weight right, sum 2^70, so complete" % sum(r)); print("by rank 0 to 7:", *r)
    elif a[:1] == ["value"] and len(a) in (8, 9):
        ch, d = pattern(a[1]); ys = read(a[2]); complete(ys); K, K2, C0 = map(int, a[5:8]); assert C0 > 0 or not (ch[2] or ch[3]), "with C0 = 0 the limit for what is left out is wrong"; hi = high(a[3], d)
        if len(a) == 9:
            assert F(open(a[8]).read().strip()) == hi, "not equal to the fraction in " + a[8]
            print("equal to the fraction in " + a[8])
        R, B = low(a[4], ys, ch, K, K2, C0); lo = sum(R) + sum(B); b = bound(ys, ch, K, K2, C0)
        for r in range(5): print("rank %d red %.12e blue %.12e" % (r, R[r], B[r]))
        print("ranks 5 to 7      ", up(hi, 21)); print("ranks 0 to 4      ", up(lo, 21)); print("left out, at most ", up(b, 21)); print("sum               ", up(hi + lo + b, 21)); print("fraction of ranks 5 to 7:", hi); print("fraction of ranks 0 to 4:", lo)
        print("c11 <= %s * 2^-54" % up(hi + lo + b, 12))
    else: sys.exit(__doc__)
if __name__ == "__main__": main(sys.argv[1:])
