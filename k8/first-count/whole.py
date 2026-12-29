"""python whole.py THREADS check                           controls only (they also run before the other form)
python whole.py THREADS NAME TABLE.tab [KNOWN] [CUTS]     exact value of a table, with or without cuts
TABLE.tab: 8 q 12 .., then 4,096 whole numbers over q, point u + 64 z. P, h and the cuts are read off the table itself. KNOWN: a decimal value, the exact one must be within 1e-11 of it (- for none).
CUTS like "1:12;8:11;12:1" (z:form): these forms are read even if the table does not need them, and it is said if the table has other ones. Writes NAME.value."""
import sys, subprocess, random; from fractions import Fraction as Fr; from math import log2
p = subprocess.Popen(["./whole", sys.argv[1]], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True); par = [bin(x).count("1") & 1 for x in range(64)]
def up(x, n=15): k = -((-x.numerator * 10 ** n) // x.denominator); return "%d.%s" % (k // 10 ** n, str(k % 10 ** n).zfill(n))      # rounded up
def prime(n):
    if any(n % a == 0 for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)): return False
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):      # enough for every number under 3e24
        x = pow(a, d, n)
        if x not in (1, n - 1) and not any((x := x * x % n) == n - 1 for _ in range(s - 1)): return False
    return True
PR = []; n = 2 ** 61 - 1
while len(PR) < 12:
    if prime(n): PR.append(n)
    n -= 2
def basis(forms, have):
    """forms that are new beside the span of have, one after the other"""
    sp = {0}; o = []
    for t in have: sp |= {t ^ y for y in sp}
    for t in forms:
        if t not in sp: o.append(t); sp |= {t ^ y for y in sp}
    return o
def record(F, more):
    """F: weights of one color for every u"""
    n = len(F); A = [u for u in range(n) if F[u]]
    if not A: return [1, 0, 0, 0]
    eq = basis([t for t in range(1, n) if len({par[t & u] for u in A}) == 1], []); c = [par[t & A[0]] for t in eq]; H = [u for u in range(n) if all(par[t & u] == x for t, x in zip(eq, c))]
    V = [v for v in range(n) if all(par[t & v] == 0 for t in eq + more) and all(F[u ^ v] == F[u] for u in H)]; R = basis([t for t in range(1, n) if all(par[t & v] == 0 for v in V)], eq); W = [None] * (1 << len(R))
    for u in H:
        k = sum(par[t & u] << j for j, t in enumerate(R))
        if W[k] not in (None, F[u]): raise SystemExit("exit forms do not describe the table")
        W[k] = F[u]
    if len(R) > 4: raise SystemExit("exit a z needs more than four forms")
    return [0, len(eq)] + [x for t in zip(eq, c) for x in t] + [len(R)] + R + W
def count(T, q, more={}):
    """T: for every z the whole numbers over q for every u. Gives the exact value"""
    Q = len(T); bits = 2 + 42 + 7 * log2(Q) + 28 * log2(q); K = int(bits / 60.99) + 2; assert K <= 12; P = PR[:K]; s = [K, *P, Q, q]
    for z in range(Q):
        for F in (T[z], [q - x for x in T[z]]): s += record(F, more.get(z, []))
    print(*s, file=p.stdin, flush=True); l = p.stdout.readline().split()
    if len(l) != 2 * K + 2: raise SystemExit("exit the counting program ended")
    r = [(int(l[k]) + int(l[K + k])) * pow(q, 28, P[k]) % P[k] for k in range(K)]; N, M = 0, 1
    for k in range(K - 1): N += M * ((r[k] - N) * pow(M, -1, P[k]) % P[k]); M *= P[k]
    if N % P[-1] != r[-1]: raise SystemExit("exit the last prime does not agree with the others")      # one prime more than needed
    count.lists, count.sec = int(l[-2]), float(l[-1]); return Fr(N * 2 ** 27, 2 ** 42 * Q ** 7 * q ** 28)
def tuples(T, q):
    """all 8-tuples of the 16 points u + 4 z, the first at 0, whole numbers"""
    w = [T[x >> 2][x & 3] for x in range(16)]; tot = 0
    for c in (w, [q - x for x in w]):
        def go(pts, run, m, v):
            if len(pts) == 8: return m * v
            r = 0
            for y in range(pts[-1] if len(pts) > 1 else 0, 16):
                a = v
                for x in pts: a *= c[x ^ y]
                if a: k = run + 1 if len(pts) > 1 and y == pts[-1] else 1; r += go(pts + [y], k, m // k, a)
            return r
        tot += go([0], 1, 5040, 1)
    return Fr(tot * 2 ** 27, 16 ** 7 * q ** 28)
def table(P, h, red={}, q=1): return [[0 if par[u & P[z]] ^ h[z] else red.get(z, q) for u in range(64)] for z in range(64)]
bad = 0
def say(ok, *a):
    global bad; bad += not ok; print("  ", *a, "ok" if ok else "exit WRONG", flush=True)
print("controls, primes", len(PR), flush=True); rnd = random.Random(7)
small = [("every z cut", [[7, 7, 3, 0], [0, 5, 7, 2], [7, 0, 0, 6], [7, 7, 7, 4]], 7), ("one z cut, chances 0 and 1 beside", [[10, 0, 10, 0], [10, 10, 9, 10], [0, 10, 10, 0], [8, 0, 10, 0]], 10), ("any numbers", [[rnd.randrange(0, 14) for _ in range(4)] for _ in range(4)], 13)]
for name, T, q in small: a, b = count(T, q), tuples(T, q); say(a == b, "16 points, %s: %s, all 8-tuples %s" % (name, up(a), up(b)))
PI = [21,12,28,6,10,16,19,26,18,11,27,2,13,20,4,29,22,31,15,5,25,0,3,9,1,24,8,17,30,7,23,14]; HH = "00001111100110010000111110011001"; v = count(table([PI[z % 32] + 32 * (z // 32) for z in range(64)], [int(HH[z % 32]) for z in range(64)]), 1); say(v == Fr(5329460241, 2 ** 33), "public plain pattern: %s, %.0f s" % (v, count.sec))
best = [1, 0, 15, 14, 13, 11, 10, 8, 7, 12, 6, 5, 9, 4, 3, 2] + [z ^ 1 for z in range(16, 64)]; hb = [int(x) for x in "1011111101000000" + "01" * 24]; K1 = table(best, hb)      # the new pattern without its nine probabilities
v = count(K1, 1); say(v == Fr(21107420271, 2 ** 35), "new pattern without probabilities: %s, %.0f s" % (v, count.sec)); w = count(K1, 1, {1: [12], 8: [11], 11: [8], 12: [1]}); say(w == v, "the same with four cuts whose halves have equal numbers: the same fraction, %.0f s" % count.sec)
if bad: sys.exit(1)
if len(sys.argv) < 4: sys.exit(0)
name, tab = sys.argv[2:4]; known = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != "-" else None; more = {}
for t in filter(None, (sys.argv[5] if len(sys.argv) > 5 else "").split(";")): z, f = t.split(":"); more.setdefault(int(z), []).extend(int(x) for x in f.split(","))
w = open(tab).read().split(); q = int(w[1]); k = int(w[2]); X = [int(x) for x in w[3 + k:3 + k + 4096]]
if w[0] != "8" or k != 12 or len(X) != 4096 or not all(0 <= x <= q for x in X): sys.exit("exit the table is not of the form 8 q 12 ..")
T = [X[64 * z:64 * z + 64] for z in range(64)]; note = open(name + ".value", "a")
def tell(*a): print(*a, flush=True); print(*a, file=note, flush=True)
tell(name, "from", tab, "over", q)
for z in range(64):
    V = [v for v in range(64) if all(T[z][u ^ v] == T[z][u] for u in range(64))]; R = basis([t for t in range(1, 64) if all(par[t & v] == 0 for v in V)], []); vals = {}
    for u in range(64): vals["".join(str(par[t & u]) for t in R)] = T[z][u]
    if len(R) > 1 or set(vals.values()) - {0, q} or z in more: tell("  z %2d forms %s | %s" % (z, R, " ".join("%s:%d" % x for x in sorted(vals.items()))))
v = count(T, q, more); tell("EXACT %s = %d/%d" % (up(v), v.numerator, v.denominator)); tell("  %d lists, %.0f s" % (count.lists, count.sec))
if known: ok = abs(v - Fr(known)) < Fr(1, 10 ** 11); tell("  known %s, difference %.1e %s" % (known, float(v - Fr(known)), "ok" if ok else "exit WRONG")); ok or sys.exit(1)
