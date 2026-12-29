#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Compare count + combine.py with the plain sum, straight from formula (1).

usage: test.py <path of the count program> [threads]

The plain sum runs over every ordered tuple (X_1..X_T), with no symmetry at
all. Fractions must be equal. Tables with linear symmetries are run with and
without their maps, and with every split k that the program can do. A changed
entry must change the result, and the program must refuse the old maps for it.
The last test is the pattern W_8 itself for T = 3, with its shears.
"""
import itertools
import os
import random
import subprocess
import sys
import tempfile
from fractions import Fraction

import combine

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = None
THREADS = "1"
FAILURES = []
CHECKS = 0


def plain(w, n, t, s):
    size = 1 << n
    m = t * (t - 1) // 2
    pairs = [(i, j) for i in range(t) for j in range(i + 1, t)]
    other = [s - v for v in w]
    total = 0
    for xs in itertools.product(range(size), repeat=t):
        a = b = 1
        for i, j in pairs:
            d = xs[i] ^ xs[j]
            a *= w[d]
            b *= other[d]
        total += a + b
    return Fraction((1 << (m - 1)) * total, size ** t * s ** m)


def run(folder, w, n, t, s, k, maps=None, expect_refusal=False):
    table = os.path.join(folder, "t.txt")
    out = os.path.join(folder, "r.txt")
    with open(table, "w") as f:
        f.write("%d %d\n%s\n" % (n, s, " ".join(map(str, w))))
    if os.path.exists(out):
        os.remove(out)
    cmd = [TOOL, "-t", THREADS, "-k", str(k), "-o", out]
    if maps is not None:
        path = os.path.join(folder, "m.txt")
        with open(path, "w") as f:
            for images in maps:
                f.write(" ".join(map(str, images)) + "\n")
        cmd += ["-m", path]
    done = subprocess.run(cmd + [table, str(t)], capture_output=True, text=True)
    if expect_refusal:
        return done.returncode != 0 and "does not keep the table" in done.stderr
    if done.returncode != 0:
        raise SystemExit("count failed: " + done.stderr)
    value, head = combine.value(out)[:2]
    return value, head["group"][0]


def check(label, ok, detail=""):
    global CHECKS
    CHECKS += 1
    print("%s  %s %s" % ("ok  " if ok else "FAIL", label, detail), flush=True)
    if not ok:
        FAILURES.append(label)


def apply(images, x):
    y = 0
    for b, v in enumerate(images):
        if x >> b & 1:
            y ^= v
    return y


def random_map(rng, n, k):
    """(u,z) -> (A u + C z, B z) with A and B invertible: it keeps U."""
    while True:
        images = [rng.randrange(1, 1 << k) for _ in range(k)]
        images += [rng.randrange(1 << n) for _ in range(n - k)]
        if len({apply(images, x) for x in range(1 << n)}) == 1 << n \
                and any(apply(images, z << k) >> k != z for z in range(1 << (n - k))):
            return images


def invariant_table(rng, n, s, maps):
    w = [None] * (1 << n)
    for x in range(1 << n):
        if w[x] is None:
            value = rng.randrange(s + 1)
            todo = [x]
            w[x] = value
            while todo:
                y = todo.pop()
                for images in maps:
                    z = apply(images, y)
                    if w[z] is None:
                        w[z] = value
                        todo.append(z)
    return w


def splits(n, t):
    """The k values that keep this test small (flow spaces of at most 2^22)."""
    m = t * (t - 1) // 2
    return [k for k in range(n + 1) if k * (m - t + 1) <= 22]


def resume(folder, rng):
    """A run that was stopped goes on and ends with the same file."""
    n, t, k = 4, 5, 2
    table = os.path.join(folder, "s.txt")
    out = os.path.join(folder, "s.out")

    def write(w):
        with open(table, "w") as f:
            f.write("%d 10000\n%s\n" % (n, " ".join(map(str, w))))

    def start():
        return subprocess.run([TOOL, "-t", THREADS, "-k", str(k), "-o", out, table, str(t)],
                              capture_output=True, text=True)

    w = [rng.randrange(10001) for _ in range(1 << n)]
    write(w)
    assert start().returncode == 0
    with open(out, "rb") as f:
        whole = f.read()
    ends = [i + 1 for i, c in enumerate(whole) if c == 10]
    # stopped in the header, after some remainders, inside a line, before "done", not at all
    for cut in (0, 5, ends[8], ends[11], ends[11] + 7, ends[-2], ends[-2] - 3, len(whole)):
        with open(out, "wb") as f:
            f.write(whole[:cut])
        done = start()
        with open(out, "rb") as f:
            again = f.read()
        check("stopped after %d bytes of %d, then gone on" % (cut, len(whole)), done.returncode == 0 and again == whole)
    check("the finished remainders are not computed again", "going on" in done.stdout and "prime 1 of" not in done.stdout)
    w[3] = (w[3] + 1) % 10001
    write(w)
    done = start()
    check("an output file of another table is refused", done.returncode != 0 and "another run" in done.stderr)


def main():
    global TOOL, THREADS
    TOOL = os.path.abspath(sys.argv[1])
    THREADS = sys.argv[2] if len(sys.argv) > 2 else "1"
    rng = random.Random(20261229)
    with tempfile.TemporaryDirectory() as folder:
        cases = [(n, t) for n in (2, 3, 4) for t in (3, 4, 5)] + [(2, 8)]
        for n, t in cases:
            s = rng.choice([1, 7, 10000])
            w = [rng.randrange(s + 1) for _ in range(1 << n)]
            truth = plain(w, n, t, s)
            for k in splits(n, t):
                got = run(folder, w, n, t, s, k)[0]
                check("random n=%d T=%d s=%d k=%d" % (n, t, s, k), got == truth, str(truth) if got == truth else "%s != %s" % (got, truth))
        # entries at the ends of the range: the largest sums
        for n, t in [(3, 4), (2, 8)]:
            for fill in (0, 10000):
                w = [fill] * (1 << n)
                truth = plain(w, n, t, 10000)
                got = run(folder, w, n, t, 10000, 1)[0]
                check("constant %d n=%d T=%d" % (fill, n, t), got == truth, str(truth))
        # tables with linear symmetries that move z
        for n, t, k in [(3, 4, 1), (3, 5, 1), (4, 3, 2), (4, 4, 2), (4, 5, 2), (4, 4, 1), (4, 5, 1), (2, 8, 0), (2, 8, 1)]:
            if n - k < 2:
                continue
            for attempt in range(2):
                maps = [random_map(rng, n, k) for _ in range(1 + attempt)]
                s = 10000
                w = invariant_table(rng, n, s, maps)
                truth = plain(w, n, t, s)
                got, order = run(folder, w, n, t, s, k, maps)
                check("symmetric n=%d T=%d k=%d" % (n, t, k), got == truth and order > 1, "group %d, %s" % (order, truth))
                got = run(folder, w, n, t, s, k)[0]
                check("the same without maps", got == truth)
        # a changed entry must change the result
        for n, t, k in [(4, 4, 2), (4, 5, 2), (3, 5, 1)]:
            maps = [random_map(rng, n, k)]
            w = invariant_table(rng, n, 10000, maps)
            before = run(folder, w, n, t, 10000, k, maps)[0]
            moved = [x for x in range(1 << n) if apply(maps[0], x) != x]
            x = rng.choice(moved)
            w2 = list(w)
            w2[x] = w2[x] - 1 if w2[x] else 1
            after = run(folder, w2, n, t, 10000, k)[0]
            check("changed entry n=%d T=%d changes the result" % (n, t), after != before and after == plain(w2, n, t, 10000))
            check("changed entry n=%d T=%d: the old map is refused" % (n, t), run(folder, w2, n, t, 10000, k, maps, True))
        resume(folder, rng)
        # W_8 itself, T = 3, with the shears, against a direct sum over X_2, X_3
        subprocess.run([sys.executable, "-I", os.path.join(HERE, "table.py"), folder], check=True)
        with open(os.path.join(folder, "table.txt")) as f:
            n, s = map(int, f.readline().split())
            w = [int(x) for x in f]
        with open(os.path.join(folder, "shears.txt")) as f:
            shears = [[int(x) for x in line.split()] for line in f]
        other = [s - v for v in w]
        total = 0
        for x in range(1 << n):
            total += w[x] * sum(w[y] * w[x ^ y] for y in range(1 << n))
            total += other[x] * sum(other[y] * other[x ^ y] for y in range(1 << n))
        truth = Fraction(4 * total, (1 << n) ** 2 * s ** 3)
        for k in (6, 7):
            got, order = run(folder, w, n, 3, s, k, shears)
            check("W_8 T=3 k=%d with shears" % k, got == truth and (order == 256 if k == 6 else order > 1), "group %d, %s" % (order, truth))
    print("%d checks, %d failures" % (CHECKS, len(FAILURES)))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
