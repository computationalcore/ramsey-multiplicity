#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Remainders to the fraction, in lowest terms.

usage: combine.py remainders.txt [file to checksum ...]

The input is what count wrote. J = sum over X_2..X_T (X_1 = 0) of the two
products, 0 <= J <= N^(T-1) s^M. It is rebuilt from the "prime" lines by the
Chinese remainder theorem and must agree with the "spare" line, which is not
used to build it. Then v_T = 2^(M-1) J / (N^(T-1) s^M).
"""
import hashlib
import sys
from fractions import Fraction


def read(path):
    head, primes, spare, done = {}, [], None, False
    with open(path) as f:
        for line in f:
            word = line.split()
            if not word:
                continue
            if word[0] == "prime":
                primes.append((int(word[1]), int(word[2])))
            elif word[0] == "spare":
                if spare is not None:
                    raise SystemExit("two spare lines")
                spare = (int(word[1]), int(word[2]))
            elif word[0] == "done":
                done = True
            else:
                head[word[0]] = [int(x) for x in word[1:]]
    if not done or spare is None or not primes:
        raise SystemExit("the run is not complete")
    if head["part"] != [0, 1]:
        raise SystemExit("this is only a part of the sum")
    return head, primes, spare


def is_prime(p):
    if p < 2:
        return False
    d = 2
    while d * d <= p:
        if p % d == 0:
            return False
        d += 1
    return True


def value(path):
    head, primes, spare = read(path)
    n, t, s = head["n"][0], head["T"][0], head["s"][0]
    m = t * (t - 1) // 2
    bound = (1 << (n * (t - 1))) * s ** m
    every = [p for p, _ in primes] + [spare[0]]
    if len(set(every)) != len(every) or not all(is_prime(p) for p in every):
        raise SystemExit("the moduli are not distinct primes")
    j, mod = 0, 1
    for p, r in primes:
        j += mod * ((r - j) * pow(mod, -1, p) % p)
        mod *= p
    if mod <= bound:
        raise SystemExit("the product of the primes does not exceed the bound")
    if j > bound:
        raise SystemExit("the result exceeds the bound: a remainder is wrong")
    if j % spare[0] != spare[1]:
        raise SystemExit("the spare prime does not agree")
    v = Fraction((1 << (m - 1)) * j, bound)
    return v, head, len(primes), mod.bit_length(), bound.bit_length()


def decimals(v, places=15):
    whole, rest = divmod(v.numerator, v.denominator)
    digits = rest * 10 ** places // v.denominator
    return "%d.%0*d" % (whole, places, digits)


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    v, head, count, mod_bits, bound_bits = value(sys.argv[1])
    print("n %d, T %d, s %d" % (head["n"][0], head["T"][0], head["s"][0]))
    print("cases %d, group order %d, split k %d" % (head["cases"][0], head["group"][0], head["k"][0]))
    print("primes %d (product %d bits, bound %d bits), spare prime agrees" % (count, mod_bits, bound_bits))
    print("numerator %d" % v.numerator)
    print("denominator %d" % v.denominator)
    print("value %s (15 decimals, cut off)" % decimals(v))
    for path in sys.argv[1:]:
        with open(path, "rb") as f:
            name = path.replace("\\", "/").rsplit("/", 1)[-1]
            print("sha256 %s %s" % (hashlib.sha256(f.read()).hexdigest(), name))


if __name__ == "__main__":
    main()
