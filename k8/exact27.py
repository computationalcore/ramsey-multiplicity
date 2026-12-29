"""The exact fraction for a table with probabilities in ten-thousandths, with the public program check_k8.py and smaller primes.

  python3 exact27.py words k8-4096-b.txt                 does the file hold the pattern that NEW-PATTERN.md defines in words?
  python3 exact27.py test                                the small tables of check_k8.py
  python3 exact27.py exact k8-4096-b.txt [PROCESSES]     the exact fraction

check_k8.py refuses such a table because 4096 * 2^28 * 10000 is not below 2^53. With primes below 2^27 the same bound holds, so every matrix product stays exact.
check_k8.py also keeps long lists of numbers for its symmetries. They are kept here as packed arrays with the same numbers, because the lists need more than 40 GB for this table.
Nothing else is changed, and check_k8.py itself still tests the bound for every prime."""
import sys
from array import array

import check_k8

usual = check_k8.below

def below(w, s):
    try:
        return usual(w, s)
    except SystemExit:
        if len(w) * 2 ** 27 * s < 2 ** 53:
            return 2 ** 27
        raise

check_k8.below = below

usual_orbits = check_k8.orbits

def orbits(job):
    first, via, before, inverse, size = usual_orbits(job)
    return array("i", first), array("i", via), array("i", before), [array("i", g) for g in inverse], size

check_k8.orbits = orbits

def described():
    """the table that NEW-PATTERN.md defines, in ten-thousandths, from its words"""
    first = [1, 0, 15, 14, 13, 11, 10, 8, 7, 12, 6, 5, 9, 4, 3, 2]
    h = [1, 0, 1, 1, 1, 1, 1, 1, 0, 1] + [0] * 6
    odd = lambda x: bin(x).count("1") & 1
    special = {1: (12, 0, 9838), 4: (0, 0, 9926), 6: (0, 0, 9796), 7: (0, 0, 9725), 8: (11, 0, 9416), 9: (0, 0, 9961), 10: (0, 0, 9739), 11: (8, 1, 9821), 12: (1, 1, 9374)}
    table = []
    for i in range(4096):
        u, z = i & 63, i >> 6
        blue = odd(u & (first[z] if z < 16 else z ^ 1)) ^ (h[z] if z < 16 else z & 1)
        mask, bit, number = special.get(z, (0, 2, 0))
        table.append(0 if blue else number if odd(u & mask) == bit else 10000)
    return table

if __name__ == "__main__":
    if sys.argv[1:2] == ["words"]:
        w, s = check_k8.load(sys.argv[2])
        wrong = sum(x != y for x, y in zip(w, described()))
        print("entries that differ from the words of NEW-PATTERN.md: %d of %d, unit 1/%d, partly red %d" % (wrong, len(w), s, sum(0 < x < s for x in w)))
        sys.exit(wrong > 0 or s != 10000)
    sys.exit(check_k8.main())
