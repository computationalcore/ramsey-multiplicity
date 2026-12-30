"""Turn what "exact" printed into the exact fraction.

    ./exact lower.tab 8 8 > rests.txt
    python fraction.py rests.txt

It uses all primes but the last, and the last one must agree."""
import sys
from fractions import Fraction

# "change times 128: PRIME REST" for the change by the extra bit, "PRIME REST" for the table without it
change, before = [], []
for line in open(sys.argv[1]):
    if line.startswith("change times 128:"):
        change.append(tuple(map(int, line.split()[3:])))
    elif line[:1].isdigit():
        before.append(tuple(map(int, line.split())))
assert len(change) == len(before) == 8 and all(a[0] == b[0] for a, b in zip(change, before))
rests = [(p, (128 * b + a) % p) for (p, a), (_, b) in zip(change, before)]


def join(rests):
    x, m = 0, 1
    for p, r in rests:
        x += m * ((r - x) * pow(m, -1, p) % p)
        m *= p
    return x


top = join(rests[:-1])
assert top == join(rests), "the last prime disagrees"
value = Fraction(top * 2 ** 27, 128 * 2 ** 84 * 1000 ** 28)
print(f"{value.numerator}/{value.denominator}")
print("value", float(value))
