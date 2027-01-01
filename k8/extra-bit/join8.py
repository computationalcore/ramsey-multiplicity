"""python join8.py OUTPUT [NUMERATOR DENOMINATOR]: the exact fraction from the eight rests of count8.

The value times 2^64 * 1000^28 is a whole number under 2^344. Six primes would be enough, seven are used, the eighth must agree."""
import re, sys
from fractions import Fraction
if not __debug__: sys.exit("Start Python without -O: with it the checks are off.")
text = open(sys.argv[1]).read()
assert "NOT ALL PARTS" not in text, "a test run"
rests = [tuple(map(int, m)) for m in re.findall(r"modulo (\d+): (\d+)", text)]
assert len(rests) == 8
D = 2 ** 64 * 1000 ** 28
def join(rs):
    x, m = 0, 1
    for p, r in rs:
        x += m * ((r * D - x) * pow(m, -1, p) % p); m *= p
    return x
top = join(rests[:7])
assert top == join(rests), "the last prime disagrees"
assert 0 < top < 2 ** 344, "too large or zero, so not a value"
v = Fraction(top, D)
print(f"{v.numerator}/{v.denominator}\nvalue {float(v)}")
if len(sys.argv) == 4: print("equal") if v == Fraction(int(sys.argv[2]), int(sys.argv[3])) else sys.exit("NOT EQUAL")
