"""Replace the random connections of a table by one more bit.

    python make_table.py lower.tab k8-8192-b.txt

The entry of a pair of parts is its chance of red, in thousandths. Every part is cut into two halves, numbered 0 and 1.
Two halves with the same number get the main color for certain. Two halves with different numbers get the other color
with twice the chance. So the chance of a pair of parts stays the same on average.
The new entry is 4096 b + 64 z + u, where b is 1 if the two halves have different numbers."""
import sys

numbers = open(sys.argv[1]).read().split()
assert numbers[:3] == ["8", "1000", "12"]
old = [int(x) for x in numbers[15:15 + 4096]]
equal = [1000 if 2 * x > 1000 else 0 for x in old]
different = [2 * x - 1000 if 2 * x > 1000 else 2 * x for x in old]
assert all(a + b == 2 * x for a, b, x in zip(equal, different, old))
with open(sys.argv[2], "w", newline="\n") as f:
    f.write("8 1000 13" + " 2" * 13 + "\n" + " ".join(map(str, equal + different)) + "\n0\n")
print(sum(0 < x < 1000 for x in old), "random entries of 4096 became", sum(0 < x < 1000 for x in equal + different), "of 8192")
