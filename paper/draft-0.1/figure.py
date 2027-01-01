"""Draw the two patterns of the paper as PNG files. Needs only Python 3.9 or later.   python3 figure.py pattern-k9.txt k8-4096-b.txt OUT_FOLDER
Row z from the top, column u from the left. Dark red: always red. Light blue: always blue. Yellow: red with a probability strictly between 0 and 1.
Lighter red, only for nine vertices and z from 32 on: red with probability 0.99966. For nine vertices the yellow squares are in the top row, where
u is not 0 and u mod 16 is 0, 2, 4, 8 or 14. The file pattern-k9.txt does not hold these probabilities."""
import struct, sys, zlib
from pathlib import Path
RED, BLUE, PART, NEAR = (165, 22, 38), (190, 210, 235), (255, 205, 60), (214, 92, 84)
def png(path, rows, cell):
    line = lambda r: b"\0" + b"".join(bytes(c) * cell for c in r)
    raw = b"".join(line(r) * cell for r in rows); n = len(rows) * cell
    part = lambda k, d: struct.pack(">I", len(d)) + k + d + struct.pack(">I", zlib.crc32(k + d))
    Path(path).write_bytes(b"\x89PNG\r\n\x1a\n" + part(b"IHDR", struct.pack(">IIBBBBB", n, n, 8, 2, 0, 0, 0)) + part(b"IDAT", zlib.compress(raw, 9)) + part(b"IEND", b""))
nine, eight, out = sys.argv[1:]
ph = {int(a): (int(b), int(c)) for a, b, c in (l.split() for l in open(nine) if l.strip() and l[0] != "#")}
f9 = lambda u, z: (bin(u & ph[z][0]).count("1") + ph[z][1]) % 2
rows9 = [[PART if z == 0 and u and u % 16 in (0, 2, 4, 8, 14) else BLUE if f9(u, z) else RED if z < 32 else NEAR for u in range(128)] for z in range(128)]
w = [int(x) for x in open(eight).read().split("\n", 1)[1].split()][:4096]
rows8 = [[RED if w[64 * z + u] == 10000 else BLUE if w[64 * z + u] == 0 else PART for u in range(64)] for z in range(64)]
for rows, name, cell in ((rows8, "pattern-k8.png", 16), (rows9, "pattern-k9.png", 8)): png(f"{out}/{name}", rows, cell)
count = lambda rows, c: sum(r.count(c) for r in rows)
print("eight: red", count(rows8, RED) + count(rows8, PART), "of these partly", count(rows8, PART), "blue", count(rows8, BLUE)); print("nine: always red", count(rows9, RED), "red with 0.99966", count(rows9, NEAR), "yellow", count(rows9, PART), "always blue", count(rows9, BLUE))
