#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Write the pattern W_8 and the generators of its shears.

Everything here is taken from the words of the definition: f_8(u,z) = u.p_8(z) + h_8(z),
the two lists p_8 and h_8, and the red differences with a probability below 1.
The shears are linear maps that keep the table. count checks each of them on all entries.

A difference (u,z) is stored at index u + 64*z. The first coordinate of a vector
is its lowest bit.

Output (in the directory given as first argument, default: next to this file):
  table.txt   first line "n s", then the 4096 numbers W_8 * 10000
  shears.txt  eight linear maps, one per line, as the images of the 12 basis vectors
"""
import os
import sys

M_BITS = 6          # m: u and z are vectors in F_2^6
L_BITS = 4          # L of the Shears lemma
SCALE = 10000

P_LOW = [1, 0, 15, 14, 13, 11, 10, 8, 7, 12, 6, 5, 9, 4, 3, 2]
H_LOW = [1, 0, 1, 1, 1, 1, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0]


def dot(a, b):
    return bin(a & b).count("1") & 1


def p8(z):
    return P_LOW[z] if z < 16 else z ^ 1


def h8(z):
    return H_LOW[z] if z < 16 else z & 1


# z -> (extra condition on u or None, size of the row, W_8 * 10000)
ROWS = {
    1: ((12, 0), 32, 9838),
    4: (None, 32, 9926),
    6: (None, 32, 9796),
    7: (None, 32, 9725),
    8: ((11, 0), 16, 9416),
    9: (None, 32, 9961),
    10: (None, 32, 9739),
    11: ((8, 1), 16, 9821),
    12: ((1, 1), 16, 9374),
}


def build():
    size = 1 << M_BITS
    table = [0] * (size * size)
    red = blue = partly = 0
    row_count = {z: 0 for z in ROWS}
    for z in range(size):
        for u in range(size):
            if dot(u, p8(z)) ^ h8(z):
                blue += 1
                continue
            red += 1
            value = SCALE
            if z in ROWS:
                cond, _, prob = ROWS[z]
                if cond is None or dot(u, cond[0]) == cond[1]:
                    value = prob
                    partly += 1
                    row_count[z] += 1
            table[u + size * z] = value
    for z, (_, want, _) in ROWS.items():
        assert row_count[z] == want, (z, row_count[z], want)
    return table, red, partly, blue


def shear_generators():
    """S(d,y,e,x) = (d + A^T y + D e, y, e, x + A e) for the unit matrices A.

    u = y + 16 d and z = x + 16 e, so the bits of an index are
    y: 0-3, d: 4-5, x: 6-9, e: 10-11.
    """
    n = 2 * M_BITS
    y0, d0, x0, e0 = 0, L_BITS, M_BITS, M_BITS + L_BITS
    high = M_BITS - L_BITS
    maps = []
    for r in range(L_BITS):          # A sends e_c to x_r
        for c in range(high):
            images = [1 << b for b in range(n)]
            images[y0 + r] |= 1 << (d0 + c)            # A^T y
            images[e0 + c] |= 1 << (x0 + r)            # A e
            if r == 0:                                 # a = first row of A, D = diag(a)
                images[e0 + c] |= 1 << (d0 + c)
            maps.append(images)
    return maps


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    table, red, partly, blue = build()
    print("red %d, of these partly red %d, blue %d" % (red, partly, blue))
    assert (red, partly, blue) == (2080, 240, 2016)
    assert table[0] == 0, "pairs inside a part are blue"
    with open(os.path.join(out, "table.txt"), "w") as f:
        f.write("12 %d\n" % SCALE)
        f.write("".join("%d\n" % v for v in table))
    with open(os.path.join(out, "shears.txt"), "w") as f:
        for images in shear_generators():
            f.write(" ".join(map(str, images)) + "\n")


if __name__ == "__main__":
    main()
