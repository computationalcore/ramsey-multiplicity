# A lower value for nine points, December 29, 2026

    c9 <= 0.591191325706 * 2^-35

The [README](README.md) explains the question for groups of 8 points. Here it is for groups of 9: how few of them can have all their connections in one color? The number c9 is the lowest possible share of such groups when the number of points grows. With random colors, the share of these groups is 2^-35. This pattern has about 41% fewer.

The value is lower than every published value we found on December 29, 2026. It is not in a paper yet, not peer reviewed, and nobody outside the project has checked it.

| Value | Who | When |
|---|---|---|
| 0.6016864 | [Eriksson](https://airr.science/papers/ARR-2026-4KNH2A3Y7F8DZTAE/) | December 22, 2026 |
| 0.6016826 | [Shanahan](https://doi.org/10.5281/zenodo.25575628) | December 23, 2026 |
| 0.5934729 | our first pattern, [in the version of December 28](https://github.com/computationalcore/ramsey-multiplicity/blob/4e4f2e9203e97d4dcfd822fdae917309153c9940/NINE-POINTS.md) | December 28, 2026 |
| **0.5911914** | **this pattern** | December 29, 2026 |

Lower is better. The values are times 2^-35 and rounded up, because an upper bound must not be rounded down.

## The pattern

There are 16,384 parts of equal size. Every part has a label (u, z), with u and z numbers from 0 to 127, read as 7 bits. For two parts take the bitwise difference (XOR) of their labels, called (u, z) again. Then

    f(u, z) = u . p(z) + h(z)   (mod 2)

where the dot counts the common 1 bits. The connection is red if f = 0 and blue if f = 1, also inside a part.

* p swaps the values of z in pairs: 0 and 15, 1 and 8, 2 and 14, 3 and 13, 4 and 12, 5 and 9, 6 and 11, 7 and 10. From 16 on it swaps z and z + 1 for even z.
* h is 1 for z = 0 to 7, 16, 19, 20, 22, 24, 26, 28, 31 and for every odd z from 33 on. Otherwise it is 0.

The file [pattern-k9.txt](pattern-k9.txt) has the same in 128 rows: z, p(z) and h(z).

## Where it comes from

The form of f, with a p other than the swap of z and z + 1, comes from [King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent), an AI system, who used it for 8 points. The patterns of Eriksson and Shanahan start from the same form with the plain swap, and then add chances between red and blue. New here are the swaps p and the function h. This pattern uses no chances.

It differs from our first pattern in three of the swaps and in h at two places. We do not know why it is better.

## Check it

The program needs a C++17 compiler on a 64-bit computer and nothing else. It was tried with g++ 14.2 on Linux, not with other compilers.

**Build it**

```bash
g++ -O3 -march=native -std=c++17 -pthread check_k9.cpp -o check_k9
```

**Test the program on small patterns**

```console
$ ./check_k9 test
4 points,  16 parts, L = 1: every tuple 27 / 2^4, fast count 27 / 2^4, equal
...
64 cases, 0 wrong. With one color changed on purpose, 64 of 64 no longer agree.
test passed
```

**Count an older pattern first, whose value is known**

It is the one that both earlier patterns in the table start from, still without chances. Its published value is 0.603008335238.

```console
$ ./check_k9 published
The shears keep every color for L = 1.
54304974537 lists of z, their weights add up to 2^56, 241 s
value = 1326029352481 / 2^41 (times 2^-35)
      = 0.603008335238... (cut off), published 0.603008335238: control passed
```

**Count the new pattern**

```console
$ ./check_k9 count pattern-k9.txt
The shears keep every color for L = 5.
13049105476 lists of z, their weights add up to 2^56, 178 s
value = 5200173894829 / 2^43 (times 2^-35)
      <= 0.591191325706 (rounded up)
```

The times are from 8 threads. Lines about the progress are left out here. Add `-t 4` to use 4 threads. [WHY.md](WHY.md) explains why this count is right.

## The exact value

```
5200173894829 / 2^43
```

Four programs of this project give this fraction. Three solve equations over bits, one works with sums. One of them was written by an agent that did not know the expected value. They are not fully independent: all four use the symmetries explained in [WHY.md](WHY.md). Two samples taken from the finished table, which know nothing of its form, agree with it: 0.5917 and 0.5909, each with an error of about 0.0004.

AI agents of Vina Science, a Vinaverse project I direct, did the search and the counts and drafted this page.
