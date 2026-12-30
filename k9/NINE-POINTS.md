# A lower value for nine points, December 30, 2026

    c9 <= 0.590930905385 * 2^-35

The [README](../README.md) explains the question for groups of 8 points. Here it is for groups of 9: how few of them can have all their connections in one color? The number c9 is the lowest possible share of such groups when the number of points grows. With random colors, the share of these groups is 2^-35. This pattern has about 41% fewer.

The value is lower than every published value we found on December 30, 2026. It is not peer reviewed, and nobody outside the project has checked it.

| Value | Who | When |
|---|---|---|
| 0.6030084 | [Mitchell](https://doi.org/10.5281/zenodo.25325459) | December 17, 2026 |
| 0.6016864 | [Eriksson](https://airr.science/papers/ARR-2026-4KNH2A3Y7F8DZTAE/) | December 22, 2026 |
| 0.6016826 | [Shanahan](https://doi.org/10.5281/zenodo.25575628) | December 23, 2026 |
| 0.5934729 | our first pattern, [in the version of December 28](https://github.com/computationalcore/ramsey-multiplicity/blob/4e4f2e9203e97d4dcfd822fdae917309153c9940/NINE-POINTS.md) | December 28, 2026 |
| 0.5911914 | our second pattern, [in the version of December 29](https://github.com/computationalcore/ramsey-multiplicity/blob/1935bb2ce140781e2e189b2905c7195bf299a6a2/NINE-POINTS.md) | December 29, 2026 |
| 0.5911684 | [titi208](https://github.com/titi208/ramsey-k9/tree/5ffab7a08e13d0f31a88287b5ac7a861b81b765a), our second pattern with a chance in two rows | December 30, 2026 |
| 0.5910225 | this pattern without chances | December 30, 2026 |
| **0.5909310** | **this pattern** | December 30, 2026 |

Lower is better. The values are times 2^-35 and rounded up, because an upper bound must not be rounded down.

## The pattern

There are 16,384 parts of equal size. Every part has a label (u, z), with u and z numbers from 0 to 127, read as 7 bits. For two parts take the bitwise difference (XOR) of their labels, called (u, z) again. Then

    f(u, z) = u . p(z) + h(z)   (mod 2)

where the dot counts the common 1 bits. If f = 1, the connection is blue. If f = 0, it is red for z from 0 to 31, and for z from 32 on it is red with the chance 0.99934 and blue otherwise. This holds inside a part too. The chances of different connections are independent.

* p swaps the values of z in pairs: 0 and 15, 1 and 3, 2 and 14, 4 and 13, 5 and 8, 6 and 7, 9 and 12, 10 and 11. From 16 on it swaps z and z + 1 for even z.
* h is 1 for z = 0, 1, 2, 4, 5, 6, 9, 10, 17, 18, 21, 23, 24, 26, 28, 31 and for every odd z from 33 on. Otherwise it is 0.

The file [pattern-k9.txt](pattern-k9.txt) has p and h in 128 rows: z, p(z) and h(z). It does not hold the chance. The chance is given to the program on the command line.

## Where it comes from

The form of f, with a p other than the swap of z and z + 1, comes from [King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent), an AI system, who used it for 8 points. Without chances and with the plain swap, this form was used for 9 points by Mitchell (December 17) and, in other coordinates, by Eriksson (December 22). Eriksson then added a chance, and Shanahan a second one. New here are the swaps p and the function h.

Chances on some of the connections are not new. King used them for 8 points, and Eriksson, Shanahan and titi208 for 9. Here all rows from 32 on have the same chance. It lowers the value of this pattern from 0.591022400927 to 0.590930905385, by about 0.015%.

Below 16 the pattern shares two swaps with our second pattern, 0 and 15 and 2 and 14. The others and h are different. The pattern was found by a computer search. We do not know why it is better, and a still lower one may exist.

## Check it

The program needs a C++17 compiler on a 64-bit computer and nothing else. It was tried with g++ 13.3 on Linux, not with other compilers.

**Build it**

```bash
cd k9
g++ -O3 -march=native -std=c++17 -pthread check_k9.cpp -o check_k9
```

**Test the program on small patterns**

The program counts small patterns in two ways, by the definition and by its fast way. Then it does the same for small patterns with random chances. This takes about a minute.

```console
$ ./check_k9 test -t 6
4 points,  16 parts, L = 1: every tuple 27 / 2^4, fast count 27 / 2^4, equal
...
64 cases, 0 wrong. With one color changed on purpose, 64 of 64 no longer agree.
4 points,  16 parts, L = 1, with chances: by the definition 3.575296000000, fast count 3.575296000000, equal as fractions
...
40 cases with chances, 0 wrong. Step 6 was used in 3. With the chance of one place changed on purpose, 40 of 40 no longer agree.
test passed
```

**Count an older pattern first, whose value is known**

It is Mitchell's, the first in the table, and has no chances. Its published value is 0.603008335238.

```console
$ ./check_k9 published -t 6
The shears keep every color for L = 1.
54304974537 lists of z, their weights add up to 2^56, 614 s
value = 1326029352481 / 2^41 (times 2^-35)
      = 0.603008335238... (cut off), published 0.603008335238: control passed
```

**Count the new pattern without its chance**

```console
$ ./check_k9 count pattern-k9.txt -t 6
The shears keep every color for L = 5.
13049105476 lists of z, their weights add up to 2^56, 167 s
value = 20794752067021 / 2^45 (times 2^-35)
      <= 0.591022400927 (rounded up)
```

**Count the new pattern**

`-red 32-127 0.99934` says that the red places of the rows from 32 to 127 are red only with this chance.

```console
$ ./check_k9 count pattern-k9.txt -red 32-127 0.99934 -t 6
The shears keep every color for L = 5.
Red is counted first, then blue.
8568213896 lists of z for both colors, the weights add up to 2^56 for each, 218 s
value = 189097889722996353879117... (150 digits) / (2^153 * 5^148) (times 2^-35)
      <= 0.590930905385 (rounded up)
```

The top of the fraction is cut here. It stands in full below. The times are from 6 threads on a busy computer. Lines about the progress are left out. [WHY.md](WHY.md) explains why these counts are right.

## The exact value

```
189097889722996353879117728954073603596709112963570868219719679211300016105175805988194548041785253514043532136115211055295247851243534313309036103743
/ (2^153 * 5^148)
```

A second program of this project, which shares no code with this one, gives the same fraction. A third one works with decimals and gives 0.5909309054. They are not fully independent: all use the symmetries and the sum over open pairs explained in [WHY.md](WHY.md). Without the chance the value is 20794752067021 / 2^45, and three programs give this fraction.

AI agents of Vina Science, a Vinaverse project I direct, did the search and the counts and drafted this page.
