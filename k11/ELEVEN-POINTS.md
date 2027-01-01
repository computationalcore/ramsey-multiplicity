# A lower value for eleven points, December 31, 2026

    c11 <= 0.588872492880 * 2^-54

The [README](../README.md) explains the question for groups of 8 points. Here it is for groups of 11: how few of them can have all their connections in one color? The number c11 is the lowest possible share of such groups when the number of points grows. With random colors, the share of these groups is 2^-54. This pattern has about 41% fewer.

The value is lower than every published value we found on December 31, 2026. We searched Zenodo by the words "Ramsey multiplicity" and read the December titles of arXiv's combinatorics section, not every paper, so a lower value may have escaped us. It is not peer reviewed, and nobody outside the project has checked it.

| Value | Who | When |
|---|---|---|
| 0.5960915 | [Eriksson](https://airr.science/papers/ARR-2026-6E3JK6QHK09B6VWX/) | December 26, 2026 |
| 0.5952440 | [Shanahan](https://hexagonmath.org/abs/2612.07050v1), Table 1 and Theorem 7.1 | December 23, 2026 |
| **0.5888725** | **Shanahan's pattern with chances in both directions** | December 31, 2026 |

Lower is better. The values are times 2^-54 and rounded up, because an upper bound must not be rounded down.

## The pattern

There are 131,072 parts of equal size. Every part has a label (u, z, t, a): u and z are numbers from 0 to 127, read as 7 bits, t is a number from 0 to 3, read as 2 bits, and a is 0 or 1. For two parts take the bitwise difference (XOR) of their labels, called (u, z, t, a) again. The base color is

    f = u . z + [t is not 0] + h(z)   (mod 2)

where the dot counts the common 1 bits and [t is not 0] is 1 or 0. If f = 0, the connection is red, and if f = 1, it is blue. This holds inside a part too. In some places the color is left to chance:

| Place | Base color | Chance that it changes |
|---|---|---|
| z has the bit of value 16 | red | 0.0175 |
| **z has the bit of value 16** | **blue** | **0.0190** |
| **z is not 0 and does not have this bit** | **red** | **0.0050** |
| **z is not 0 and does not have this bit** | **blue** | **0.0030** |
| z = 0, t = 0, u is not 0, a = 1 | red | 0.2300 |

The lines in bold are new. All other connections keep their base color. The chances of different connections are independent.

h(z) for z = 0 to 127, in this order:

    00000000000000010000000000000001 00000000000000010000000000000001
    00000000000000010000010100110111 00010100000110100001000100101100

## Where it comes from

**Nearly all of this pattern is Shanahan's:** the form of f with t and a, the choice of the bit in z, the chance from red to blue there and the chance at z = 0. The function h, of degree 4, comes from Eriksson. Shanahan's tables and data and Eriksson's paper are published under CC BY 4.0. We changed the chances.

**Chances in both directions are not new in themselves.** Shanahan has them for 8 and 9 points and King for 8 points, there in different places of the pattern. For 11 points Shanahan's pattern changes only red to blue.

**Ours** are the three lines in bold, so that the same places change in both directions, and the five numbers. In Shanahan's pattern only red changes to blue, with the chance 0.00256 in the first line and 0.24334 in the last. Once blue may change to red as well, the chance in the first line can be about seven times as large.

What the new chances do, as far as we counted: they break one-colored groups whose points lie in a small part of the pattern, and they add some that are spread over all of it. The first effect is the larger one. We do not know the best chances, and a lower value may exist.

## What is proved and what is counted

* **The bound is an exact number.** It is a fraction for the largest part of the count, a second fraction for most of the rest, and a proven limit of 0.000000187742146 for what is left out. All of it is rounded up once, at the end.
* **The count itself rests on programs.** Two programs that share no code agree. One gives 0.588872305177 with nothing left out, in rounded decimals. The other gives 0.588872305136 for the counted part. Each was written from its own reading of the pattern.
* **For the largest part, 0.588096824220, the agreement is exact:** the second program gives the same remainder as the fraction for three prime numbers of about 62 bits, and a fraction made wrong on purpose was refused each time.
* **The second program was tried on Shanahan's own pattern** before. It gives the published value, 0.595243915825.
* **A random test by the definition** agrees too. It draws groups of eleven points, looks at the colors of all their connections and corrects for the way the groups were drawn. After 423,100 groups for each color it gives 0.58892 with a standard error of 0.00032. Shanahan's value lies 19 errors away. This test and the second program were written from the same reading of the pattern.

## How to check it

You need a C++17 compiler such as g++ and Linux. We ran these commands in a fresh folder with g++ 15.2. The programs here are the second program and the random test.

```bash
cd k11
g++ -O3 -march=native -std=c++17 -pthread check_k11.cpp -o check_k11
g++ -O3 -march=native -ffast-math -std=c++17 -pthread random_k11.cpp -o random_k11
```

**Compare the program with the random test on groups of five**

The first start lists the function h in all its forms and keeps them in a file. This took 45 seconds.

```console
$ ./check_k11 pattern-k11.txt 16 5 2 0
...
VALUE 0.984241719688898
$ ./random_k11 pattern-k11.txt 5 1000 7 2 20
...
SUM  0.984238493 error 0.000025106   T 5 blue groups 126000, 20 s
```

**Check the largest part for groups of eleven against the exact fraction**

The fraction is in `largest-part.txt`. This took 10 seconds with two threads.

```console
$ RLO=5 ./check_k11 pattern-k11.txt 16 11 2 4611686018427387847 $(cat largest-part.txt)
...
fraction 1: EQUAL
```

**Count everything for groups of eleven**

This took about 18 minutes with three threads.

```console
$ ./check_k11 pattern-k11.txt 16 11 3 0
...
VALUE 0.588872305177397
```

Only the first 12 digits after the point count, the rest is rounding. With `pattern-k11-shanahan.txt` it gives the published value of Shanahan's pattern.

**What is not here yet:** the first program, which gives the exact fractions, and the written proof of the limit for the part it leaves out. They follow on January 1, 2027. Until then the files here let you check the value 0.588872305177, and the last step to "at most 0.588872492880" is our word.

AI agents of Vina Science, a Vinaverse project I direct, did the search and the counts and drafted this page.
