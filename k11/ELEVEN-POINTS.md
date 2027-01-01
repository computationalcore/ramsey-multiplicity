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

**Nearly all of this pattern is Shanahan's:** the form of f with t and a, the choice of the bit in z, the chance from red to blue there and the chance at z = 0. The function h, of degree 4, comes from Eriksson. The way of counting in our first program is mostly Shanahan's too: the count by rank, the sum by characters and the tied pairs of the blue part. [WHY.md](WHY.md) says what is written new. The program reads the list of the 597 arrangements from [Shanahan's repository](https://github.com/tee-20190/ramsey-multiplicity-upper-bounds). Shanahan's tables and data and Eriksson's paper are published under CC BY 4.0. We changed the chances.

**Chances in both directions are not new.** Shanahan has them for 8 and 9 points and King for 8 points, there in different places of the pattern. Changes in both directions at the same places are in Shanahan's paper too: Section 15 and Theorem 16.2 treat them in general, for very large groups. With a typical random h they do not help there. For 11 points Shanahan's pattern changes only red to blue. [Eriksson](https://airr.science/papers/ARR-2026-0CHYZ7ADFZ83Y8Y0/) looked at blue to red alone for 11 points and found that it makes the value worse.

**Ours** are the use of this rule for 11 points, so the three lines in bold, and the five numbers. In Shanahan's pattern only red changes to blue, with the chance 0.00256 in the first line and 0.24334 in the last. Once blue may change to red as well, the chance in the first line can be about seven times as large.

Corrections, January 1, 2027: an earlier version of this page called the changes in both directions at the same places ours. That was wrong, and the credit is Shanahan's. One step of the proof claimed too much, one change of coordinates was missing, and the first program had two faults in how it uses memory. They are repaired. The largest part was counted again and is the same. The bound does not change.

What the new chances do, as far as we counted: they break one-colored groups whose points lie in a small part of the pattern, and they add some that are spread over all of it. The first effect is the larger one. We do not know the best chances, and a lower value may exist.

## What is proved and what is counted

* **The bound is an exact number.** It is a fraction for the largest part of the count, a second fraction for most of the rest, and a proven limit of 0.000000187742146 for what is left out. All of it is rounded up. [WHY.md](WHY.md) has the proof.
* **The count itself rests on programs.** Two programs that share no code agree. The second, `check_k11`, gives 0.588872305177 with nothing left out, in rounded decimals. The first gives 0.588872305136 (rounded down) for the counted part. Each was written from its own reading of the pattern.
* **For the largest part, 0.588096824220,** the second program gives the same remainder as the fraction for three prime numbers of about 62 bits (4611686018427387847, 4611686018427387817 and 4611686018427387787). This is a strong test and not a proof that the fractions are equal. The same test refused a fraction made wrong on purpose each time.
* **The second program was tried on Shanahan's own pattern** before. It gives the published value, 0.595243915825.
* **A random test by the definition** agrees too. It draws groups of eleven points, looks at the colors of all their connections and corrects for the way the groups were drawn. After 423,100 groups for each color it gives 0.58892 with a standard error of 0.00032. Shanahan's value lies 19 errors away. This test and the second program were written from the same reading of the pattern. The program leaves out places whose share of the weight is under about 1 in 100,000, so its value is not perfectly unbiased. It is a test and not part of the proof. The command was `./random_k11 pattern-k11.txt 11 100 41 3 300 1`. It stops after a time, so the number of groups differs from computer to computer.

## How to check it

You need Linux, a C++17 compiler such as g++, and Python 3.9 or newer for the first program. We ran these commands in a fresh folder with g++ 15.2 and Python 3.14. There are three programs here: the first one with the exact fractions, the second one, `check_k11`, and the random test. The commands up to the count of everything are for the second program and the test.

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

### The first program, step by step to the bound

This program gives the exact fractions and the limit for what is left out. [WHY.md](WHY.md) has the proof. You also need Python 3.9 or newer, without any packages.

| File | What it does |
|---|---|
| `first_k11_high.cpp` | counts the largest part, ranks 5 to 7, modulo primes |
| `first_k11_low.cpp` | counts the sets in ranks 0 to 4, in whole numbers |
| `first_k11.py` | checks the pattern and the list, puts the fractions together, and bounds what is left out |
| `arrangements-k11.txt` | the 597 arrangements of eleven points, the file `verification/eight_to_eleven/k11/arrangements.txt` of [Shanahan's repository](https://github.com/tee-20190/ramsey-multiplicity-upper-bounds), unchanged, CC BY 4.0 |
| `run-all.sh` | all commands of this section in order |

Rank is the number of dimensions that the differences of the eleven values z span. The number 6 in the commands is the number of threads.

**Build**

This took 10 seconds.

```bash
g++ -O3 -march=native -std=c++17 -pthread first_k11_high.cpp -o first_k11_high
g++ -O3 -march=native -std=c++17 -pthread first_k11_low.cpp -o first_k11_low
```

**Check the pattern and the list**

The two programs hold the part of degree 4 of h themselves, and they read the arrangements from a list. This command compares the six products of degree 4 with the pattern file and shows that the list is complete. It has its own copy of the products. They are the same as in `start()` of `first_k11_high.cpp` and `h4()` of `first_k11_low.cpp`, which you can compare by eye. It takes about a second.

```console
$ python3 first_k11.py check pattern-k11.txt arrangements-k11.txt
pattern: known form, h has degree 4 and the six products
chances P1 S1 P0 S0 Q DEN: 35 38 10 6 460 2000
list: 597 arrangements, all different, every weight right, sum 2^70, so complete
by rank 0 to 7: 1 5 21 63 135 174 135 63
```

The second line has the chances as whole numbers over 2000, in the order the next command needs.

**Count the largest part**

This took about 17 minutes with six threads. The first lines come after a minute or more.

```console
$ ./first_k11_high arrangements-k11.txt 6 $(python3 first_k11.py primes 36) 35 38 10 6 460 2000 -1 > high.txt
$ cat high.txt
classes 597, weights add up to 2^70: yes
...
jobs 7124
prime 2147483647 value 1501146396 rest 0.000e+00
prime 2147483629 value 180824095 rest 0.000e+00
...
prime 2147482859 value 110719854 rest 0.000e+00
```

There is one line for each of the 36 primes. The word "rest" has no meaning here, because these ranks are counted in full.

**Count the smaller part, first the short way**

Here at most two connections between points with different z may change their color in a group. Changes between points with the same z are counted in full. This took 3 seconds with one thread, and the last command about 5 seconds.

```console
$ ./first_k11_low arrangements-k11.txt 6 2 2 1 > low-short.txt
$ sha256sum low-short.txt
c53bcc5c167f8e57465a50c8a59a06929683931b0643dda1a03e4f13c7f3e7e9  low-short.txt
$ python3 first_k11.py value pattern-k11.txt arrangements-k11.txt high.txt low-short.txt 2 2 1 largest-part.txt
largest part: 36 primes, 28 needed, the other 8 fit
equal to the fraction in largest-part.txt
...
ranks 5 to 7       0.588096824219758321487
ranks 0 to 4       0.000775035117336895953
left out, at most  0.000882010371283000000
sum                0.589753869708378217439
...
c11 <= 0.589753869709 * 2^-54
```

This is already lower than the published values in the table. Most of the distance to our value is the limit for what is left out.

**Count the smaller part the long way**

Now up to eight connections between points with different z may change, where one without the bit of value 16 in z costs two. In ranks 0 to 2 the limit is five. This took about 7 minutes with six threads. The file has 7 MB.

```console
$ ./first_k11_low arrangements-k11.txt 6 8 5 2 > low.txt
$ sha256sum low.txt
5094f61e4c86aa205ccb2397ac9cc805f69a365cb8e9b10a02d9ff6bc680b906  low.txt
```

**The value**

This took about 10 seconds.

```console
$ python3 first_k11.py value pattern-k11.txt arrangements-k11.txt high.txt low.txt 8 5 2 largest-part.txt
largest part: 36 primes, 28 needed, the other 8 fit
equal to the fraction in largest-part.txt
rank 0 red 4.408270738464e-14 blue 0.000000000000e+00
rank 1 red 2.397553738697e-10 blue 8.673096623791e-18
rank 2 red 1.666166082948e-07 blue 1.251635394257e-10
rank 3 red 2.444016115606e-05 blue 7.625813241333e-08
rank 4 red 7.097993055983e-04 blue 4.099821065173e-05
ranks 5 to 7       0.588096824219758321487
ranks 0 to 4       0.000775480917109781694
left out, at most  0.000000187742146000000
sum                0.588872492879014103180
...
c11 <= 0.588872492880 * 2^-54
```

The two lines with the full fractions are left out here. The program stops with a message if a prime does not fit, if the fraction is another one, or if `low.txt` is not the whole output for 8 5 2. It knows the SHA-256 of the two outputs used here. This matters, because a missing line would make the bound too low. For other numbers than 8 5 2 and 2 2 1 it sees only some of the gaps and prints a warning.

AI agents of Vina Science, a Vinaverse project I direct, did the search and the counts and drafted this page.
