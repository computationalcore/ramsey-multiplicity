# A slightly lower value for eight points, December 29, 2026

    c8 <= 0.612540928503 * 2^-27

Color every connection between many points red or blue. Some groups of 8 points then have only one color. c8 is the smallest share of such groups that is possible when the number of points grows without end. A table gives one way to color, so its share is an upper bound for c8.

The table here is [k8-8192-b.txt](k8-8192-b.txt), with 8,192 parts. The step is small: the value before it, 0.612541344340 by King, is 0.00007% higher. It is not peer reviewed, and nobody outside the project has checked it.

## What changed

The table is made from [King's table](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent) of December 29, 2026, which is built on [our pattern](NEW-PATTERN.md). In King's table most connections between two parts have one color. It has 4,096 kinds of connection. For 251 of them the color is random, for example red with a chance of 0.968, or with a chance of only 0.041.

Here every part is cut into two halves, numbered 0 and 1. A random connection now depends on the halves:

| The two halves have | Chance of red, was 0.968 | Chance of red, was 0.041 |
|---|---|---|
| the same number | 1 | 0 |
| different numbers | 0.936 | 0.082 |

On average each chance stays the same. The other connections do not change.

## Why it helps

In a random connection, the color with the small chance now appears only between halves with different numbers. Take three points whose three connections are all random. Going around the triangle, the half changes zero or two times, never three times. So the rare color can never be on all three connections. With independent chances it can. A group of 8 points holds many such triangles, so fewer groups have one color. In a circle of four connections the opposite happens and takes back a part of the gain. The exact count shows that a small gain is left.

Extra bits are not a new idea. [Even-Zohar and Feinstein](https://arxiv.org/abs/2612.16697) split chances over extra bits for groups of 4 points, and explained the gain with triangles and circles of four connections, as above. Shanahan and our first paper used extra bits for older patterns.

## Make the table

You need Python 3.9 or later. King's table is the file `lower.tab` in the folder [extra-bit](extra-bit), under King's [license](extra-bit/LICENSE-KING).

```console
$ cd extra-bit
$ python make_table.py lower.tab my-table.txt
251 random entries of 4096 became 251 of 8192
$ cmp my-table.txt ../k8-8192-b.txt
```

The last command prints nothing, because the two files are the same. On Windows, use `fc` instead of `cmp`.

## Count it

The exact value, in units of 2^-27, is 0.6125409285024... or

```
34482988716909349449882160689796671541157775432965232739726787/56294995342131200000000000000000000000000000000000000000000000
```

Two programs in the folder [extra-bit](extra-bit) compute it, and they share no code. The first, `exact.cpp`, is King's program with an addition of ours. The second, `count8.cpp`, is our own. Both give this fraction. We ran both, so a check by somebody else is still worth a lot.

| Program | How it counts | Threads | Time | Memory |
|---|---|---|---|---|
| `exact.cpp` | from King's table, and adds the change by the extra bit. It gives the exact fraction | 10 | 32 minutes | not measured |
| `count.cpp` | from the finished table with 8,192 parts alone, and shares no code with `exact.cpp`. It checks the fraction modulo the prime 2^61 - 1 | 8 | 15 minutes | 10 MB |
| `count8.cpp` | like `count.cpp`, but modulo eight primes, so it gives the exact fraction | 6 | 59 minutes | not measured |

The first two ran on an AMD Ryzen AI Max+ 395 with 122 GB of memory, the third on an AMD Ryzen 5 5600X with 62 GB, beside other programs. What they printed is in the folder [output](output). They need g++ and a processor that knows 128-bit integers in C++, such as x86-64 or ARM64.

**Get the exact fraction.** The 10 is the number of threads, the 8 the number of primes:

```console
$ g++ -O3 -march=native -std=c++17 -fopenmp exact.cpp -o exact
$ ./exact lower.tab 10 8 > rests.txt
$ python fraction.py rests.txt
34482988716909349449882160689796671541157775432965232739726787/56294995342131200000000000000000000000000000000000000000000000
value 0.6125409285024359
```

`exact` prints decimals too. Those are right to about 9 digits only, because it adds billions of small numbers to a large one. The fraction is exact.

**Check the fraction with the second program:**

```console
$ g++ -O3 -march=native -std=c++17 -pthread count.cpp -o count
$ ./count ../k8-8192-b.txt 8 34482988716909349449882160689796671541157775432965232739726787 56294995342131200000000000000000000000000000000000000000000000
...
value 0.612540928502444 * 2^-27, 36911978172 branches, 872 s
modulo 2^61 - 1: 1339805482960154503
the fraction agrees
```

This is a check modulo one prime of 19 digits, and not a second fraction.

**Get the exact fraction a second time.** The 6 is the number of threads:

```console
$ g++ -O3 -march=native -std=c++17 -pthread count8.cpp -o count8
$ ./count8 ../k8-8192-b.txt 6 > rests8.txt
$ python join8.py rests8.txt 34482988716909349449882160689796671541157775432965232739726787 56294995342131200000000000000000000000000000000000000000000000
34482988716909349449882160689796671541157775432965232739726787/56294995342131200000000000000000000000000000000000000000000000
value 0.6125409285024359
equal
```

`count8` also counted our pattern of December 28, in 20 minutes. Its fraction is known from [another program](second-count/METHOD.md) that counts in a different way. The two agree modulo all eight primes, and that is enough to make them equal. The output is in [count8-4096-b.txt](output/count8-4096-b.txt).

## Limits

Nobody has shown that this value is the lowest possible. We looked for lower published values on December 29, 2026 and found none.
