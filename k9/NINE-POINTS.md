# A lower value for nine points, December 31, 2026

    c9 <= 0.590860840223 * 2^-35

The [README](../README.md) explains the question for groups of 8 points. Here it is for groups of 9: how few of them can have all their connections in one color? The number c9 is the lowest possible share of such groups when the number of points grows. With random colors, the share of these groups is 2^-35. This pattern has about 41% fewer.

The value is lower than every published value we found on December 31, 2026. It is not peer reviewed, and nobody outside the project has checked it.

| Value | Who | When |
|---|---|---|
| 0.6030084 | [Mitchell](https://doi.org/10.5281/zenodo.25325459) | December 17, 2026 |
| 0.6016864 | [Eriksson](https://airr.science/papers/ARR-2026-4KNH2A3Y7F8DZTAE/) | December 22, 2026 |
| 0.6016826 | [Shanahan](https://doi.org/10.5281/zenodo.25575628) | December 23, 2026 |
| 0.5934729 | our first pattern, [in the version of December 28](https://github.com/computationalcore/ramsey-multiplicity/blob/4e4f2e9203e97d4dcfd822fdae917309153c9940/NINE-POINTS.md) | December 28, 2026 |
| 0.5911914 | our second pattern, [in the version of December 29](https://github.com/computationalcore/ramsey-multiplicity/blob/1935bb2ce140781e2e189b2905c7195bf299a6a2/NINE-POINTS.md) | December 29, 2026 |
| 0.5911684 | [titi208](https://github.com/titi208/ramsey-k9/tree/5ffab7a08e13d0f31a88287b5ac7a861b81b765a), our second pattern with a chance in two rows | December 30, 2026 |
| 0.5910225 | this pattern without chances | December 30, 2026 |
| 0.5909310 | this pattern with one chance, [in the version of December 30](https://github.com/computationalcore/ramsey-multiplicity/blob/6bdcf32289bc87020b79a5d4133800c114406ccf/k9/NINE-POINTS.md). It is in the [public table](https://github.com/teorth/optimizationproblems/pull/1717) since December 31 | December 30, 2026 |
| **0.5908609** | **this pattern with six chances** | December 31, 2026 |

Lower is better. The values are times 2^-35 and rounded up, because an upper bound must not be rounded down.

## The pattern

There are 16,384 parts of equal size. Every part has a label (u, z), with u and z numbers from 0 to 127, read as 7 bits. For two parts take the bitwise difference (XOR) of their labels, called (u, z) again. Then

    f(u, z) = u . p(z) + h(z)   (mod 2)

where the dot counts the common 1 bits. If f = 0, the connection is red, and if f = 1, it is blue. This holds inside a part too. In two places the color is left to chance:

* **The rows from 32 on.** If z is 32 or more and f = 0, the connection is red only with the chance 0.99966, and blue otherwise.
* **A part of row 0.** If z = 0 and u is not 0, the lowest four bits of u decide. As a number they are u mod 16:

| u mod 16 | Color by f | Chance of red |
|---|---|---|
| 2 | red | 0.89765 |
| 4 | red | 0.94093 |
| 8 | red | 0.94902 |
| 14 | red | 0.95522 |
| 0, without u = 0 | blue | 0.02612 |

Two points in the same part have u = 0 and z = 0. Their connection stays blue. The other places of row 0 keep their color too. The chances of different connections are independent.

* p swaps the values of z in pairs: 0 and 15, 1 and 3, 2 and 14, 4 and 13, 5 and 8, 6 and 7, 9 and 12, 10 and 11. From 16 on it swaps z and z + 1 for even z.
* h is 1 for z = 0, 1, 2, 4, 5, 6, 9, 10, 17, 18, 21, 23, 24, 26, 28, 31 and for every odd z from 33 on. Otherwise it is 0.

The file [pattern-k9.txt](pattern-k9.txt) has p and h in 128 rows: z, p(z) and h(z). It does not hold the chances. They are given to the program on the command line.

## Where it comes from

p and h are those of our pattern of December 30. New are the chances in row 0, and the chance for the rows from 32 on is tuned again.

* **The form of f**, with a p other than the swap of z and z + 1, comes from [King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent), an AI system, who used it for 8 points. Without chances and with the plain swap, this form was used for 9 points by Mitchell (December 17) and, in other coordinates, by Eriksson (December 22). The swaps p and the function h are ours, from a computer search.
* **Splitting row 0 by u mod 16** is King's idea too. [King's pattern of December 29](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent/tree/8d2e6dd74d8bc84049eb553e0aa1a8b8e6d995ce) for 8 points has a chance for three such groups in this row. One of them is u mod 16 = 0 without u = 0, which is blue by f, as here.
* **One chance for the red places of several other rows** is not new either. titi208 used it for 9 points, in the rows 16 and 17 of our second pattern. Eriksson and Shanahan had chances for 9 points before that.
* **Chances in a part of this row for 9 points** are not new either. Shanahan has them, in other coordinates (Construction 2.4 and Section 4.3).
* **Ours** is that the split of row 0 also helps on our pattern, which groups it needs, and the numbers.

The new chances lower the value from 0.590930905385 to 0.590860840223, by about 0.012%. The chance in the rows from 32 on changed too, from 0.99934 to 0.99966. This alone does not lower the value: without chances in row 0 it is 0.590952670718. `./check_k9 count pattern-k9.txt -red 32-127 0.99966` counted this once, and the exact value is 189104854629739441841923401672093686155464426086888791108649753312437739061593716883012809119851142609833877061673039104911298826507196215553038219743 / (2^153 * 5^148). We do not know why the pattern is better than others, and a still lower one may exist.

## Check it

**Correction, January 1, 2027.** Until today `check_k9_first.cpp` had two mistakes in how it used the computer's memory: it read a size before it was set, and it copied numbers that were never set. Both are repaired. We counted the pattern again with the repaired program and got the same fraction, digit for digit. This page also said that 77 of the 117 small test cases have chances in other rows. The right number is 69.

There are two programs here. `check_k9_first.cpp` counts the exact value. `definition_4.cpp` is a small second one that checks it for groups of four points. They need a C++17 compiler on a 64-bit computer and nothing else. They were tried with g++ 15.2 on Linux, not with other compilers. `-t` is the number of threads.

**Build them**

```bash
cd k9
g++ -O3 -march=native -std=c++17 -pthread check_k9_first.cpp -o check_k9_first
g++ -O3 -march=native -std=c++17 definition_4.cpp -o definition_4
```

**Test the program on small patterns**

It counts small patterns in two ways, by the definition and by its fast way, with and without chances. This takes about 2 minutes with one thread.

```console
$ ./check_k9_first test -t 1
4 points,  16 parts, L = 1: every tuple 27 / 2^4, fast count 27 / 2^4, equal
...
64 cases, 0 wrong. With one color changed on purpose, 64 of 64 no longer agree.
...
117 cases with groups in row 0, 0 wrong. 69 with chances in other rows too, 48 without. Step 6 was used in 9. With one chance in row 0 changed on purpose, 117 of 117 no longer agree.
...
21 cases with 8 and 9 points, 0 wrong. With one number changed on purpose, 21 of 21 no longer agree.
The command line, 4 points, 16384 parts: 13360769904321300061417810982323 / (2^43 * 5^26), the known fraction
9 of 9 changed commands give another value, 9 of 9 wrong ones are refused. The checksums are right.
...
40 cases with chances, 0 wrong. Step 6 was used in 3. With the chance of one place changed on purpose, 40 of 40 no longer agree.
test passed
```

`./check_k9_first test long -t 1` has more cases and took about 4 minutes.

**Count this pattern for groups of four points, in two ways**

The first command counts by the fast way. It prints the table of chances and then the value:

```console
$ ./check_k9_first count pattern-k9.txt -red 32-127 0.99966 -first 2 0.89765 -first 4 0.94093 -first 8 0.94902 -first 14 0.95522 -first 0 0.02612 -points 4 -t 1
...
value = 266643831393542364944064905457460590651 / (2^58 * 5^30) (times 2^-5)
      <= 0.993325678236 (rounded up)
```

The second one goes back to the definition and takes about 20 seconds:

```console
$ ./definition_4 pattern-k9.txt -red 32-127 0.99966 -first 2 0.89765 -first 4 0.94093 -first 8 0.94902 -first 14 0.95522 -first 0 0.02612
...
value = 266643831393542364944064905457460590651 / (2^58 * 5^30) (times 2^-5)
```

The two fractions are equal. This covers four points and not nine. You can change the chances and compare again.

**Count an older pattern first, whose value is known**

It is Mitchell's, the first in the table, and has no chances. Its published value is 0.603008335238.

```console
$ ./check_k9_first published -t 3
The shears keep every color for L = 1.
54304974537 lists of z, their weights add up to 2^56, 770 s
value = 1326029352481 / 2^41 (times 2^-35)
      = 0.603008335238... (cut off), published 0.603008335238: control passed
```

**Count the new pattern**

`-red 32-127 0.99966` says that the red places of the rows from 32 to 127 are red only with this chance. `-first 2 0.89765` gives the chance of red for the places of row 0 with u mod 16 = 2.

```console
$ ./check_k9_first count pattern-k9.txt -points 9 -t 3 -red 32-127 0.99966 -first 2 0.89765 -first 4 0.94093 -first 8 0.94902 -first 14 0.95522 -first 0 0.02612
Command: check_k9_first count pattern-k9.txt -points 9 -t 3 -red 32-127 0.99966 -first 2 0.89765 -first 4 0.94093 -first 8 0.94902 -first 14 0.95522 -first 0 0.02612
Pattern file pattern-k9.txt, sha256 191932c722b44dab2f7609f0bf6c4e5f24a3863cde202d70ea543cb45d9c2a98
Groups of 9 points.
Row 0: u = 0 is blue. The other places are red with these chances:
  u mod 16 =  0: 0.026120  (-first)
  u mod 16 =  1: 1.000000  (color of the pattern)
  u mod 16 =  2: 0.897650  (-first)
...
Rows 1 to 31: the colors of the pattern, no chance.
Rows 32 to 127: red places are red with chance 0.999660, blue places are red with chance 0.000000.
The shears keep every color for L = 5.
Red is counted first, then blue.
...
8568213896 lists of z for both colors, the weights add up to 2^56 for each, 2575 s
value = 812072955277290484296456... (189 digits) / (2^215 * 5^178) (times 2^-35)
      <= 0.590860840223 (rounded up)
```

This took 43 minutes with 3 threads. An earlier count on the same computer took 70 minutes. The top of the fraction is cut here. It stands in full below. Lines about the progress are left out.

[WHY-FIRST.md](WHY-FIRST.md) explains why the count with chances in row 0 is right. It continues [WHY.md](WHY.md), which belongs to the program of December 30, [check_k9.cpp](check_k9.cpp). The commands for that program are [in the version of December 30](https://github.com/computationalcore/ramsey-multiplicity/blob/6bdcf32289bc87020b79a5d4133800c114406ccf/k9/NINE-POINTS.md#check-it).

## The exact value

```
812072955277290484296456568316336480609583942493691036917158153265438781952800154353819869074156394465757709984545523716239029366249566747201907051902667528953677934866585886550426221158321
/ (2^215 * 5^178)
```

`check_k9_first.cpp` takes the walk over the lists of z's from our older public program `check_k9.cpp`. The count for points with equal z is new.

We also counted the value with another program that shares no code with this one. It works with rounded decimals and gives 0.590860840162, which is 6e-11 lower. On the pattern of December 30, whose exact value is known, it gives 0.590930905446, which is 6e-11 too high. So we think that the difference is its rounding, but we have no proof of that. The two are not fully independent, because both use the symmetries of the pattern and the sum over open pairs. The other program is not published, so this paragraph is our word and not a proof.

AI agents of Vina Science, a Vinaverse project I direct, did the search and the counts and drafted this page.
