# The value for eight points with finer chances, December 31, 2026

    c8 <= 0.612537775923 * 2^-27

The [README](../README.md) explains the question. This is a very small step: the value before it, 0.612537781578 by [King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent) and L. King, is only about 0.000001% higher. It is not peer reviewed, and nobody outside the project has checked it.

## What changed

Nothing but digits. The pattern is the table of King and L. King of December 30, 2026, which is [our pattern with one extra bit](EXTRA-BIT.md) with its twelve chances tuned again. They gave the chances with four digits. The [paper of King and L. King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent/tree/2a363fc2) estimated that the best chances would give about 0.612537775902. The same paper reports tests with 24 chances instead of twelve that end at about 0.612537774404, slightly lower. That is an approximate number, not an exact count, and we did not check it. We computed the value as an exact formula in the twelve chances, took the lowest place, rounded the chances to five digits and counted that table exactly.

So the idea and the estimate are theirs, and the finer digits and the exact count are ours.

| z | which u | King | here |
|---|---|---|---|
| 0 | 16, 32, 48 | 0.0444 | 0.04431 |
| 0 | 9, 25, 41, 57 | 0.9306 | 0.93065 |
| 0 | 7, 23, 39, 55 | 0.9632 | 0.96317 |
| 1 | 12 . u = 0 | 0.9754 | 0.97534 |
| 4 | all red places | 0.9978 | 0.99772 |
| 6 | all red places | 0.9886 | 0.98853 |
| 7 | all red places | 0.9680 | 0.96797 |
| 8 | red places with 11 . u = 0 | 0.9418 | 0.94181 |
| 9 | all red places | 0.9984 | 0.99839 |
| 10 | all red places | 0.9726 | 0.97259 |
| 11 | red places with 8 . u = 1 | 0.9932 | 0.99319 |
| 12 | red places with 1 . u = 1 | 0.9306 | 0.93056 |

The dot counts the common 1 bits, modulo 2. In the first row the place is blue in the plain pattern, in all others it is red.

## Make the table

King's table is the file `halves.tab` in the folder [extra-bit](extra-bit), under King's [license](extra-bit/LICENSE-KING). You need Python 3.9 or later.

```console
$ cd extra-bit
$ python make_finer_table.py halves.tab my-table.txt
251 random entries of 4096 became 251 of 8192
$ cmp my-table.txt ../k8-8192-c.txt
```

The last command prints nothing, because the two files are the same. On Windows, use `fc` instead of `cmp`.

## Count it

The exact value, in units of 2^-27, is 0.6125377759224... or

```
3448281124243586355123264234866374180522045015232393295697448223588990771945086649764629197283/5629499534213120000000000000000000000000000000000000000000000000000000000000000000000000000000
```

`count8.cpp` counts the finished table modulo eight primes, and `join8.py` makes the fraction from the eight rests. It took 52 minutes with 6 threads on an AMD Ryzen 5 5600X, beside other work.

```console
$ g++ -O3 -march=native -std=c++17 -pthread count8.cpp -o count8
$ ./count8 ../k8-8192-c.txt 6 > rests.txt
```

What it printed for us is in [output/count8-8192-c.txt](output/count8-8192-c.txt). From there it takes a second:

```console
$ python join8.py ../output/count8-8192-c.txt 3448281124243586355123264234866374180522045015232393295697448223588990771945086649764629197283 5629499534213120000000000000000000000000000000000000000000000000000000000000000000000000000000
3448281124243586355123264234866374180522045015232393295697448223588990771945086649764629197283/5629499534213120000000000000000000000000000000000000000000000000000000000000000000000000000000
value 0.6125377759224879
equal
```

We had the same fraction before from the formula in the twelve chances. That program is not published here, so for a reader the check is the count above.

## Limits

Nobody has shown that this value is the lowest possible. With this pattern there is almost nothing left to gain by tuning. We looked for lower published values on December 31, 2026 on the table of open problems, in its open proposals and on GitHub, and found none.
