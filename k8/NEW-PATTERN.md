# A lower value for eight points, December 28, 2026

    c8 <= 0.612580807024 * 2^-27

This pattern is newer than version 1.2 of the first paper. The table is [k8-4096-b.txt](k8-4096-b.txt). It is not peer reviewed, and nobody outside the project has checked it.

Since December 29, 2026, there is a [lower value](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent), 0.612541344340 * 2^-27. King, an AI system, kept this pattern, mixed the colors in three more groups at z = 0 and tuned all the chances again. On the same day we made it [slightly lower](EXTRA-BIT.md) with one extra bit.

## The pattern

There are 4,096 parts of equal size. Every part has a label (u, z), with u and z numbers from 0 to 63, read as 6 bits. For two parts take the bitwise difference (XOR) of their labels, called (u, z) again. The entry of the table is 64 z + u. Then

    f(u, z) = u . p(z) + h(z)   (mod 2)

where the dot counts the common 1 bits. The connection is red if f = 0 and blue if f = 1, also inside a part.

* p swaps the values of z in pairs: 0 and 1, 2 and 15, 3 and 14, 4 and 13, 5 and 11, 6 and 10, 7 and 8, 9 and 12. From 16 on it swaps z and z + 1 for even z.
* h is 1 for z = 0, 2, 3, 4, 5, 6, 7, 9 and for every odd z from 17 on. Otherwise it is 0.
* For nine values of z, a pair with f = 0 is red only with this chance:

| z | which pairs with f = 0 | chance of red |
|---|---|---|
| 1 | those with u . 12 = 0 | 0.9838 |
| 4 | all | 0.9926 |
| 6 | all | 0.9796 |
| 7 | all | 0.9725 |
| 8 | those with u . 11 = 0 | 0.9416 |
| 9 | all | 0.9961 |
| 10 | all | 0.9739 |
| 11 | those with u . 8 = 1 | 0.9821 |
| 12 | those with u . 1 = 1 | 0.9374 |

Without these chances, with only full red and full blue, the value is 21107420271/34359738368 = 0.6143067809...

## Where it comes from

The form of f comes from [King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent), an AI system, published on December 27, 2026 with the values 0.6204308291 and, with chances, 0.6177881728. New here are the swaps p, the function h and the chances.

## The exact value

```
5262029064649466513034609002734416846935043198087199178187948064677367214473206124020032428617139472087/8589934592000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000
```

Two programs in this repository give this fraction, digit for digit. They share no code. Both were written by AI agents of this project, so a check by somebody else is still worth a lot.

| Program | How it counts | Time | Memory |
|---|---|---|---|
| [first-count](first-count) | solves the linear conditions on u for each list of the z | 92 seconds | 96 MB |
| [second-count](second-count) | turns the sum over u into a sum of signs. It was written from the definition alone, without looking at the other program or at the value | 52 minutes | 401 MB |

`first-count` ran with 8 threads on an AMD Ryzen AI Max+ 395 with 122 GB of memory, `second-count` with 16 threads on an Intel Core i9-14900K with 188 GB, without turbo mode. What they printed is in the folder [output](output).

**Is the table the pattern described above?** This takes a second:

```console
$ python exact27.py words k8-4096-b.txt
entries that differ from the words of NEW-PATTERN.md: 0 of 4096, unit 1/10000, partly red 240
```

**Count with the first program.** It needs a C++17 compiler that knows 128-bit integers, such as g++:

```console
$ cd first-count
$ g++ -O3 -march=native -std=c++17 -pthread whole.cpp -o whole
$ python3 whole.py 8 new-pattern ../k8-4096-b.txt
...
EXACT 0.612580807023853 = 5262029064649466513034609002734416846935043198087199178187948064677367214473206124020032428617139472087/8589934592000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000
  782447072 lists, 50 s
```

**Count with the second program.** [METHOD.md](second-count/METHOD.md) says why its count is right. It needs Linux and g++:

```console
$ cd second-count
$ sh run.sh full 16
...
cases 8789125, group order 256, split k 6
primes 16 (product 496 bits, bound 457 bits), spare prime agrees
numerator 5262029064649466513034609002734416846935043198087199178187948064677367214473206124020032428617139472087
denominator 8589934592000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000
value 0.612580807023852 (15 decimals, cut off)
```

**Check the fraction with the public checker.** `exact27.py` runs `check_k8.py` with smaller primes. It starts from the table alone and compares the fraction modulo two primes that it draws at random. That is a check and not another full count: a wrong fraction would pass with a chance of about 3 in 100 billion.

```console
$ python exact27.py verify k8-4096-b.txt 5262029064649466513034609002734416846935043198087199178187948064677367214473206124020032428617139472087/8589934592000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 16
...
  modulo 93473033: agrees
  modulo 121144603: agrees
the fraction agrees modulo both primes
```

It took 2.9 hours with 16 processes on the Intel machine, about 8218 MB of memory for each process. The exact count with this checker (`exact`) would take more than a day, and we stopped it before it had a value.

**The decimal number without the exact fraction.** The program `check_k8.py` in this repository gives the same decimal number. It took 2.4 hours with 8 processes:

```bash
python check_k8.py decimal k8-4096-b.txt
```
