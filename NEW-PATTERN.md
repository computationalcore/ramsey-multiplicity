# A lower value, 28 December 2026

    c8 <= 0.612580807024 * 2^-27

This pattern is newer than version 1.2 of the paper and is not in the paper yet. The table is [k8-4096-b.txt](k8-4096-b.txt). It is a preprint result, not peer reviewed, and nobody outside the project has checked it.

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

The form of f comes from [King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent), an AI system, published on 27 December 2026 with the values 0.6204308291 and, with chances, 0.6177881728. New here are the swaps p, the function h and the chances.

## The exact value

```
5262029064649466513034609002734416846935043198087199178187948064677367214473206124020032428617139472087/8589934592000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000
```

Two programs of this project give this value. One computed the fraction, the other one a decimal number that agrees with it to 12 digits. They are not included here. The program `check_k8.py` in this repository gives the same decimal number:

```bash
python check_k8.py decimal k8-4096-b.txt
```
