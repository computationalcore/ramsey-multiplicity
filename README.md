# An upper bound for the Ramsey multiplicity of K8

Vin Busquet, Vinaverse. ORCID [0009-0001-9192-5687](https://orcid.org/0009-0001-9192-5687)

Permanent record: https://doi.org/10.5281/zenodo.25667266 (all versions), https://doi.org/10.5281/zenodo.25667267 (version 1.2)

Preprint, not peer reviewed: [ramsey-multiplicity-k8.pdf](ramsey-multiplicity-k8.pdf)

Let c8 be the limit, as n goes to infinity, of the minimum density of monochromatic copies of K8 over all red and blue colourings of the edges of the complete graph on n vertices. The paper shows

    c8 <= 0.630198121848 * 2^-27 < 4.69535 * 10^-9

by an explicit random colouring with 32,768 parts. The construction builds on work of Shanahan and Mitchell. The paper says which ideas are theirs, and how AI was used.

## Files

| File | Content |
|---|---|
| `ramsey-multiplicity-k8.pdf`, `ramsey-multiplicity-k8.tex` | the paper and its source |
| `k8-4096.txt` | the pattern with 4,096 parts (Section 3 of the paper), value 0.630212122957 |
| `k8-8192.txt` | the pattern with 8,192 parts (Section 4 of the paper), value 0.630204388319 |
| `k8-32768.txt` | the pattern with 32,768 parts (Section 4 of the paper), value 0.630198121848 |
| `check_k8.py` | the checking program |

A value v means the bound c8 <= v * 2^-27. The values are rounded up. The paper gives them as exact fractions.

## Check the result

You need Python 3.9 or later and NumPy.

```sh
python3 check_k8.py words k8-4096.txt     # is the file the pattern defined in the paper? seconds
python3 check_k8.py words k8-8192.txt     # the same for the pattern with 8,192 parts
python3 check_k8.py words k8-32768.txt    # the same for the pattern with 32,768 parts
python3 check_k8.py test                  # small tables against the definition, seconds
python3 check_k8.py exact k8-4096.txt     # exact value of the pattern with 4,096 parts, about 5 minutes on 8 cores (estimate)
```

The three `words` commands should report 0 entries that differ. Run them first: a table and the same table with the two colours exchanged have the same value, so the value alone does not check the file.

The exact value of the pattern with 4,096 parts (Proposition 3) should be

```
246176610529948195467772514187732375664280110956345394855032827241077448197930721/390625000000000000000000000000000000000000000000000000000000000000000000000000000
```

Compare the fraction of Proposition 4 with the exact value of the pattern with 8,192 parts modulo two random primes, about 45 minutes on 8 cores (estimate):

```sh
python3 check_k8.py verify k8-8192.txt 9082202394868370472384205061158199196020433473015702798302548733022783620908130365807399/14411518807585587200000000000000000000000000000000000000000000000000000000000000000000000
```

The exact fraction of Proposition 5 comes from one program only. We did not compute it a second time. We compared it with the value of the pattern with 32,768 parts modulo two random primes, on graphics cards. That variant of the program is described in Section 5 of the paper and not included here. With `check_k8.py` the same comparison would take about two days with 110 processes on a server (estimate):

```sh
python3 check_k8.py verify k8-32768.txt 886925008350311581151375750721574185386602501186472488005823259915859310009870379899898273241/1407374883553280000000000000000000000000000000000000000000000000000000000000000000000000000000
```

The command `exact k8-8192.txt` would take between 5 and 6 hours on 8 cores by our estimate. We ran it to its end once, on a server, in 1,439 seconds with 110 processes, and it gave the fraction printed in the paper. The two programs that first computed the values are described in Section 5 of the paper and are not included here.

## Format of the tables

The first line holds the clique size 8, the common denominator 1000, the number n of bits, and then n times the number 2. The second line holds 2^n integers from 0 to 1000, the probabilities of red in thousandths, entry 0 first. The last line is 0 and has no meaning here.

There are 2^n parts of equal size, numbered from 0. A vertex in part x and a vertex in part y are joined by a red edge with probability W[x^y]/1000 and by a blue edge otherwise, also when x = y. Here x^y is the bitwise sum modulo 2.

In the notation of the paper, the difference (u, z, t) is entry 256 t + 16 z + u, and (u, z, t, b) is entry 4096 b + 256 t + 16 z + u. In the largest table b has three bits and stands for the number b1 + 2 b2 + 4 b3. The first bit of u and of z is the lowest bit of its number. The number of t is made from its first four bits in the same way.

## Versions

**1.2**, 26 December 2026: a new pattern with 32,768 parts lowers the upper bound from 0.630204388319 to 0.630198121848. The two earlier tables are unchanged. The program now also knows the new table.

**1.1**, 26 December 2026: corrected credits and descriptions of earlier work in Sections 1, 5, 6 and 7 of the paper, and two more checks in this file. The bounds, the tables and the program are unchanged.

**1.0**, 26 December 2026: first version.

## Licence

The paper and the three tables are under [CC BY 4.0](LICENSE-CC-BY-4.0.txt). The program `check_k8.py` is under the [MIT licence](LICENSE).
