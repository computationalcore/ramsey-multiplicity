# Checking the result

## Commands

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
