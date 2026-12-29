# Exact count of v_T(w): method

Written before the real run.

## The quantity

G = F_2^n, N = |G|, w is a table of integers 0..s on G, M = T(T-1)/2.

    v_T = 2^(M-1) N^(-T) s^(-M) sum_{X in G^T} [ prod_{i<j} w(X_i+X_j) + prod_{i<j} (s - w(X_i+X_j)) ]

For W_8: n = 12, T = 8, M = 28, s = 10,000 and w = 10,000 W_8.

## Why each step is right

1. **One label is 0.** Adding X_1 to every label changes no sum of two labels, so the sum is N times the sum J over X_1 = 0. Then v_T = 2^(M-1) J / (N^(T-1) s^M).
2. **Split.** Write X = (u, z), u the lowest k bits (k = 6 here), U = F_2^k, Z = G/U. For a fixed list z = (z_1..z_T), each pair e = {i,j} sees the function d -> w(d, z_i+z_j) on U.
3. **Sum over the u.** By Fourier inversion, w(d,z) = 2^(-k) sum_a hat_z(a) (-1)^(a.d). Multiply over the pairs and sum over u in U^T. The sum over u_i is zero unless the XOR of the a_e over the pairs at vertex i is zero. So

       sum_{u in U^T} prod_e w(u_i+u_j, z_e) = 2^(kT - kM) sum_{flows a} prod_e hat_{z_e}(a_e)

   where a flow is one a_e in U per pair with XOR zero at every vertex. With u_1 = 0 the left side is divided by 2^k. The second color is the same with the transform of s - w, which is s 2^k [a=0] - hat_z(a).
4. **Small flow spaces.** hat_z is zero outside the span V_z of its support. So a_e lies in V_{z_e}. The flows are the kernel of the F_2-linear map from the sum of the V_{z_e} to U^T (Gaussian elimination), and they are run through in Gray code order. For W_8, V_z has dimension 1 for 61 values of z and 2 for 3 values.
5. **Symmetries of the z-list.** The sum over u depends on the list z only up to
   - a common translation (used to set z_1 = 0),
   - the order of z_2..z_T (renaming vertices),
   - a linear map S of G with w(Sx) = w(x) for all x and S(U) = U: substituting X_i -> S X_i maps the labels over z one to one onto the labels over sigma(z), where sigma is the map S induces on Z.
   The program takes the maps from a file, checks each on all N entries (bijective, keeps w, keeps U) and builds the group H they generate on Z. A map that fails stops the run. For W_8 these are the eight maps in shears.txt, which are written by table.py, and H has order 256.
6. **Cases.** The cases are the sorted lists (z_2..z_T) that are smallest in their H-orbit, built one entry at a time: a prefix of a smallest sorted list is itself smallest. The weight of a case is (number of orderings) x (orbit size). The program adds the weights and stops unless the total is |Z|^(T-1). Times |U|^(T-1) this is N^(T-1).
7. **Integers.** Everything is done modulo primes below 2^31. The only division is by a power of 2, which is invertible modulo an odd prime.

## The bound and the primes

For 0 <= w <= s the two products of one tuple add to at most s^M. So 0 <= J <= N^(T-1) s^M. For W_8 this is 2^84 10^112, below 2^457 (the program uses the looser 2^(84 + 28*14) = 2^476). It takes the 16 largest primes below 2^31, whose product is above 2^480, and one more as a spare. combine.py rebuilds J from the 16, checks J against the exact bound, and checks J modulo the spare.

## Expected work (W_8, T = 8)

- Cases: 8,789,125 (Burnside's count of the H-orbits of 7-element multisets of 64), standing for 64^7 = 2^42 ordered lists.
- Flows: the first estimate here was about 10^8 per prime, from a mean of 10 per case on 40,000 random lists. It was 60 times too small: a random sample misses the few lists with very large flow spaces. Counted on all cases before the full run (`--dry`): 6,327,270,978 flows per prime (about 6.3 x 10^9). About 80 % of them are in 293 cases of flow dimension 20 to 30 (lists with many coincidences).
- Multiplications: at most 56 per flow, so at most 3.5 x 10^11 per prime and 6 x 10^12 for 17 primes.
- Time: from a measured tenth of the cases, about 17 s per prime and tenth on 8 threads, so roughly 50 minutes for the whole sum. A tenth of the cases need not hold a tenth of the flows, so this is rough.
- Memory: 16 bytes per case, about 420 MB measured.

## Stopping and going on

Each remainder is written to the output file, and flushed to disk, as soon as its prime is done. The file begins with a fingerprint of the table, T, k and the maps. A new start with the same input keeps the finished remainders and computes the others. A line cut by a stop is dropped, and a file of another input is refused. test.py cuts an output file at several places and checks that the run ends with the same bytes.

## The design not taken

Enumerate five labels up to symmetry and sum the last two by a Walsh-Hadamard transform of the common-neighbor vector. That leaves about 2^60 / (720 * 256), some 6 x 10^12 cases of about 5 x 10^4 operations each, 3 x 10^17. Too large by six orders of magnitude.

## Checks

test.py compares with the plain sum over every ordered tuple: random tables (n = 2, 3, 4, T = 3, 4, 5 and n = 2, T = 8) with every split k that stays small, constant tables at both ends of the range, tables with random linear symmetries with and without their maps, a changed entry (result changes, old map refused), a run stopped and started again, and W_8 itself at T = 3 with its shears. The run checks itself by the spare prime, the weight total and the bound.

## Reproduce

    python3 table.py
    g++ -O3 -std=c++17 -pthread -o count count.cpp
    python3 test.py ./count 8
    ./count -t 8 -k 6 -m shears.txt -o remainders.txt table.txt 8
    python3 combine.py remainders.txt table.py table.txt shears.txt count.cpp combine.py test.py run.sh > result.txt
