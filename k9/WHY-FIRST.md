# Why the count with groups in row 0 is right

This page belongs to [NINE-POINTS.md](NINE-POINTS.md) and the program [check_k9_first.cpp](check_k9_first.cpp), which is [check_k9.cpp](check_k9.cpp) with one more option. It continues [WHY.md](WHY.md). Steps 1 to 8 are the ones there.

**What is new.** In the row z = 0 a place u other than 0 is red with a chance that depends only on l = u mod 16, called c(l) below. The place u = 0 keeps its plain color. For the color counted, let c(l) be the chance of this color and c' the one for u = 0 (0 or 1). A residue that is not named has c(l) = 0 or 1, the plain color. This is well defined because p(0) < 16, and the program refuses other patterns.

**Steps 1 to 6 stay.** Step 1 uses only that chances depend on the sum of two labels. The shears of step 3 and the maps of step 6 keep the row z = 0. The program checks on every label that they keep the color, the chances of the row, u mod 16 in row 0, and whether u is 0. So the lists of z's and their weights w are the same as before. A list with different z's has no pair in row 0, and step 7 counts it as before. The rest is about the lists where some z's are equal.

Take one color and fix such a list. A block is a set of points with the same z. The pairs inside a block are in row 0. All pairs between two blocks A and B are in the same row z_A + z_B, with the same direction p = p(z_A + z_B), the same h and the same two weights.

**A (equal labels).** Inside a block the weight of a pair is c(l), and c' if the two u's are equal. We want a sum over set partitions of the block, where the points of one class have equal u and *all* pairs between classes have the weight c(l), also if the u's happen to be equal. Let a_1 = 1 and define a_s by

    c'^(s(s-1)/2) = sum over the partitions of s points of (product of a_|K| over the classes K) * c(0)^(pairs between classes).

The partition with one class gives a_s, the others use smaller ones. An a_s is a correction and not a chance: it can be negative. Then for all u's

    product of the true weights in the block = sum over the partitions whose classes have equal u's of (product of a_|K|) * (product of c(l) between classes).

Proof: sort the points by their true u. Pairs with different u have the weight c(l) on both sides. The partitions allowed on the right are made of one partition for each set of equal u's, so the right side is a product over these sets, and each factor is the definition of a_s. So we take one point for each class, of size s. That s points have equal u has the chance 2^-7(s-1). A pair of classes of sizes s and t has the weight of one pair to the power st. Points of one block are alike, so only the sizes of the classes matter, times the number of partitions with these sizes.

**B (fixed pairs between blocks).** If one weight of the row z_A + z_B is 0, f is fixed for all pairs between A and B: (u_i + u_k).p = s. Let r_A be the u of the first point of A (in the block of point 0 this is point 0 itself with u = 0, so it brings no unknown), and let every other point have u_i = r_A + d_i. The equations hold for all i in A and k in B if and only if (r_A + r_B).p = s, d_i.p = 0 and d_k.p = 0. So the fixed pairs give a system for the first points alone, of rank R, and every d_i of a block is orthogonal to the span P of its fixed directions. The share of the u's that solves everything is 2^-R * product of 2^-(dim P)(m-1), with m the number of classes in the block.

**C (inside a block).** The weights c(l) depend only on the low four bits of the d's. The low parts of the d's orthogonal to P are exactly the l's orthogonal to Q, where Q holds the vectors of P with low bits only, and each comes equally often. For low vectors x_i the program needs

    G(x) = sum over all l_i orthogonal to Q of (-1)^(sum of x_i.l_i) * (product of c(l_i + l_j)^(s_i s_j)),   with l = 0 for the first point.

The mean over the d's is G(x) / 2^((4 - dim Q)(m-1)).

**D (open pairs between blocks).** As in step 7 the product over the open pairs is multiplied out, with the weights to the power st. It is a sum over sets M of open pairs, each with the sign (-1)^(sum of f over M). For given M, let x_i be the sum of the directions p of the pairs in M at the point i, and x_A the sum over a whole block. The mean over the first points is 0 unless the x_A, as one vector, are in the span of the fixed system. The mean over d_i of the sign times a function of the low bits is 0 unless x_i is in P + (low vectors). If it is, write x_i = q + y with q in P and y low. Then x_i counts as y. Another choice changes y only by a vector of Q, and vectors of Q play no role, since the l_i are orthogonal to them. So the elimination has these unknowns: 7 bits for each first point, and for every other point the at most three bits of its direction modulo P + (low vectors). It finds sets that generate all M that count. For each M it keeps the numbers of open pairs of each type in M, the sign, and the low parts x_i modulo Q. With no groups all this would be step 7 again.

**The whole formula.** Take one color, one list with T points in blocks A, and N = 7. The mean over the u's of the product of all weights is the sum, over the ways to split every block A into m_A classes of sizes s_i, of

    2^(-N (T - sum of m_A)) * (product of a_(s_i) over all classes)                                          from A
    * 2^-R * (product of 2^(-(dim P_A)(m_A - 1)) over the blocks) * (product of the weights of the fixed pairs)   from B
    * (product of G_A(x) / 2^((4 - dim Q_A)(m_A - 1)) over the blocks)                                       from C, inside the next sum
    * 2^-n * sum over M of sign(M) * (product of w_0^st - w_1^st over the pairs in M) * (product of w_0^st + w_1^st over the others)   from D

The fixed pairs are counted as pairs of points, so a pair of blocks brings |A| |B| of them. n is the number of open pairs of classes, s and t are the sizes of the two classes.

If a pair has both weights 0, or the fixed equations have no solution, the list gives 0. sign(M) is the part of (-1)^(sum of f over M) that does not depend on the u's: (-1) to the sum of h over the pairs in M, plus the right sides of the fixed equations that cancel the x_A. The rest of the sign, (-1)^(sum of x_i.l_i), is in G.

M goes only through the sets that count, and x depends on M. With two colors, times w and summed over the lists, this is 2^56 S.

**E (the first point).** A sum over all points of a block does not change if all l's get the same shift. To make another point the first one, shift by its own l. This l is orthogonal to Q, so all l's stay orthogonal to Q. The program gives the first point the sum of the other x's, and then points of the same block with the same size s can change places, also with the first one. It sorts them, so that fewer different summands are kept.

**The power of 2 is never negative.** The program puts every summand over the same bottom 2^(N(T-1) + 2 pairs), with pairs = T(T-1)/2. The formula divides by 2^used with

    used = N (T - sum of m) + R + sum of (dim P + 4 - dim Q)(m - 1) + n.

P has dim P - dim Q dimensions apart from its low vectors, and there are only N - 4 higher bits, so dim P + 4 - dim Q <= N. And R <= N (number of blocks - 1). The sum of all (m - 1) and of the number of blocks is the sum of m, so used <= N(T - 1) + n, and n <= pairs. So the program multiplies by 2^(N(T-1) + 2 pairs - used) with a power that is at least pairs. It also stops if this power were negative.

**F (the exact sum).** As in step 8, the walk only counts in whole numbers how often each combination comes: the types and numbers of the pairs, the powers of 2, the blocks with s_i, Q and x_i. The chances are put in at the end, with whole numbers modulo 2^1024. The final numerator is not negative and below 2^1024: over 2^(112 + 72) * 1000000^36 for each color it is at most 1, and this is less than 2^902, so the sum of both colors is below 2^903. So nothing is lost, also not when parts of the sum are negative. How often a combination comes is at most 2^56 lists * 21147 partitions of nine points * 2^36 sets, less than 2^107, and the program has 127 bits for it. For the lists with nine different z's, the counted numbers also carry a power of 2. They stay below 2^(56 + 72 - 7) = 2^121. The 7 is there because the pairs of point 0 with the eight others have their directions in different unknowns, and at most one of these directions is 0, so their rank is at least 7.

**What is shared with the other programs.** The walk over the lists of z's, their weights and the equations for lists with different z's come from `check_k9.cpp`. The final sum is written again. A to F are new.

## Try it

[NINE-POINTS.md](NINE-POINTS.md) says how to build the two programs. The first command takes less than a second. The chances in it are made up. The program prints the table it counts before the value. The value is 2^5 S here, for four points. A pattern colored by coin tosses has the value 1.

```console
$ ./check_k9_first count pattern-k9.txt -red 32-127 0.93 -blue 8 0.42 -first 0 0.7 -first 3 0.25 -first 10 0.123456 -points 4
...
value = 13360769904321300061417810982323 / (2^43 * 5^26) (times 2^-5)
      <= 1.019345848414 (rounded up)
```

[definition_4.cpp](definition_4.cpp) counts the same fraction from the definition. It goes through all places of four points, and it uses no lists of z's, no equations and no classes. The sum over the last two points is done with a known formula, which stands at the top of the file. This takes about 20 seconds:

```console
$ ./definition_4 pattern-k9.txt -red 32-127 0.93 -blue 8 0.42 -first 0 0.7 -first 3 0.25 -first 10 0.123456
remainder of S * 16384^3 * 10^36 for the prime 2147483647: 531067316
...
value = 13360769904321300061417810982323 / (2^43 * 5^26) (times 2^-5)
```

It covers four points and not nine. `./check_k9_first test` compares smaller patterns with the definition for up to nine points. It also runs the first command above and compares it with this fraction.
