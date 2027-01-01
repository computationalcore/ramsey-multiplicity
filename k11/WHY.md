# Why eleven points are at most 0.588872492880

This page belongs to [ELEVEN-POINTS.md](ELEVEN-POINTS.md) and to the first program there, which has three files: `first_k11_high.cpp`, `first_k11_low.cpp` and `first_k11.py`. It proves

    c11 <= 0.588872492880 * 2^-54

where some finite counts are done by programs. The last section names them all.

**What comes from others.** Steps 2 to 4 follow [Shanahan](https://hexagonmath.org/abs/2612.07050v1), in the section on nine, ten and eleven vertices. These parts are there:

* the parity checks, with the chance 2^(s-55), and the sum by rank
* equal rows and the mu values of u, and the matchings in the blue part
* the arrangements with the formula for w, and the sum 2^70 as the test that none is missing
* the chance of the cut functional, and the law of the part of degree 4, in rank 7 with the same 126 * 496 = 62496 cases

The sum by characters in step 5 and the tied pairs of the blue part are Shanahan's too. For eleven points, only red turns to blue there. The chances in both directions at the same places are a case of the general rules in Section 15 and Theorem 16.2 of Shanahan. Written new here are the count for them at eleven points, the red sum over partitions with the numbers J, the fraction from primes, and the limit of step 7. We did not search other papers for these four.

**Notation.** All vectors are over F_2, + is XOR, a.b is the scalar product. [X] is 1 if X is true, and 0 if not. A label is (u, z, t, a). For two points i and j write du, dz, dt, da for the differences of their labels. The base color of the pair is f = du.dz + [dt is not 0] + h(dz), 0 for red and 1 for blue, with h(0) = 0. The function h is listed in [ELEVEN-POINTS.md](ELEVEN-POINTS.md). Let e be the bit of value 16 of z. A pair with e(dz) = 1 is a *cut pair*. The chances are

| Pair | red turns to blue | blue turns to red |
|---|---|---|
| cut pair | P1 = 0.0175 | S1 = 0.0190 |
| dz is not 0, no cut pair | P0 = 0.0050 | S0 = 0.0030 |
| dz = 0, dt = 0, du is not 0, da = 1 | Q = 0.2300 | |

All other pairs keep the base color. So a pair with dz = 0 and dt not 0 is blue for certain. A pair with dz = dt = 0 is red, if it does not turn with Q. Two points with the same label are red.

## Step 1. From the pattern to all colorings

Draw eleven labels independently and uniformly from the 2^17 labels, where labels may be equal, and then the color of each of the 55 pairs by its own chance. Let S be the probability that all 55 pairs have one color.

Take any N >= 11. Give each of N points its own random label, and color each pair by the rule with its own chance. Any eleven of the N points have eleven independent labels. So the expected share of one-colored groups of eleven is exactly S, and some coloring of the pairs of N points has a share of at most S. This holds for every N, so c11 <= S.

With fair coins the share is 2 * 2^-55 = 2^-54. We count V = 2^54 S. The claim is V <= 0.588872492880.

## Step 2. Fixed z: one condition on the even sets

Fix the eleven values z_i. Let r be the *rank*, the dimension of the span Z of all differences z_i + z_j.

Let W be the space of all sets of points with an even number of points, with XOR as sum. Its dimension is 10. Let K be the sets x in W whose z add up to 0. They are the kernel of a linear map from W onto Z, so K has the dimension m = 10 - r. Put s = m(m+1)/2.

Take one bit c_ij for each pair, and for x in W let Q_c(x) be the sum of c_ij over the pairs inside x. This is a quadratic form on W, a polynomial of degree at most 2 in coordinates of W without a constant. Such forms have 10 + 45 = 55 free bits, and Q_c on the set {i, j} is c_ij. So each form belongs to exactly one choice of the 55 bits. In the same way, the forms on K have s free bits.

For x in W write u(x), z(x), t(x) for the sums of the labels over x. For two bits a_i and b_i of each point, with a(x) and b(x) their sums over x,

    sum over the pairs in x of (a_i + a_j)(b_i + b_j) = a(x) b(x),     sum over the pairs in x of (a_i + a_j) = a(x).

Both hold because x has an even number of points. In the first one, a_i b_i comes |x| - 1 times, which is odd, and the mixed terms give all a_i b_j with i not j. In the second one, a_i comes |x| - 1 times.

**(a)** *The bits du.dz give the form sum over k of u_k(x) z_k(x).* This is the first identity for each coordinate k. It is 0 on K. As the u_i run through all lists, the u_k run through all linear functions on W, independently. The z_k span the linear functions on W that are 0 on K. So we get all forms that are 0 on K: choose coordinates y_1, ..., y_10 of W so that K is y_1 = ... = y_r = 0. A form that is 0 on K has in each of its terms one of y_1, ..., y_r. There are 2^(55-s) such forms, and since the map from the u's to the forms is linear, each comes equally often, with the chance 2^(s-55).

**(b)** *The bits [dt is not 0] give [t(x) is not 0].* With the two bits t' and t'' of t, [t is not 0] = t' + t'' + t't''. Use both identities.

**(c)** *Of h only the part of degree 4 matters on K.* That a change of h of degree at most 3 does not matter was proved before by [Mitchell](https://doi.org/10.5281/zenodo.25556530) (Theorem 2(a)) and by Shanahan. Here is a direct proof. The constant of h is h(0) = 0, so only products of at least one coordinate come up. Take a product of d coordinates of z, for a set D of d coordinates. Write z_i^A for the product of the coordinates in A of z_i. Then the product over D of (z_i + z_j) is the sum over all subsets A of D, the empty one and D too, of z_i^A z_j^(D without A). Let M_A be the sum of z_i^A over the points of x. Put A and its complement B together. Each of the 2^(d-1) such pairs {A, B} gives, summed over the pairs of points in x, M_A M_B + M_D. For d >= 2 the 2^(d-1) terms M_D cancel, and for d = 1 the one M_D is the sum of one coordinate, which is 0 on K. So M_A M_B is left. It is 0 on K if A or B has at most one element, since M of the empty set is |x| = 0 and M of one coordinate is 0. For d = 1, 2 and 3 this is always so. The function h here has degree 4.

So for given z and t, a list c of wanted base colors has the chance 2^(s-55) over the u's if

    Q_c(x) = [t(x) is not 0] + H(x)   for all x in K,                 (*)

and the chance 0 if not. H is the form on K that the part of degree 4 of h gives. The map t(x) on K is a uniform one of the 4^m linear maps from K to F_2^2, because the t_i are independent and uniform.

*In the coordinates of the span.* Add z_1 to all z_i, which changes no difference, so that z_1 = 0. Then write z = L(y) with y in F_2^r and L linear and injective, and take h(L(y)) as a polynomial in the r coordinates of y. It is 0 at y = 0. The y of a set x in K also add up to 0, so the same proof holds for it, and H comes from its part of degree 4 alone. This part depends only on the part of degree 4 of h, because putting linear sums in place of coordinates never raises the degree of a product. For r <= 3 there is no product of four different coordinates, so H = 0.

## Step 3. Fixed z: the red and the blue sum

A *group* is a maximal set of points with equal z. Let h1 be the number of cut pairs and h0 the number of other pairs with dz not 0. Let mu = 2^(7-r), the number of vectors orthogonal to Z.

**Inside a group.** Let i and j be in one group with t_i = t_j. For a point k outside the group, z_i + z_k = z_j + z_k and t_i + t_k = t_j + t_k, so the base colors of ik and jk differ by (u_i + u_j).(z_i + z_k). These z_i + z_k span Z. So i and j have *equal rows*, which means equal base colors to all points outside the group, if and only if u_i + u_j is orthogonal to Z. If their rows are not equal, then u_i and u_j differ. Now fix for each point also the coset of u_i, its class modulo the vectors orthogonal to Z. Adding to each u_i its own vector orthogonal to Z changes no base color and no coset. So for given base colors and cosets the u_i are independent, each uniform among the mu values of its coset. Points of one group with equal t and equal rows have the same coset. So for points with equal t the chances of equal u depend only on the classes of equal rows, and not on which cosets were fixed.

**Red.** Let U be the set of pairs with dz not 0 and base color blue. Say that i of them are cut pairs and j are not. From here on, i and j are these two numbers in all formulas for weights. All of them must turn, and all other pairs with dz not 0 must stay. This has the chance

    red weight of U = S1^i (1-P1)^(h1-i) S0^j (1-P0)^(h0-j).

Pairs with dz = 0 must have dt = 0 and so base color red. The set of two such points is in K, so this is a part of (*). A pair in a group must not turn with Q. Let G(U) be the mean, over the u's that are left and the bits a, of (1-Q)^(number of pairs in groups with different u and different a). By the last paragraph it depends only on the sizes of the classes of equal rows.

**Blue.** Now let U be the set of pairs with dz not 0 and base color red, with i cut pairs and j others. The chance is

    blue weight of U = P1^i (1-S1)^(h1-i) P0^j (1-S0)^(h0-j).

Let A be the set of pairs in groups with dt = 0. Each of them must turn, so it needs da = 1, du not 0 and the chance Q. Among three points with equal z and equal t, two have the same a. So no two pairs of A share a point, and A is a *matching*. The conditions da = 1 have the chance 1/2 each, independently. A pair of A has du not 0 for certain if its rows are not equal, and with the chance 1 - 1/mu if they are. Let D(A, U) be the product of these chances.

Each outcome has exactly one U, and for blue one A. So with N the chance over t that (*) holds,

    V = mean over z of 2^(s-1) (R + B),
    R = sum over U of (red weight of U) N(U) G(U),
    B = sum over A and U of (Q/2)^|A| (blue weight of U) N(A, U) D(A, U).

The factor is 2^54 * 2^(s-55) = 2^(s-1). Every term is 0 or positive, and N, G and D are at most 1.

## Step 4. The mean over z

Adding z_1 to all z_i changes nothing, so take z_1 = 0. There are 2^70 lists left. Call two lists the same arrangement if one comes from the other by a new order of the points, a shift, and an invertible linear map between the spans. The file `arrangements-k11.txt` has one line for each arrangement: the number w of its lists, and one list y whose values span all of F_2^r. It is the file `verification/eight_to_eleven/k11/arrangements.txt` of [Shanahan's repository](https://github.com/tee-20190/ramsey-multiplicity-upper-bounds), byte for byte, under CC BY 4.0.

*The list is complete.* If an arrangement has g orders of its points that an invertible affine map can undo, then w = 11! / g * (2^7 - 1)(2^7 - 2) ... (2^7 - 2^(r-1)). Each list comes from exactly g pairs of an order of the points and a map L. `first_k11.py check` counts g for each line and compares w. It finds marks that differ for any two lines and that are the same for lists of one arrangement, so no arrangement comes twice. And the w add up to 2^70. So nothing is missing. There are 597 arrangements.

For a given arrangement all lists are z = L(y), in some order and with a shift, where L is a uniform injective linear map from F_2^r to F_2^7. R and B depend on L only through two things:

* *The cut functional* c = e(L(.)) on F_2^r. It has the chance (2^(7-r) - [c = 0]) / 127. Indeed L is the restriction of a uniform invertible map of F_2^7, so c is the restriction of a uniform one of the 127 linear functions that are not 0, and each c has 2^(7-r) extensions.
* *The part of degree 4* of h(L(.)), which gives H. For c not 0, first change coordinates. Take an invertible linear map T of F_2^r whose first coordinate is c(y). With y' = Ty and L' = L T^-1 we have z = L'(y'), and e(L'(y')) is the first coordinate of y'. For given c, L' is uniform among the injective maps with this property, whatever T was taken. `first_k11_high` does the same. For c = 0 take y' = y. All forms below are in the coordinates y'. The law for given c is found by counting. For r <= 3 it is 0. For r = 4 it is one bit, the sum of h over the 16 points of the image. The program lists all 651 spaces of dimension 4 on which e is 0, and the 11160 others. For r = 5 and 6 it lists all such spaces too. Which basis of a space is taken is uniform among those with the property above, and each space has the same number of them. Two such bases of one space differ by exactly one invertible map of F_2^r that keeps the first coordinate, and for c = 0 by any invertible map. So inside one space all forms that these maps carry into each other are equally likely. For r = 7 the forms are those that h gives under all invertible maps L' that take the first coordinate to e, all equally likely. There are 335978496 of them. The program reaches them as 62496 classes of 5376, and `check_k11` lists them one by one and finds the same number.

R and B are linear in N, so N is replaced by its mean over this law.

## Step 5. Ranks 5, 6 and 7, nothing left out

**The sum over all U is done by signs.** Let X be the characters of the space of forms on K, so each X gives a form the sign 1 or -1, and X(F + F') = X(F) X(F'). There are 2^s of them. N is the chance that a random form, namely [t(x) is not 0] + H, equals the wanted one. So N(c) = 2^-s * sum over X of X(Q_c) v(X), where v(X) is the mean of X over the random form.

*Red.* For a partition p of a group, let I(p) be the mean over the bits a of (1-Q)^(number of pairs in different blocks of p with different a). Define numbers J by

    I(p) = sum of J(p') over all p' that refine p, with p itself.

If p is the partition of the group by equal u, then the blocks of p' have equal u inside exactly when p' refines p. So the factor of the group is the sum over all p' of J(p') [u is equal inside each block of p']. For n points in k blocks, this has the chance mu^-(n-k) if the rows are equal inside each block, and 0 if not. So for fixed partitions, all pairs between two blocks b and b' of different groups have the same base color. The sum over U becomes a product over the pairs of blocks:

    R 2^(s-1) = 1/2 * sum over partitions of (product of J) mu^-(sum of n-k) * sum over X of v(X) * product over b, b' of [ (1-P)^n + S^n X(b, b') ]

where n = |b| |b'| here, P and S are P1 and S1 for cut pairs and P0 and S0 for the others, and X(b, b') is the sign of the form with the bit 1 exactly at the n pairs between b and b'.

*Blue.* Write each factor of D(A, U) as 1 - [equal rows]/mu and multiply out. A pair of A is then tied, with the factor -1/mu and as one block, or not tied. All other points are blocks of their own. With the sign of the form that is 1 at the pairs in groups outside A, the sum over U is again a product, with P^n + (1-S)^n X(b, b').

Points of one group can change places. So only one partition of each kind and one matching of each size are computed, times their number.

**One fraction from remainders.** The part of S with rank 5 to 7 is a sum over lists of eleven labels. Each list has the chance 2^-187 and a product of 55 chances, which are whole numbers over 2000. So this part is a whole number over 2^187 * 2000^55. Times 2^54 it lies between 0 and 2^54. So its top over the bottom 2^187 * 2000^55 is a whole number from 0 to 2^54 * 2^187 * 2000^55, a number of 845 bits. It is fixed by its remainders for primes whose product is larger. `first_k11_high` does the sum modulo the 36 largest primes under 2^31. It divides only by products of smaller numbers, so these remainders are those of the true fraction. 28 primes are enough. The other 8 must then fit, and they do. That tests the putting together and not the formula. The result is

    ranks 5 to 7 = 0.588096824219758321487 (rounded up), exactly the fraction in largest-part.txt.

## Step 6. Ranks 0 to 4, the sets that are counted

Here the sum goes over the sets U one by one. There are too many, so the program counts only the likely ones. The *cost* of U is i + 2j, for i cut pairs and j others. Counted are all U with a cost of at most 8 in ranks 3 and 4, and of at most 5 in ranks 0 to 2. For each arrangement, each c and each such U, `first_k11_low` counts the maps t with (*), in whole numbers. It adds them up by i, j and what G or D needs: the sizes of the classes of equal rows, or the number of pairs in A with and without equal rows. `first_k11.py` puts the chances in, with exact fractions. The result is

    ranks 0 to 4, counted = 0.000775480917109781694 (rounded up).

## Step 7. Ranks 0 to 4, the sets that are left out

Left out are exactly the U whose cost is higher than the limit k, which is 8 or 5. All their terms are 0 or positive, so they have to be bounded from above.

**N is at most 6 / 4^m, for every U and A.** Let F be the right form, so that (*) reads [t(x) is not 0] = F(x) on K. The set where F is 0 is then the kernel of t. Two solutions have the same kernel, so they differ by an injective linear map from the image of the first into F_2^2. An image of dimension 0, 1 or 2 has 1, 3 or 6 such maps. So at most 6 of the 4^m maps t solve (*). This holds for every H, so also for the mean over H.

**G and D are at most 1.**

**The weights.** There are at most C(h1, i) C(h0, j) sets U with given i and j, and they all have the same weight. So the weights of all U left out add up to at most

    T_red  = sum over i + 2j > k of C(h1, i) S1^i (1-P1)^(h1-i) * C(h0, j) S0^j (1-P0)^(h0-j),
    T_blue = sum over i + 2j > k of C(h1, i) P1^i (1-S1)^(h1-i) * C(h0, j) P0^j (1-S0)^(h0-j).

**The matchings.** The sum of (Q/2)^|A| over all matchings inside the groups is a product over the groups. A group of n points gives

    sum over e of n! / ((n-2e)! 2^e e!) * (Q/2)^e.

Call the product M. The choice of U does not touch A, because the pairs of A have dz = 0.

**Together.** The part of V that is left out is at most

    sum over the arrangements with r <= 4 of w / 2^70 * sum over c of (2^(7-r) - [c = 0]) / 127 * 2^(s-1) * 6 / 4^m * (T_red + M T_blue).

If c = 0, there are no cut pairs, so h1 = 0 and only j counts. In rank 0 there is no pair with dz not 0, and nothing is left out. `first_k11.py` computes this sum with exact fractions and rounds it up to 15 digits:

    left out <= 187742146 / 10^15.

If every turned pair costs 1 and the limit is 2 in all ranks, the same formula gives 882010371283 / 10^15.

## Step 8. The sum

| Part | Number |
|---|---|
| ranks 5, 6 and 7, exact | 0.588096824219758321487 |
| ranks 0 to 4, counted, exact | 0.000775480917109781694 |
| ranks 0 to 4, left out, at most | 0.000000187742146 |
| sum, rounded up | **0.588872492880** |

The first two lines are rounded up only for this table. The program adds the two fractions and the limit, which is already rounded up to 15 digits. So V lies between 0.588872305136 (rounded down) and 0.588872492880 (rounded up), and c11 <= 0.588872492880 * 2^-54. This is lower than every published value we found on December 31, 2026.

## What rests on what

* The formulas in steps 1 to 5 and 7 are proved above. These counts in them are done by programs:
  * that the list of arrangements is complete (step 4): `first_k11.py check`
  * the law of H (step 4): `first_k11_high` for ranks 5 to 7 and `first_k11_low` for rank 4
  * the two exact parts (steps 5 and 6): `first_k11_high` and `first_k11_low`, put together by `first_k11.py`
  * the number in step 7: `first_k11.py`. Another program of ours, which is not published, gets the same number without the list of arrangements.
* The primes show that the fraction is the one the program computes, not that the program is right.
* To test the programs there is `check_k11`, which shares no code with them. It leaves nothing out and gives 0.588872305177 in rounded decimals. This is 4.1e-11 more than the counted part, and far less than the bound in step 7 allows. For ranks 5 to 7 it gives the same remainder as the fraction for three primes of about 62 bits.
