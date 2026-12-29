# Why the nine-point count is right

This page belongs to [NINE-POINTS.md](NINE-POINTS.md) and the program [check_k9.cpp](check_k9.cpp).

All vectors are over F_2, + is XOR, and a.b is the scalar product.

**Definition.** There are 2^14 parts of equal size with labels (u, z), u and z in F_2^7. Two points whose labels have the sum (u, z) get the color f(u, z) = u . p(z) + h(z), 0 red, 1 blue, also inside a part. Let S be the probability that 9 independent uniform labels have all 36 pairs in one color. As the parts grow, the share of one-colored groups of nine tends to S. c9 is the limit of the lowest possible share, so c9 <= S. The program computes 2^35 S.

**Step 1 (one point at 0).** Adding the label of point 0 to all nine labels changes no sum of two labels, so no color. Each choice of the other eight labels comes from exactly 2^14 choices of all nine. So S is also the probability with point 0 at (0, 0) and eight uniform labels.

**Step 2 (the u's are solved).** Fix z_0 = 0, z_1, ..., z_8. All pairs have color c if and only if (u_i + u_j).p(z_i + z_j) = h(z_i + z_j) + c for all i < j, with u_0 = 0. This is a linear system in 56 unknown bits. Its rank r does not depend on c. It has no solution, or its solutions are a share of exactly 2^-r of all u's. No choice of u's has both colors.

**Step 3 (the shear).** Write z = (e, x), x the lowest L bits, and u = (v, y) in the same way, so u.z = v.e + y.x. Let x_0, y_0 be the lowest bits. Assume

* (a) if e = 0, the e-part of p(z) is 0,
* (b) if e is not 0, p(z) is z with its lowest bit flipped, and h(z) = x_0 + g(e) for some function g.

Let A be a linear map from the e's to the x's, A^T its transpose, and a the vector with a.e = (Ae)_0. Let D be the diagonal matrix of a, so (De).e = a.e. Define

    F(v, y, e, x) = (v + A^T y + De, y, e, x + Ae).

*Claim: F is a linear bijection and f(F(w)) = f(w) for every label w.* F is linear by its form. It fixes y and e, and these give back v and x, so it is a bijection. If e = 0, only v changes, and by (a) f does not depend on v. If e is not 0, then by (b) f = v.e + y.x + y_0 + x_0 + g(e). Here v.e changes by (A^T y).e + (De).e = y.(Ae) + a.e, y.x changes by y.(Ae), and x_0 changes by a.e. The sum is 0.

Since F is linear, it keeps the color of every pair, and point 0 stays at (0, 0). For fixed z's it maps the u's one-to-one. So the lists z_i = (e_i, x_i) and (e_i, x_i + Ae_i) have the same number of solutions in step 2.

*Use.* For given e_1, ..., e_8, go through their different values in increasing order and pin each one that is not in the span of the smaller ones. (0 is in every span.) The k pinned values are linearly independent. In each pinned group take the point with the lowest number. For any x's of these k points some A has Ae = x at all of them, and its shear moves them all to x = 0. So the 2^(Lk) classes of lists, sorted by these x's, have equal sums. The program counts the class with all of them 0, times 2^(Lk).

For our pattern L = 5. The program does not assume (a) and (b). It checks f(F(w)) = f(w) on all 2^14 labels for every A with a single 1. These F generate all shears of the z's, because A and B one after the other move the z's like A + B.

**Step 4 (sorted lists).** Renumbering points 1 to 8 changes no count, so each list is visited once, sorted by e and then x. Let m be the sizes of the groups with equal e, and r_x how often each x comes in a group, pinned points left out. The e's can be assigned in 8! / prod m! ways. The x's of a group can be assigned in m! / prod r_x! ways, or (m-1)! / prod r_x! if the group is pinned. So a sorted list stands for

    w = 8! 2^(Lk) / (prod of m over pinned groups * prod of all r_x!)   lists.

**Step 5 (the sum).** With q the number of colors that have a solution, 2^35 S = 2^-57 * sum of w q 2^(36-r). All terms are whole numbers, so nothing is rounded. The program also checks that the w add up to 2^56, the number of all lists.
