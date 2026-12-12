# Integral cubic tensor envelopes and complete genuine-unit purity

Alexander Kolpakov — Advent 2026

The explicit integral envelope below replaces the global quantum unit call by a polynomial classical factor computation on the recognized rank-eight family. It also identifies the entire genuine unit-tag locus on its full ambient congruence source.

## 1. Acquired factor envelopes

Let C_1,...,C_t be positive even integral rank-eight Grams, G=tensor_i C_i, N=8^t, and P=120^t. Let phi_i contain all raw cubic monomials in eight coordinates, and let H_i be the positive rational Gram defined by

    <phi_i(z),phi_i(w)>_(H_i)
      =b_i(z,w)^3/6-q_i(z)q_i(w)b_i(z,w)/24.             (1)

As proved in the preceding source, 24 H_i is integral and H_i is SPD: the contraction operator on symmetric third tensors has squared norm 10/3, so (1) is bounded below by the canonical tensor norm divided by 36. If q_i(z),q_i(w)=2 modulo12, (1) is an integer.

Acquire the following FULL-RANK integral lattice in raw cubic space:

    Lambda_i = span_Z{phi_i(z):q_i(z)=2 mod12}
               +24 Z^120.                             (2)

Only the 24^8 residue representatives are needed in the first summand: phi_i(z+24v)-phi_i(z) belongs to 24 Z^120. Their tags and the columns 24e_j give an exact integer image/HNF basis U_i. This is fixed-dimensional, input-only acquisition. It uses no roots, minima or proposed successful metric.

The Gram U_i^T H_i U_i is integral and positive definite. Source-source pairings are integral by (1). Source/24e_j pairings are integral because 24H_i is integral, and 24e_j/24e_k pairings are integral for the same reason. These checks apply to every generator pair, not just to diagonal values. The added 24Z^120 guarantees full rank even if the first residue list is empty.

For the selected monomials of the preceding source, write

    Psi_(A,B,C)(X)=X_A X_B X_C,
    A<=B<=C coordinatewise,
    H_prod=tensor_i H_i,   D=24^t.                     (3)

Let S be the union of a+D Z^N over all pure seeds a=tensor_i z_i with q_i(z_i)=2 modulo12, and let Gamma=span_Z Psi(S) be its ACTUAL value lattice. In particular S is not restricted to pure words. The integral tensor product

    Lambda_prod=tensor_i Lambda_i                       (4)

contains every seed tag tensor_i phi_i(z_i). It also contains D Z^P because each factor contains 24Z^120. Since Psi has integer coefficients, Psi(a+Dx)-Psi(a) lies in D Z^P. Therefore

    Gamma subset Lambda_prod.                         (5)

This is a proved integral overmodule inclusion, not an identification with the actual source image. The tensor-product Gram is integral SPD on (4), and the tensor of the acquired bases U_i gives its exact basis. There is no global residue enumeration in this envelope acquisition.

## 2. Units in an integral tensor product are pure

Let A,B be positive integral lattices. For any nonzero tensor v of rational tensor rank r, an integer rank factorization of its coefficient matrix supplies independent integral a_1,...,a_r and b_1,...,b_r with v=sum_i a_i tensor b_i. To obtain such a factorization, take an HNF basis of the integer column lattice and express all columns in that basis. The two resulting Gram matrices G_A,G_B are positive integral matrices; their positive determinants are integers and hence at least one. Thus

    q(v)=tr(G_A G_B)
        >=r(det G_A det G_B)^(1/r)>=r.                (6)

If v is a unit, r=1. Its two integral factors have positive integer squared norms whose product is one, so both are units. Iteration proves that EVERY unit of Lambda_prod is a product of units of its factors. This uses integrality, not a small-rank tensor-purity theorem or semistability.

Now suppose X is an original integer word in S with p(X)=Psi(X)^T H_prod Psi(X)=1. By (5)--(6), Psi(X)=tensor_i u_i for nonzero factor units u_i in Lambda_i. Every coordinate cube X_A^3 is present in Psi. Let d_(i,a) be the diagonal-cube coordinate of u_i, and take its unique signed real cube root y_(i,a). Then

    X_(a_1,...,a_t)^3=product_i d_(i,a_i)
    implies X_(a_1,...,a_t)=product_i y_(i,a_i).         (7)

No factor diagonal vector is identically zero, since X is nonzero. Hence X has real tensor rank one. The polynomial flattening minors are rational, so its rational tensor rank is also one; applying the integer rank-factorization argument successively gives an integral factorization X=tensor_i z_i with all z_i nonzero. Using the pure diagonal in (1),

    1=p(X)=product_i q_i(z_i)^3/8.                     (8)

Each q_i(z_i) is a positive even integer. Therefore every q_i(z_i)=2. Conversely every such product belongs to S and has p=1. We have proved the exact locus identity

    {X in S:p(X)=1}
       ={tensor_i z_i:q_i(z_i)=2 for every i}.          (9)

This result holds for arbitrary positive even rank-eight factors, including factors with no roots (then both sides are empty). No determinant bound, E8 overlattice, root-basis completeness or primitivity assumption is needed for (9).

## 3. Polynomial classical acquisition and original readout

A positive integral lattice of fixed rank120 has a polynomial-bit algorithm listing all its norm-one vectors. For completeness, LLL its actual integral Gram with parameter3/4. Its first basis vector has squared norm at least one. The Lovasz inequalities imply every Gram-Schmidt squared length is at least 2^(-119). Reverse-coordinate enumeration in the centered closed unit ball therefore has at most (1+2^61)^120 branches, an absolute constant. At each step use exact rational squared-distance comparisons, including the boundary. Standard LLL and enumeration bit bounds are polynomial in the written Gram height; there is no dependence on the numerical size of that Gram in the branch count. At most240 units are returned, because distinct unit lines are orthogonal in an integral lattice.

Perform this computation on every acquired Lambda_i. For each raw factor unit u_i, take the unique signed rational cube roots of its eight cube coordinates, require them to be integers, verify all120 cubic identities u_i=phi_i(z_i), and test q_i(z_i)=2. This recovers every factor root and rejects all false factor units. It acquires the metric (2) first, and obtains roots only by decoding its units; no shortest-root basis or supplied factor minimum is a premise.

Choose one sign on each retained factor root line and form all tensor products with an overall sign. There are at most 2*120^t=2P outputs. They are original integer words, and are exactly the genuine unit-tag words in (9). One can additionally apply the complete original cube reader directly to a tensor of factor units; (7)--(9) prove the same soundness. Thus the envelope does not introduce any unpaid unit ghosts or source-address search.

All factor residue lists have at most24^8 entries, an absolute constant; their coordinates and bases are bounded-height integers independent of the height of C_i, while H_i has polynomial written height in C_i. The t factor unit lists, their HNF/LLL operations, tensor bases, and at most2P original outputs have polynomial cost in N and the total original bit length, with an absolute fixed exponent. This is a theoretical fixed-dimension bound; the constants from dimension120 and 24^8 are not claimed to be small.

For the accepted written family of the preceding note, namely even rank-eight factors with det C_i<=8, its elementary packing proof gives mu(C_i)=2 and EVERY original first pure. Consequently (9) is exactly the original first shell, and this polynomial classical procedure solves that accepted family. The normalized minimum lower bound remains N^(5/24). Acquisition of the ACTUAL Gamma by Newton/HNF is still available at its separately proved QP cost, but is unnecessary for this sound envelope reader. The polynomial algorithm does not assert Gamma=Lambda_prod or that either lattice is unimodular.

## 4. Exact scope of same-polynomial Gram corrections

Suppose H' is any positive integral Gram on the actual Gamma with the same pure function on S, meaning Psi(X)^T H' Psi(X)=p(X) for every X in S. Then a genuine unit-tag word for H' satisfies p(X)=1 and is therefore one of the pure words in (9). This conclusion does not depend on how H' is acquired, on its distance from H_prod, or on the dimension of the allowed correction space. In particular any Gram correction whose quadratic value vanishes on every source tag cannot turn a mixed word of the PRESENT S into a unit tag. The assertion is about genuine original tags; H' may have other unit vectors failing the original cube identities.

This settles a design question for this specific polynomial and congruence source. It does not constrain different pure polynomials, new source models without inclusion (5), nonintegral-reference transitions or other tag maps. A construction aimed at genuinely mixed minima must change one of those ingredients, and must prove its own original-word retention. There is no general quantum lower-bound claim.

## 5. Provenance and frozen scope

The [rank-eight construction](RANK_EIGHT_SMALL_DETERMINANT_TENSOR_METRICS_WITHOUT_ROOT_SEARCH.md) supplies the cubic kernel, selected dictionary and factor-minimum/first-purity statement for the det<=8 application. Their operative formulas are restated here. The envelope, unit-purity and classical readout proofs above are complete; no E-type theorem, quantum subroutine or acquired shortest-root basis is required.
