# A finite integral metric bank hitting every product-small tag

Constructive theorem, 10 December 2026. For two written positive-semidefinite metric generators, a polynomial-size bank of integral metrics preserves every individual success of the entire positive cone. Neither the useful tag nor its cap, the successful weights, their height, or a strict margin is supplied. The proof uses two-dimensional integer hulls and the determinant-free marked-line reader. It does not assert that an arbitrary input has a successful metric in the declared cone.

## 1. Actual data and statement

Let K=Q(zeta_(2n)), R=Z[zeta], n=2m>=4 dyadic. Let Gamma be an acquired actual R-lattice in K^P, of ordinary rank D=nP, with its ordinary basis and scalar mark J. Let A and B be rational symmetric D-by-D matrices, linearly independent over Q, positive semidefinite, J-invariant, and with A+B positive definite. These conditions are exactly checkable. Write A_sigma and B_sigma for their local Hermitian forms at the m complex places; these are positive semidefinite, with positive-definite sum at every place.

For a nonzero v in Gamma and positive weights w=(u,vv), define

    H_w=u A+vv B,
    F_v(w)=product_sigma [u A_sigma(v_sigma)+vv B_sigma(v_sigma)].  (1)

The repeated letter in vv denotes the second weight, not the tag. Every factor in (1) is positive. An integral metric here means that ALL bilinear entries of H_w on the actual ordinary basis of Gamma are integers.

THEOREM. In deterministic time polynomial in D and the written bit length of A,B and the actual basis, acquire a nonempty polynomial-size list of positive rational weights w_1,...,w_s with integral H_(w_i), such that

    for every nonzero v in Gamma and every positive integral w,
    some i satisfies F_v(w_i)<=F_v(w).                            (2)

The same list works simultaneously as a hitting list for all tags and all positive thresholds: the index i may depend on the tag. All output weights have polynomial bit length. The theorem requires no oracle for the unknown tags, no real optimization over their cap and no bound on the height of w. The proof and bank acquisition are classical. The word-recovery application in Section 5 uses the quantum integral-lattice decomposition.

## 2. Acquire the complete weight lattice

Form C=span_Z{(A_ij,B_ij):1<=i<=j<=D} in Q^2. Independence gives rank two. Clearing a written common denominator and using integer normal forms acquires C and its ordinary dot-product dual

    W=C^#={w in Q^2:H_w is integral}=V Z^2,
    V in GL_2(Q).                                                (3)

This retains every actual bilinear integrality constraint, including denominators and indices of the value lattice. It is polynomial in the written data, without enumerating any index. The resulting V has polynomial bit length.

For z in Z^2, w=Vz is positive exactly when both rows of V have positive dot product with z. Multiply each row by a positive rational scalar to make it a primitive integral row a_i. Then positivity on integral z is exactly

    P={z in R^2:a_1 z>=1, a_2 z>=1},
    positive integral weights=V(P intersect Z^2).                 (4)

The rows a_1,a_2 are independent. The rational polyhedron P is a translate of a pointed full-dimensional rational cone. It has integer points, for instance a sufficiently large integer multiple of a rational interior point. Its integer hull P_I=conv(P intersect Z^2) is a nonempty pointed rational polyhedron with the same recession cone. In particular it has finitely many vertices and no lines.

Acquire all vertices z_1,...,z_s of P_I and put w_i=Vz_i. They are integer points of P, so every output metric is positive definite and integral. Section 4 prices this operation at the original binary height.

## 3. Why one vertex preserves each unknown success

Fix any nonzero tag v, solely for this proof. Set a_sigma=A_sigma(v_sigma)>=0 and b_sigma=B_sigma(v_sigma)>=0. Their sum is positive. On the positive quadrant the function

    f_v(u,vv)=log F_v(u,vv)
              =sum_sigma log(u a_sigma+vv b_sigma)                (5)

is concave and nondecreasing in each coordinate. No convexity of a product sublevel set is claimed or needed.

Every z in P_I has a decomposition z=sum_i theta_i z_i+r with theta_i>=0, sum_i theta_i=1, and r in rec(P_I). The linear change V sends this recession cone to the nonnegative quadrant, since (4) was obtained from its two coordinate-positivity conditions by positive row scalings. Thus w=Vz=sum_i theta_i w_i+Vr and Vr>=0 coordinatewise. Applying monotonicity and then concavity gives

    f_v(w)>=f_v(sum_i theta_i w_i)>=sum_i theta_i f_v(w_i)
            >=min_i f_v(w_i).                                   (6)

Exponentiating proves (2). This argument is valid for arbitrarily large positive weights and for every strict success threshold. It does not estimate or round any logarithm in the algorithm. The tag is never inspected to construct the bank.

## 4. Polynomial bank size and binary height

Use the two-dimensional integer-hull algorithm of Harvey, Theorem 6.11 (the two-inequality case), or Theorem 6.12. With Amax=max(1,absolute values of the a_i coordinates), it computes the hull with O(log(2+Amax)) cuts/arithmetic operations in this two-inequality case. Theorem 6.7 bounds cut-normal coordinates by Amax. Hence there are O(log(2+Amax)) vertices; exact intersections of adjacent nonparallel supporting lines produce them. This is an operation on the two weight coordinates, not on the D ordinary source coordinates.

Here the vertex bit bound is also elementary, independently of any general hull-height estimate. Put f=(a_1;a_2)^(-1)(1,1)^t. Its coordinates have magnitude at most 2 Amax because the nonzero integer determinant has absolute value at least one. Let r_1,r_2 be the primitive integer extreme recession rays, oriented into P. Their coordinates have magnitude at most Amax. Write a vertex z of P_I as f+alpha r_1+beta r_2, alpha,beta>=0. If alpha>=1, both z-r_1 and z+r_1 are integer points of P, and z is their midpoint, contradicting extremality. Similarly beta<1. Therefore

    ||z||_infinity<=4 Amax.                                     (7)

Thus every output coordinate has O(log(2+Amax)) bits. Every facet is incident to a vertex, and with the cut-normal bound its integral right-hand side has magnitude at most 8 Amax^2. The continued-fraction and rational intersection operations in Harvey's pair algorithm therefore use polynomial-bit integers; Euclidean division on such inputs has polynomial bit cost. No enumeration through Amax, an output weight or its denominator is used. Combining with the exact computation of V proves the theorem's polynomial written-bit bound.

Primary source: Warwick Harvey, *Computing Two-Dimensional Integer Hulls*, SIAM Journal on Computing 28(6) (1999), 2285--2299, DOI 10.1137/S009753979528977X, https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Harvey.pdf. The local PDF [Harvey PDF](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Harvey.pdf) has SHA256 d6a1a3ed62936ee12f1cb6ec466184f8623974a83483ce6739b382e41c1f125e. The stated algorithm is imported. Root read the introduction and two-inequality setup on pp. 2285--2287 and the coefficient/count/runtime results and operative proofs on pp. 2293--2296; the proof auditor independently read the same contracts and the preceding coefficient lemma. Only static document/image extraction was used. Formula (7) is the direct height check for our special right-hand sides.

## 5. Quantum recovery without a determinant or a target test

Run the determinant-free marked-line procedure on every H_(w_i). Its statement and proof are in [product small marked lines and direct original word recovery](PRODUCT_SMALL_MARKED_LINES_AND_DIRECT_ORIGINAL_WORD_RECOVERY.md) (reviewed private source), SHA256 ebe1c15028d5c5d75906e6ec7fa69e83837ceb4b0067ff9bbde9146cfb06e40e. For any tag v with F_v(w)<2 at ANY positive integral w, (2) gives F_v(w_i)<2 in at least one bank metric. The orbit Rv is then a unimodular orthogonal summand for that metric. Closing each ordinary quantum-output summand under J and retaining ordinary rank n lists the protected marked line among at most P lines, on completeness. The full unimodular core may equal Gamma; no determinant inequality is needed.

For the full binary tag (y^h,y^(h-1)sigma5(y),...,sigma5(y)^h), each retained line supplies its adjacent-coordinate ratio, the equation sigma5(y)=lambda y, and an exact original section of ordinary rank at most two. For the artificial scalar-extension degree-one tag, or its invertible full-Galois chart, the rational original pullback has rank at most one. These are the declared readers; an arbitrary feature map or operator requires its own priced reader. Filter every branch by actual original membership and optimize using the original Gram. The least nonzero word from all branches is an original minimum whenever a minimum's tag succeeds anywhere in the cone. No decision of F_v(w)<2 for an unknown v is performed: the algorithm simply processes the complete acquired metric bank.

The total cost is polynomial bank size times the inherited ordinary-dimension quantum cost D^(4 log_2 D+4 log_2 log_2(4D)) times a fixed polynomial in acquired bit height and requested failure precision, plus the paid original readers and source-value acquisition. Assign a summable completeness error to the bank. Advice acquisition has its stated Las Vegas expected cost, and decomposition completeness has bounded error; missing tags on an incomplete output are not recognizable. With D and the acquired numerical source-feature sizes quasipolynomial in n, the whole composition is general quasipolynomial with a fixed original-input-height exponent.

Primitive content is already covered. If a rational positive combination T=uA+vvB succeeds only after division by its actual bilinear content c, then T/c is an integral member of the same positive cone, with weights (u/c,vv/c) in W. Equation (2) hits its success. Denominator clearing with an unchanged threshold is never assumed.

## 6. Exact scope

The bank is a complete input-only supplier of metrics for this TWO-generator positive cone: it preserves every product-small tag that any member can protect, including an unknown minimum. It therefore removes the need to guess integral weights, a margin, a height bound, or a determinant gap within that cone. It does not prove that a useful pair A,B exists for every original input, that a prescribed spherical reference passes, or that every original cap can be covered with these metrics. Those are separate geometric/arithmetic coverage statements.

If A,B are dependent, reduce the actual metric cone to its single positive-definite generator. The smallest positive member of its one-dimensional integral scale lattice dominates all other members for (1), and one metric suffices; this claim concerns the actual product energy, not an unrelated loose reference formula. If A+B is singular, no strictly positive combination is positive definite. The theorem deliberately does not extend the hull-size bound to a growing number of weights: fixed-dimensional integer-hull bounds alone need not preserve a fixed exponent on original bit height. The separate few-weight convex trace theorem handles a different, stronger retention inequality with its own stated price.

No numerical example, mathematical program, test or build was run for this proof. It is a separate analytical companion; the frozen predecessor notes are unchanged.

Reviewed private source: SHA256 `1818d585ed636e40bac607cef344ea661a85488bf7bdca3e3c9491d52c6b07b0`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed source bodies; linked published copies retain their recorded proof scope.
