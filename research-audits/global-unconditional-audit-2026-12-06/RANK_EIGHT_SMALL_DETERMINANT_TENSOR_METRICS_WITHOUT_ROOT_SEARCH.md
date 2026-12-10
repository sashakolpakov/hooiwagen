# Rank-eight small-determinant tensor metrics without a shortest-root search

Alexander Kolpakov — Advent 2026

This note extends the recognized E8 construction to written tensor products of arbitrary positive even integral rank-eight forms of determinant at most eight. The metric and its actual value lattice are acquired before any shortest vector is obtained. The tensor-purity argument below is elementary; no E-type theorem, root classification or hidden-chart algorithm is imported. The accepted family is structured and classically tractable in fixed factor dimension. No general metric-supply or quantum speedup claim is made.

## 1. Input, acceptance and conclusion

Let G be a positive integral Gram matrix in its original integer coordinates, of dimension N=8^t, t>=1, and total written binary height beta. We give an input-only recognition test for

    G=C_1 tensor ... tensor C_t,
    C_i integral, positive definite, even, rank 8,
    1<=det C_i<=8.                                      (1)

Even means that every diagonal entry is even. The test refers to the written coordinate order; it does not recover arbitrary hidden GL_N(Z) tensor charts. No factor or original shortest vector is supplied. On acceptance the construction acquires an integer-coefficient degree-three map Psi:Z^N->Z^P, P=120^t, a union S of full original congruence classes, its ACTUAL lattice Gamma=span_Z Psi(S), and a positive integral Gram on Gamma. Every original first belongs to S and has tag norm one. An ordinary unit-list call followed by coordinate-cube tests recovers every original first, and therefore an original shortest vector.

The squared minimum and normalized squared minimum obey

    mu(G)=2^t=N^(1/3),
    mu(G)/(det G)^(1/N) >= N^(5/24).                    (2)

The exact acquisition has exp(O(log^2(2N))) times a fixed polynomial in beta cost. The optional ordinary quantum unit-list composition has the same QP dimension dependence and a fixed original-height exponent. Numerical residue enumeration and all returned candidates are included. These inputs need not be unimodular.

Every factor in (1) has content one: if its entries have common divisor g, then g^8 divides its positive determinant, so g=1. To recognize (1), partition a nonterminal Gram into 8 by 8 blocks of size m=N/8. Let g be the positive content of its top-left block and B=G_11/g. Use Bezout coefficients of B's entries to acquire the candidate integer scalars a_ij, and verify every block equals a_ij B exactly. Test A=(a_ij) for positivity, even integrality and determinant between one and eight. Recurse on B. At dimension eight perform just these tests. Reject any failure. On true inputs (1), the remaining tensor B has content one, and this procedure recovers the factors exactly. The products of entry-content ideals show that tensor products of primitive integer matrices are primitive. This proves completeness on the stated written-order family and soundness by the reconstructed equality. All tests are rational or integer linear algebra of polynomial bit cost. No root enumeration occurs.

## 2. Elementary purity when one factor has rank at most eight

Write V_r for the volume of the Euclidean unit ball in R^r. If an r-dimensional lattice has squared minimum m and Gram determinant Delta, the open ball of radius sqrt(m)/2 injects into its real torus: two congruent points would differ by a nonzero lattice vector of length strictly less than sqrt(m). Comparing volumes gives

    Delta^(1/r) >= m/h_r,
    h_r=4/V_r^(2/r).                                   (3)

This is the elementary packing form of the usual Minkowski bound; it follows directly by integrating over a fundamental domain, with no enumeration assumption.

For 2<=r<=8 one has h_r^2<r. Here is a complete numerical reduction using exact ball volumes; the right column is the equivalent inequality.

| r | V_r | h_r^2<r is equivalent to |
|---|---|---|
| 2 | pi | pi^2>8 |
| 3 | 4pi/3 | pi^4>48 |
| 4 | pi^2/2 | pi^2>8 |
| 5 | 8pi^2/15 | pi^8>20736/5 |
| 6 | pi^3/6 | pi^6>2048/3 |
| 7 | 16pi^3/105 | pi^12>207360000/343 |
| 8 | pi^4/24 | pi^4>96 |

All follow from pi^4>96, itself implied by pi>157/50. For example pi^6>96*8=768>2048/3; pi^8>96^2>20736/5; and pi^12>96^3>207360000/343. Thus no approximate computation is part of the proof.

Let A,B be positive lattices with rank A<=8, and let z be a tensor of rational matrix rank r>=2. In integer bases, choose an HNF basis of the column lattice of its integer coefficient matrix. Expressing its columns in that basis gives an integer rank factorization. Consequently

    z=sum_(i=1)^r a_i tensor b_i

with a_i integral and independent in A and b_i integral and independent in B. Let G_A,G_B be their r by r positive Gram matrices. The squared tensor norm is tr(G_A G_B). Applying AM-GM to the positive eigenvalues of G_A^(1/2) G_B G_A^(1/2), then (3) to the two integral sublattices, gives

    q(z)>=r(det G_A det G_B)^(1/r)
         >=[r/h_r^2] mu(A)mu(B)>mu(A)mu(B).             (4)

A rank-one tensor also has an integral rank-one factorization, and its norm is at least mu(A)mu(B), with equality attained by first vectors in both factors. Thus

    mu(A tensor B)=mu(A)mu(B),
    every first is a pure product of first vectors.     (5)

This proves the full purity assertion needed here for any rank-at-most-eight first factor; the second factor is unrestricted. It is stronger than an existence-only pure-minimum assertion.

For an even positive rank-eight C with det C<=8, (3) and V_8=pi^4/24>sqrt(8) imply mu(C)<4. Even integrality and positivity give mu(C)>=2, hence mu(C)=2. Iterating (5) proves that every first of (1) is z_1 tensor ... tensor z_t with q_(C_i)(z_i)=2. The tensor determinant identity gives

    (det G)^(1/N)=product_i(det C_i)^(1/8)<=8^(t/8),

which proves (2). This argument establishes existence and purity without finding any factor root.

## 3. The input-derived positive cubic metric

For any rank-eight C let phi(z) be all 120 raw homogeneous degree-three monomials in eight variables. Define the rational symmetric raw Gram H_C by the bilinear polynomial identity

    phi(z)^T H_C phi(w)
       = b_C(z,w)^3/6-q_C(z)q_C(w)b_C(z,w)/24.          (6)

Expanding both monomial dictionaries acquires H_C exactly, and 24 H_C has integer entries. To prove positive definiteness, identify the feature space with symmetric third tensors on the Euclidean space with metric C. The tensor norm pairs pure cubes by b_C(z,w)^3. Contraction T has T(z^tensor3)=q_C(z)z; its adjoint is the symmetrization of the metric tensor with a vector. The three contractions give TT*=(8+2)I/3, so ||T||^2=10/3. Therefore (6) is at least

    (1/6)||v||^2-(1/24)(10/3)||v||^2=||v||^2/36.

The passage to raw monomials is invertible, and H_C is strictly positive.

If q_C(z)=q_C(w)=2 modulo 12, write q_C(z)=2a,q_C(w)=2a', with a,a'=1 modulo 6. Formula (6) becomes (b^3-aa'b)/6, which is an integer because b^3-b is divisible by six. Its pure diagonal is q_C(z)^3/8; every factor first therefore has tag norm one. No root count, root basis, unimodularity or saturation inference is used.

Index an original coordinate by A in {1,...,8}^t. For each site choose a_i<=b_i<=c_i; form global multiindices A=(a_i), B=(b_i), C=(c_i), and put

    Psi_(A,B,C)(X)=X_A X_B X_C,
    P=120^t,
    H_raw=H_(C_1) tensor ... tensor H_(C_t), D=24^t.     (7)

These are distinct integer monomials: each unordered global triple in this dictionary has its unique coordinatewise minimum, middle and maximum. All original coordinate cubes occur. On a pure X= tensor_i z_i, the vector Psi(X) is tensor_i phi(z_i). Thus H_raw is acquired, rational SPD, D H_raw is integral, and every original first has pure value one.

For t>=2 the pure function is nonradial on the original whole vector space. Choose incomparable original multiindices A,B and restrict X to s e_A+r e_B. Only their two cubes survive in (7), so its squared tag norm has monomials s^6,s^3r^3,r^6 only. If q_G(X)=alpha s^2+2gamma sr+beta r^2, alpha,beta>0, the coefficient of s^4r^2 in q_G(X)^3 is 3alpha^2 beta+12alpha gamma^2>0. Therefore the tag norm is not a scalar multiple of q_G^3. The Gram still factors over the acquired rank-eight sites; no claim of representation-independent nonfactorizability is intended.

## 4. Full ambient congruence source and exact value acquisition

For every factor enumerate z_i in (Z/DZ)^8 with q_(C_i)(z_i)=2 modulo 12, using representatives 0,...,D-1. Form each original seed a=tensor_i z_i, and define

    S=union_a(a+D Z^N),
    Gamma=span_Z Psi(S).                                (8)

One may deduplicate a modulo D. Each factor list is nonempty because its minimum is two, although no such minimum is found or used in constructing the list. Every original first belongs to S by (5). The source contains full original affine grids; its general points need not be pure tensors.

Pairings of seed tags are products of the integers from (6). For any original integer x, the difference Psi(a+Dx)-Psi(a) belongs to D Z^P. Because D H_raw is integral, expanding the pairing of two arbitrary translated tags proves H_raw is bilinearly integral on Gamma. This proves actual-source integrality before making any assertion about its lattice basis.

There are at most D^(8t)=24^(8t^2) seed tuples. For each seed and each multiindex alpha of total degree at most three, acquire

    Delta_(D e_1)^(alpha_1)...Delta_(D e_N)^(alpha_N) Psi(a),
    Delta_v f(x)=f(x+v)-f(x).                            (9)

All higher total differences vanish. The multivariate Newton formula expresses every Psi(a+Dx), for x in Z^N including negative coordinates, as an integer combination of (9), since all generalized binomial coefficients are integers. Conversely every difference is an integer combination of translated actual values. Integer image/HNF of these columns therefore acquires Gamma EXACTLY, without saturation or a finite-shell span oracle. At most binom(N+3,3) differences are needed per seed; evaluating the full degree-at-most-three monomial dictionary and projecting is an equivalent implementation.

A nonempty full affine grid is Zariski dense, and the monomials (7) are distinct. Thus Gamma has rational rank P. Let U be its acquired integer basis matrix. The actual Gram

    H=U^T H_raw U                                      (10)

is positive definite and integral. This construction does not substitute the formal tensor product of separate factor value modules for Gamma. Nor does it assert Gamma is generated by first tags or that H is unimodular. In particular the orthogonal-root-basis shortcut available for E8 is not used here.

## 5. Original readout and complete costs

Apply ordinary integral unit listing to (Gamma,H) in its acquired basis. For each returned unit v, put w=Uv in the raw feature coordinates. For every original coordinate A, its cube is w_(A,A,A); test its unique signed rational cube root X_A exactly, require X_A integer, and then test all identities w=Psi(X) and q_G(X)=2^t. False units are discarded. Every original first tag survives every test. Cube tests and all evaluations have polynomial bit cost in N,P and the acquired heights. No factorization of an unknown original word, simultaneous choice among cubic roots, or projective-shell inversion is left unpaid.

All original firsts are primitive; the included coordinate cubes show that their tags have ambient content one and hence are primitive also in Gamma. Independently, unit norm in an integral lattice gives primitivity. A positive integral lattice of rank P has at most 2P unit vectors: two distinct unit vectors other than opposites have integer inner product of absolute value less than one and so are orthogonal. Thus the total returned-unit and consistency work is polynomial after the unit-list call. This count is a consequence, not an acquired first-basis premise.

Input recognition is polynomial in N,beta. P=120^t=N^(log_8 120) is polynomial in N; all raw Gram matrices, degree-three differences and selected-cube maps have explicit polynomial-sized descriptions. Seed coordinates have bit length O(t log D), and finite differences use degree three and step D. HNF and matrix transport have cost polynomial in their full written size, with a fixed exponent on beta. The only combinatorial source factor is D^(8t)=exp(O(log^2(2N))). Ordinary unit listing has cost P^O(log P) times a fixed polynomial in its written height and logarithmic failure precision. These costs establish the stated QP original-size bound. Every residue, no-match recognition branch and false returned tag is charged; there is no occupied-address measurement or unknown shell-normalization input.

This is a positive metric supplier with growing normalized minimum, not only a processor conditioned on a successful metric. It covers the exact accepted written family (1). Fixed-dimensional factor SVP also makes the family classically solvable, so no speedup is claimed. The gain over the E8-specific proof is structural: no acquired shortest-root basis, E8 recognition or root classification is required to define the full source, the positive metric or its actual lattice. Arbitrary input metric supply, arbitrary hidden tensor charts and general minimum-retaining cap acquisition remain separate open tasks.

## 6. Dependencies and provenance

The sparse cubic dictionary, factor kernel, full ambient congruence thickening and Newton acquisition extend [the E8 construction](RECOGNIZED_E8_TENSOR_CUBIC_METRICS_AND_ACTUAL_AMBIENT_VALUE_LATTICES.md). Every ingredient used from that construction is proved again above. The elementary low-rank packing and trace proof supplies complete tensor purity without an E-type theorem or root classification.

The optional ordinary integral unit-list contract is primary Theorem 1.4(a,d), with the complete working-manuscript construction in the [integral decoder](../../manuscript/advent-2026-working/INTEGRAL_DECODER.md) and [bootstrap](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md). It retains its integral positive-Gram and bounded-error completeness scope; no new quantum circuit claim is made here. Exact HNF, positive rational linear algebra and integer perfect-cube tests are ordinary polynomial-bit operations.
