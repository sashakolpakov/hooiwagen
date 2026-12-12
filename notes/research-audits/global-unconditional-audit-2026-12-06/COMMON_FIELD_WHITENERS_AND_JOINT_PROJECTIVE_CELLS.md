# Common-field whiteners and joint projective cells at fixed rank

Alexander Kolpakov — Advent 2026

Research extension, 10 December 2026. The fixed-rank projective reader is proved separately in [the fixed-rank projective reader](FIXED_RANK_PROJECTIVE_CENTERS_AND_ORIGINAL_MINIMUM_READOUT.md), published SHA e1f945fb0cfd2d1615dc18223d33d1d63c4d5a03fb78a06fe7c5fb5480f14860. This note acquires one common field-valued approximate whitener and uses it to process a logarithmic-real-parameter family jointly at every embedding. It does not acquire a family containing an original minimum on every input. No mathematical program, numerical experiment, test, or build was run.

## 1. Input and coverage

Let L subset K^r be a written fractional R-module of fixed native rank r, with positive K-Hermitian metric G and its original ordinary norm. Put sigma(zeta)=zeta^5 and

    q=2r,
    G_0=diag(sigma G,G),
    epsilon=1/(16rn),
    a=epsilon^(3/2).                                      (1)

The fixed-rank reader uses the actual Gamma=span_R{(sigma x,x):x in L}; its source first slope and cutoff are acquired once. All final words are optimized in the original metric of L.

A family is a vector Z(t)=(A(t),B(t)) in K(t_1,...,t_k)^q, with a written semialgebraic real domain. Domain coefficients are rational or in the same ordered K^+. Every declared denominator is nonzero at every embedding on its chart; removable zeros are cancelled or assigned separate charts. At every retained parameter require nu Z(t) nonzero at each complex place. Expanded degrees and all charts are charged.

Assume that for some original first x and some permitted t, the projective sine distance, in the local G_0 metric, between

    nu Z(t) and (nu(sigma x),nu x)

is at most a/16 at every complex place. Neither this parameter nor the word is given. This is the coverage hypothesis. We will acquire and process a strict-quasipolynomial bank whenever k=O(log n), all expanded degrees and the number of domain polynomials are polynomial in n, and the number of charts is strict quasipolynomial.

## 2. One field-valued approximate whitener from the input

For each complex place nu choose the same exact isometry W_nu used by the fixed-rank reader, so W_nu* W_nu=(G_0)_nu. Exact Hermitian LDL over K and positive square roots of its real pivots supply it. Choose conjugate charts compatibly at conjugate places.

There is a deterministic polynomial-bit construction, from G_0 alone, of a single matrix C in GL_q(K) such that at every place

    (3/4)(G_0)_nu <= (nu C)* (nu C) <= (5/4)(G_0)_nu.       (2)

Here is an explicit construction and precision argument. Regard G_0 in the standard power basis of K^q with normalized trace. A rational lower bound l>0 on the smallest eigenvalue of that ordinary Gram is a lower bound for every local eigenvalue, because the normalized cyclotomic Fourier transform is unitary. It has polynomial binary length, for example by the determinant/trace inequality. Likewise the trace gives a polynomial-bit upper bound.

Approximate all W_nu compatibly by certified intervals. Interpolate each matrix-entry embedding array through the power basis, obtaining real coefficients, and round those coefficients rationally. This is possible because K tensor R is the full conjugacy-compatible embedding space. Choose coefficient accuracy so that

    ||nu C-W_nu||_op <= sqrt(l)/16                         (3)

at every site. A factor n times the coefficient error, and the fixed matrix dimension q, bound the embedding error. Thus the required precision is polynomial in n and the original bit length. The upper eigenvalue bound also gives polynomial coefficient heights.

Equation (3) gives ||(nu C)W_nu^{-1}-1||<=1/16. Squaring singular-value bounds yields (2), with spare margin. In particular every nu C is invertible, hence C is invertible over K. Its exact inverse has polynomial height. This can be checked by rational linear algebra. The simultaneous inequalities (2) may also be certified as ordinary rational Loewner inequalities in the standard power basis.

The construction approximates the separate algebraic square roots; it never adjoins their common compositum. It acquires C for every input, with no first-word information. C is only a coordinate device for the family; it does not replace L by C L or assume that C preserves any integer lattice.

## 3. Compact projector coordinates over one real field

Clear a common denominator in Z(t), with its nonzero-domain conditions retained, and put

    z_nu(t)=nu(C Z(t)),
    Pi_nu(t)=z_nu(t) z_nu(t)* / ||z_nu(t)||^2.              (4)

Pi_nu is a rank-one Hermitian projector. Its q diagonal real coordinates and the real and imaginary coordinates above the diagonal total q^2 real numbers, all in [-1,1]. They are rational functions of the real parameters over the single real coefficient field K^+. As in the unary construction, physical imaginary parts use the known sign of nu(i). No weight square root occurs in (4).

For a rational break b, each comparison of a projector coordinate with b is the sign of its numerator minus b times the positive denominator ||z_nu||^2. Degrees are at most twice the expanded degree of C Z; C has no parameter degree. Coefficient heights remain polynomial in the written data.

Thus one common field matrix has removed all independent local radical expressions from the sign-condition problem. This is valid for arbitrary positive Hermitian input G, not just diagonal scalar weights.

## 4. Rational line reconstruction from a projector cell

Use the rational grid step

    kappa=epsilon^2/(128q).                               (5)

Grid each of the q^2 n/2 real projector coordinates in [-1,1], keeping equality signs and a fixed side convention. For every attained joint cell, let M_nu be the Hermitian midpoint matrix: mirror the upper-triangular entries by conjugation and keep the diagonal real. Each complex matrix entry differs from the true projector by at most kappa.

Choose a largest diagonal midpoint (M_nu)_(ii) and set v_nu=M_nu e_i. Since Tr Pi_nu=1, and kappa<1/(4q),

    (Pi_nu)_(ii)>=1/q-kappa>=1/(2q),
    ||Pi_nu e_i||>=1/sqrt(2q),
    ||v_nu-Pi_nu e_i||<=sqrt(q) kappa.

The midpoint diagonal is positive, so v_nu is nonzero. The resulting rational Gaussian vector spans a line satisfying

    sin angle(v_nu,z_nu(t)) <= 2q kappa <= a/64.            (6)

The projector cell itself need not consist of projectors; only one attained rank-one projector is needed for this estimate. Each v_nu has polynomial numerical magnitude and O_r(log n) coefficient bits.

Let U_nu=W_nu(nu C)^{-1}. From (2), its singular values lie between sqrt(4/5) and sqrt(4/3), so its condition number is less than two. An invertible complex linear map changes projective sine distance by at most its condition number. The source/model coverage hypothesis therefore gives distance at most a/8 after applying C; combining this with (6), then applying U_nu, gives distance less than a/2 in the original weighted coordinates.

To meet the literal rational-center interface of the fixed-rank reader, approximate U_nu v_nu by a rational Gaussian vector v'_nu to projective sine error at most a/8. Its norm is bounded below by a constant depending only on q, since ||v_nu||>=1/(2q) and the smallest singular value of U_nu is at least sqrt(4/5). Its magnitude is likewise bounded above in terms of q. Certified interval evaluation therefore finds such a rational v'_nu with O_r(log n) output bits, using polynomial original-bit intermediate precision. Individual LDL square roots are evaluated separately. The triangle inequality for projective sine distance follows from its formula ||Pi_1-Pi_2||_F/sqrt(2).

The resulting center has total weighted sine error below a, exactly the protection threshold in the fixed-rank reader. Alternatively construct its patch metric directly from the raw line (nu C)^{-1}v_nu using the rational formula

    G_0 u u* G_0/(u* G_0 u)

for the rank-one metric contribution, followed by the same certified ordinary Gram rounding. Either implementation avoids a common radical extension.

## 5. Paid traversal of only the joint cells

For fixed r, (5) has inverse polynomial numerical size in n. The total number of grid comparisons is

    S_grid=O(q^2 n/kappa)=O_r(n^3).                        (7)

Include the domain, denominator and nonzero-vector tests. Express all coefficients in one real primitive element of K^+ with a rational isolating interval; adding that one variable produces rational polynomials in k+1 variables of degree O(n+d), where d is the expanded family/domain degree.

Enumerate realizable sign conditions jointly. Equivalently, insert the comparison polynomials successively, try the three extensions of each realizable prefix, and decide each by a paid one-block existential real formula including the domain. The singly exponential sign-count bound limits the number of prefixes. Theorem 2.18 of [Basu's survey](https://www.math.purdue.edu/~sbasu/raag_survey2011_final.pdf#page=13) supplies the corresponding bit-cost bound for each decision. The combined cost is

    [2+(S_0+S_grid)(n+d)]^O(k+2) poly(beta),               (8)

with a fixed exponent on original heights. All equality strata, isolated parameters, unsuccessful prefixes and empty cells are included. No independent choice of a local cell is enumerated unless realized by this same parameter tuple.

For each retained joint label, form the center datum v'_nu and call the fixed-rank original-word reader. The source filtration, source scale and actual pair-module basis can be shared. Each metric call still costs 2^O_r(log^2 n) poly(beta), and every false or empty call is paid. Its final Gaussian section is optimized in the original metric, so retaining one covered minimum suffices even if other centers return unrelated original words.

When r is fixed, k=O(log n), d,S_0 are polynomial in n and the chart portfolio is strict quasipolynomial, the total including all center calls is

    2^O_r(log^2 n) poly(beta).

Arbitrary coefficient heights enter only the fixed polynomial factor. No prior height compression, free source chart, lattice-integral whitener, or numerical quotient enumeration is assumed.

## 6. The remaining source task

The common C is acquired unconditionally from the original metric. The joint traversal is unconditionally priced for every family of the stated form. The missing all-input premise is a source-derived family satisfying the projective coverage hypothesis for at least one original minimum. Neither a compact suspension description nor a small number of geometric vertices alone proves that premise or bounds the number of independent real parameters.

This is a fixed-rank extension of [the joint Hopf-cell construction](JOINT_HOPF_CELLS_FROM_LOGARITHMIC_REAL_PARAMETERS.md), published SHA 721cbd55c219b4273d90af46763a1115874dd2ddee1825a8633188d1219991c0. The new acquired approximate field whitener removes the need for separate weight-radical sign identities and handles general Hermitian matrices. The exact fixed-rank first-word reader and its certified failure contract are imported with the source hash stated at the beginning.

