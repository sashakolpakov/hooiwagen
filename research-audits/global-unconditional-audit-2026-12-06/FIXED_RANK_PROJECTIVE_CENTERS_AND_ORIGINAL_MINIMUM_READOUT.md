# Fixed-rank projective pair centers and original minimum readout

Alexander Kolpakov — Advent 2026

Research extension, 10 December 2026. The argument below was checked statically. No mathematical program, numerical experiment, test, or build was run. This is an original-word reader from supplied local projective centers. It does not supply a minimum-bearing center on every input.

## 1. Written source and the known determinant scale

Let K=Q(zeta_(2n)), R=Z[zeta_(2n)], where n>=4 is dyadic. Let L be a written fractional R-module of native rank r, in K^r, with a positive definite K-Hermitian metric G. Its ordinary quadratic form is

    q(x)=Tr_(K/Q)(x* G x)/n,
    mu=min_(0!=x in L) q(x).

A nonfree module is allowed. The module can be represented by its actual ordinary lattice basis; no free chart or bounded-index free submodule is required. An ordinary rational marked Gram of native rank r can first be put in this field-coordinate representation by rational linear algebra.

For a nonzero native rank-j submodule A with its induced metric, write

    g(A)=det(Gram(A))^(1/(nj)).                              (1)

This is the squared normalized determinant. Let s be the least value of (1) on nonzero R-submodules of L. It is the squared first slope of the source canonical filtration, so it is acquired with that filtration. Minkowski's bound on its first term gives

    mu <= rn s.                                             (2)

Here the first term may have native rank less than r; using rn only weakens the bound. A rational b with

    s/2 <= b <= 5s/8                                         (3)

can be computed by exact determinant comparisons and a constant-relative-precision root approximation. Neither mu nor a shortest word is an input to this computation.

Fix sigma(zeta)=zeta^5. Its fixed field F is Q(i). The same argument works for any nonidentity sigma, with the last section dimension replaced by [Fix(sigma):Q].

## 2. Direct sums preserve the lower slope bound

Give sigma L its transported metric sigma G. Thus sigma:L -> sigma L is an isometry. On the raw direct sum

    M=(sigma L) direct-sum L

use the orthogonal metric G_0=diag(sigma G,G). Every nonzero native rank-j submodule A of M satisfies

    g_(G_0)(A) >= s.                                        (4)

Here is a proof that also covers nonfree modules and nonsaturated A. Put A_1=A intersect ((sigma L) direct-sum 0), and let A_2 be the image of A in the second summand. The ordinary lattice exact sequence for A_1, A and A_2 gives determinant multiplicativity using the orthogonal quotient metric on A/A_1. That quotient metric is at least the metric induced from the second summand: minimizing the norm of a lift leaves its second coordinate unchanged. If the native ranks are j_1,j_2, with j_1+j_2=j, it follows that

    g_(G_0)(A)^j >= g(A_1)^j_1 g(A_2)^j_2 >= s^j.            (5)

Zero-rank factors are omitted. No assertion about an ordinary sublattice that is not R-stable is needed.

Acquire the actual pair module

    Gamma=span_R{(sigma x,x): x in L} subset M.              (6)

For an ordinary basis b_1,...,b_(rn) of L, the rn^2 vectors

    zeta^a (sigma b_i,b_i), 0<=a<n,

generate (6). Rational denominator clearing and ordinary HNF compute it exactly. Do not replace it by its saturation in M.

Its native rank is 2r. Choose K-independent b_1,...,b_r from L. For each i, the pairs belonging to b_i and zeta b_i span both coordinate copies of the corresponding line, since zeta-sigma(zeta) is nonzero. Consequently (4) applies to every nonzero R-submodule of the actual Gamma. The raw pair cost satisfies

    q_0(sigma x,x)=2q(x).                                   (7)

## 3. Weighted projective centers

At each complex place nu, choose a specified isometry C_nu from the positive Hermitian space with matrix (G_0)_nu to standard C^(2r), so C_nu* C_nu=(G_0)_nu. For example use the positive square roots of the diagonal in its Hermitian LDL decomposition, as detailed in Section 7. Define

    y_nu(x)=C_nu (nu(sigma x),nu(x)).                        (8)

A center datum consists of a nonzero vector v_nu in Q(i)^(2r) at every complex place, hence a line S_nu=C v_nu in CP^(2r-1). Let P_nu be its Hermitian orthogonal projector, and let

    e_nu(x)=dist(y_nu(x),S_nu)/||y_nu(x)||.                  (9)

The choices at different places may be independent; they need not be conjugates of one algebraic line. The supplied datum is protected if some original shortest word x satisfies the stated angle bounds. The algorithm is not given that word or a certificate identifying it.

Set

    epsilon=1/(16rn),
    H_nu=epsilon P_nu+epsilon^(-2)(1-P_nu).                 (10)

The metric in the original local coordinates is C_nu* H_nu C_nu. We use H for the resulting invariant positive metric on Gamma.

Suppose a shortest x obeys

    e_nu(x) <= epsilon^(3/2) at every complex place.         (11)

Then

    H_nu[y_nu(x)]
      =[epsilon(1-e_nu(x)^2)+epsilon^(-2)e_nu(x)^2]
          ||y_nu(x)||^2
      <=2epsilon ||y_nu(x)||^2.                            (12)

For any nonzero vector w in the ambient K-space, put w_nu=C_nu nu(w) and let

    rho_H(w)=GM_nu H_nu[w_nu].                              (13)

With the normalized trace convention, (13) is exactly the squared normalized determinant of the scalar orbit Rw. Indeed, the normalized power-basis Fourier matrix is unitary, and each complex place occurs twice in the real determinant. The argument does not require a free chart for Gamma.

AM-GM and (7) now give

    rho_H(sigma x,x)
      <=2epsilon GM_nu ||y_nu(x)||^2
      <=4epsilon mu <= s/4.                                (14)

The factor four in (14) is deliberate: the raw pair has twice the original energy. A bound 2epsilon mu would lose that factor of two.

## 4. Every native rank above one is excluded

In the weighted coordinates, H_nu has one eigenvalue epsilon and 2r-1 eigenvalues epsilon^(-2). For any complex j-plane, the determinant of the restricted new metric relative to the old metric is at least the product of the j smallest eigenvalues. For j>=2 this is

    epsilon^(3-2j).                                        (15)

The normalized determinant is obtained by taking the geometric mean of these local restriction determinants, and then the j-th root. Combining (4) and (15), every native rank-j submodule A of Gamma, j>=2, satisfies

    g_H(A) >= s epsilon^((3-2j)/j)
             >= s epsilon^(-1/2).                          (16)

The last inequality uses j>=2 and 0<epsilon<1.

Compute an exactly rational invariant metric H' satisfying

    (3/4)H <= H' <= H.                                      (17)

Then protected pairs still satisfy rho_(H')<=s/4. Every native rank-j>=2 submodule instead satisfies

    g_(H')(A) >= (3/4)s epsilon^(-1/2) > s.                  (18)

Compute the largest canonical prefix whose squared slopes are at most the rational b from (3). Its native rank is at most one: if its rank were at least two, multiplying its constituent slopes would give normalized determinant at most b, contrary to (18).

That prefix contains every protected pair. To see this, project a pair to the K-quotient by the prefix. Orthogonal projection decreases every local Hermitian norm, hence its scalar-orbit scale (13). A nonzero image would therefore give a native rank-one submodule of the quotient with scale at most s/4<b. This contradicts the fact that every remaining canonical slope is greater than b. Passing to a saturation can only decrease the scalar-orbit scale and does not invalidate the contradiction.

Thus a protected datum forces the prefix to be a nonzero K-line. This proof uses the lower bound (4) for every native submodule, not merely a determinant bound for the entire raw direct sum.

## 5. Exact original-word readout, including false trials

For any center datum, form the metric and certified prefix as above. Its native rank is always at most one, including on false data. Reject an empty prefix. Select a nonzero generator

    (u,v) in K^r direct-sum K^r

of its K-span. Reject if u=0 or v=0. Choose an index j with v_j nonzero, put

    d=u_j/sigma(v_j),                                       (19)

and check the exact vector equality

    u=d sigma(v).                                          (20)

Reject if (20) fails or d=0. Otherwise solve the rational linear system

    sigma(t)=d t, t in K.                                  (21)

Reject if its kernel is zero. Any two nonzero solutions have quotient fixed by sigma, so a nonzero kernel is exactly t_0 F. The original vectors whose pairs lie on the acquired line therefore form the rational section

    V=t_0 v F subset K^r.                                  (22)

Intersect (22) with the original L by HNF, retaining the original metric q, and solve exact nonzero SVP in that section. Its ordinary dimension is [F:Q]=2 for sigma=5. A rational F-line in the ambient rational vector space has full-rank intersection with the full ordinary lattice L.

For a protected pair, write (sigma x,x)=t(u,v). Then x=t v and sigma(t)sigma(v)=t u, so (20)-(21) hold and x lies in (22). The section minimum is therefore the original mu. Every accepted false datum returns an actual nonzero word of L with an exactly verified original grade; it cannot lower the answer below mu. Taking the least grade over any bank returns a shortest word whenever one datum is protected. Covering one first does not by itself enumerate the whole global first shell.

## 6. One selected complex place is sufficient

There is a second, differently quantified variant. Select one complex place nu_0. Leave the raw metric unchanged at every other place and use

    H_(nu_0)=epsilon P_(nu_0)+epsilon^(-2)(1-P_(nu_0)),
    epsilon=(1/2)(8rn)^(-n/2),                              (23)

at that place. Its conjugate is included in the corresponding real metric. Assume only

    e_(nu_0)(x) <= epsilon^(3/2)                             (24)

for some original shortest x. Then, since there are n/2 complex places,

    rho_H(sigma x,x)
      <=(2epsilon)^(2/n) GM_nu ||y_nu(x)||^2
      <=2mu(2epsilon)^(2/n)
      =mu/(4rn) <= s/4.                                   (25)

For native rank j>=2, only the selected place contributes a restriction determinant. Equations (4) and (15) give

    g_H(A)>=s epsilon^(2(3-2j)/(nj))
             >=s epsilon^(-1/n).                          (26)

After (17), the lower bound is (3/4)s epsilon^(-1/n)>s, so the identical cutoff and rank-one readout apply.

The constants in (23) must not be confused with (10). Uniform coverage of all places in (11) needs O(log(rn)) angular bits, while the single-place condition (24) needs O(n log(rn)) angular bits. Both precisions have polynomial written length for fixed r. The theorem does not assert a polynomial or quasipolynomial search of all such fine one-place centers.

## 7. Exact arithmetic, rounding, and original-bit complexity

The weighted chart (8) can be specified without adjoining an exponential collection of radicals. In a written K-coordinate chart, factor the positive Hermitian matrix G_0 by exact Hermitian LDL. Its unit triangular entries lie in K, and its diagonal entries are totally positive elements of K^+. At each place, apply the conjugate triangular factor followed by the positive square roots of those diagonal entries. This gives C_nu. Each square root can be interval-evaluated individually; a symbolic compositum is unnecessary. Fixed native rank makes all matrix dimensions in this step fixed, while the ordinary matrices have dimension O(rn).

For either (10) or (23), in the actual ordinary basis of Gamma we have

    epsilon G_raw <= H <= epsilon^(-2) G_raw,               (27)

where G_raw is its exactly written rational raw Gram. A rational lower bound on lambda_min(G_raw), obtained from its positive determinant and trace, has polynomial binary length in the original input and the acquired basis. Certified interval evaluation of the cyclotomic embeddings and the individual square roots then approximates every real Gram entry to any requested binary precision in polynomial bit time.

Choose a rational symmetric approximation with operator error at most a, and subtract a times the ordinary identity. If 2a<=(epsilon/4)lambda_min(G_raw), the resulting rational matrix lies between (3/4)H and H. Average it by congruence under the finite scalar mark group. The ideal metric H is invariant, so both inequalities survive this exact rational averaging. This constructs (17), even if the source coordinates are ill-conditioned.

In the one-place variant, log(1/epsilon)=O(n log(rn)); in the uniform variant it is O(log(rn)). The required absolute error also pays the written Gram conditioning. All HNF computations, field operations, input coordinate transformations, exact proportionality tests and section intersections have polynomial binary height in the original input length beta and the written center length. No numerical quotient size, ideal index, root-orbit guess, or coordinate height is treated as unit cost.

The public algorithm interface is directly that of Definition 9.3 of the primary source: an ordinary rational Gram together with an isometry zeta satisfying zeta^n=-1. Thus the source and pair calls have native ranks r and 2r. If implemented through the real-field formulation, Definition 15.6 and Lemma 15.7 restrict to K^+ with ranks 2r and 4r, respectively, while preserving the ordinary norm and canonical filtration. Uniqueness and isometry invariance make every filtration term stable under the full scalar mark (in particular under i), so those terms are K-subspaces and have the native ranks used above. This internal rank conversion changes only the fixed-rank constant in the running time.

For fixed r, one source canonical filtration and each subsequent filtration at native rank 2r have expected quantum complexity

    2^O_r(log^2 n) poly(beta+center_length),                 (28)

with a fixed exponent on the original written height. The source call can be shared across a bank. The certified zero-error contract returns a correct filtration or recognized failure, with failure probability at most 1/2 per run. Retrying gives the stated expected cost; a bounded retry policy declares failure and charges the allotted probability. The final exact section SVP is two-dimensional for sigma=5, or costs 2^O([F:Q]) times a polynomial for general sigma. All false and empty trials are included in (28).

Consequently a strict quasipolynomial bank with one protected center yields exact original SVP on any fixed-native-rank written input. Producing such a bank with a proved hit remains an additional task. The present construction places no integrality, freeness, scalar-polarization, or minimum-normalized-determinant promise on that source.

## 8. Sources and relation to the unary reader

The canonical-filtration and certified failure contract are Theorem A, Definition 9.8 and Corollary 9.9, printed page 46, of the pinned primary source. The direct marked interface is Definition 9.3, printed pages 42-43; the real-field adapter is Definition 15.6 and Lemma 15.7, printed page 98. Isometry invariance is Theorem 10.1 and its proof on printed page 59. The pinned source is:

https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf

The local primary transcription is /tmp/tower-fourier-fock-socratic-sources-20261210/01-quasi-polynomial-quantum-algorithms.txt, SHA-256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729.

The reviewed source draft of the supplied-center unary predecessor is [compact unary pair reader](COMPACT_HOPF_CENTERS_AND_ORIGINAL_SHORTEST_WORDS.md), SHA-256 a0186921aefbcb95814de2b1704a9ca7f8b236aa1afd6ab2ae01843946053317. Its determinant-one rank-two patch uses epsilon and epsilon^(-1). In higher native rank that determinant bound alone does not force a one-dimensional prefix. The present epsilon,epsilon^(-2) patch instead controls the determinant on every native rank-j submodule via (4) and (15), and the source's first slope supplies the known common cutoff.

The product-orbit retention argument is the normalized Fourier calculation and quotient contraction in [tensor product-width sections](https://github.com/sashakolpakov/hooiwagen/blob/426aa14ccdfdc2300488c40e24244f8e6e0aa6da/research-audits/dyadic-single-row/TENSOR_SECTIONS_FROM_THE_PRODUCT_OF_LOCAL_PATCH_WIDTHS.md), SHA-256 325b3b0edab93aae9cea4983901658d5a883bbab56afdfa0aaeda32497775431. It is used with the actual pair lattice (6) and a rational invariant approximation. This note is a fixed-rank processing extension, not a new unconditional minimum-bearing center supplier.
