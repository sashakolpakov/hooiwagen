# Sparse Bezout anchors and primitive quadratic suspension tags

Constructive composition, 10 December 2026. Root requested a jointly acquired sparse-reading bank and a norm-preserving suspension with actual primitive tags and a paid original reader. The Socratic peer supplies the composition; root supplied the actual-basis height clarification and the separate axial determinant comparison. This is an all-input tag-bank theorem on ordinary integral unimodular lattices, conditional only on the declared quantum preprocessing completeness. It is not an all-input integral metric supplier. No mathematical programs, experiments, tests or builds are used.

## 1. An actual short dual basis, not independent advice alone

Let L=Z^N have positive integral unimodular Gram G, N>=5, and write q(x)=x^tGx. The ordinary short-dual algorithm supplies N verified independent vectors v_i in L^# of Euclidean norms at most12N, with the prescribed completeness probability and fixed polynomial original-height exponent. Here L^#=L, so they are actual integer source vectors. Verify their independence and norms; an unsuccessful preparation is reported and charged.

Acquire a TRUE basis w_1,...,w_N of L^# in their rational frame. In advice coordinates the actual lattice contains Z^N. Clear a common denominator D and take an integer Hermite basis of the resulting lattice between D Z^N and Z^N. Its diagonal entries divide D and its reduced entries have absolute value at most D. Dividing by D gives a basis with frame coefficients of absolute value at most one. Therefore

    ||w_i|| <= sum_j ||v_j|| <=12N^2.                     (1)

All inverse matrices, denominators and HNF heights are polynomial in the original data and the verified advice height. Actual membership and determinant are checked. No claim is made that the original independent advice already generates L^#.

The elementary Minkowski bound gives mu(L)<=N: in orthonormal coordinates a symmetric cube with side just greater than2 has volume greater than2^N and thus a nonzero lattice point; let the side decrease to2. For every primitive x with q(x)<=N the complete label vector

    a_i=<w_i,x> in Z,  |a_i|<=M:=12N^3                    (2)

is primitive. Indeed evaluation on an actual dual basis identifies L with Z^N. A minimum word is primitive, since a proper integer multiple would have a shorter original divisor.

## 2. A fully acquired quasipolynomial anchor bank

Every primitive integer tuple bounded by M has a gcd-one subtuple of size at most k=min(N,1+floor(log_2 M)). Start at a nonzero coordinate. Until its gcd is one, some remaining coordinate strictly lowers that gcd, and each strict drop divides it by at least two.

Enumerate every subset of at most k readings and every tuple in [-M,M] on it. Discard tuples with gcd other than one. Extended gcd acquires coefficients beta_i satisfying sum beta_i a_i=1 and hence an actual anchor

    u=sum beta_i w_i.                                    (3)

Discard zero or nonprimitive anchors by exact source-coordinate tests. On a genuine tuple, <u,x>=1, so that anchor is nonzero and primitive and is never discarded. The number of trials is at most (1+N(2M+1))^(k+1)=exp(O(log^2(2N))). Iterated extended gcd gives coefficient bit lengths O(k log(2M)); even the conservative bound |beta_i|<=M^k is sufficient. Thus anchor norms and squared norms are numerically quasipolynomial, and their original-coordinate bit heights have a fixed polynomial original-height exponent.

If L is odd, acquire an odd-norm basis vector w_j from (1); one exists because q modulo two is a nonzero linear functional. An already odd-norm anchor is retained. For each even-norm anchor enumerate t in [-M,M], and form

    u'=w_j+(1-t)u.                                      (4)

Retain primitive nonzero odd-norm results. On a protected word choose t=<w_j,x>; then <u',x>=1 and q(u') is odd, so this branch is retained. This costs only the additional numerical factor2M+1. On an even lattice no parity adjustment is needed. The final bank depends only on G and the verified acquired basis; no word or successful label was supplied.

For EVERY primitive x with q(x)<=N, at least one bank anchor satisfies <u,x>=1, with q(u) odd in the odd-lattice case. Consequently the same finite bank covers every original minimum simultaneously. This is coverage by anchors, not yet by successful metrics.

## 3. Exact actual quadratic suspension modules

For each retained primitive anchor put a=q(u), b(x)=<u,x>, and

    Psi_u(x)=2b(x)x-q(x)u,
    q(Psi_u(x))=a q(x)^2,
    M_u=span_Z{Psi_u(x):x in L}.                         (5)

The norm identity follows by expanding its three terms. The polarization identity is

    Psi_u(x+z)-Psi_u(x)-Psi_u(z)
      =2(<u,x>z+<u,z>x-<x,z>u).

In particular Psi_u(u)=a u and the polarization at z=u equals2a x, so M_u has full rank.

At every odd prime p, M_u tensor Z_p=L tensor Z_p. To see this, reduce modulo p. The linear form b is nonzero. At a nonzero null point q(x)=0 with b(x)!=0, Psi_u(x)=2b(x)x. These points span the residue space: otherwise a nonzero linear ell makes b ell vanish on every nonzero null point, including those with b=0. The elementary degree-two finite-quadric lemma below implies q divides b ell, impossible for a nonsingular quadratic of rank at least three. Thus the actual reduction spans the whole residue space, which proves the localized equality by a unit minor.

For completeness, that finite-quadric lemma needs only N>=5 and p odd. A nonsingular ternary form has an isotropic point because its two square-value sets of size(p+1)/2 intersect. Split a hyperbolic plane and repeat in the rank-at-least-three complement. Write q=det(X)+q'(z), with X a two-by-two matrix. Fix z. SL_2 left multiplication covers each nonzero-determinant fibre, and left/right multiplication covers the nonzero rank-one part of the zero-determinant fibre, by elementary row and column elimination. A finite word of elementary unipotents has its own parameter at each step, and the substituted quadratic has degree at most2<p in every parameter. Vanishing for all residue parameters therefore implies vanishing identically over the algebraic closure. Closure supplies the zero matrix where needed. Divide by det(X)+q'(z), monic in the product of the diagonal entries. The remainder vanishes for every fixed residue z; its coefficient degrees are at most2<p, so interpolation in z kills it. This proves divisibility by q. No enumeration is used by the acquisition algorithm.

If L is odd and a is odd, modulo two every value in (5) belongs to the line generated by u. Conversely Psi_u(u)=a u and the polarization2a x generate u and2L locally at two. Combining this with the odd-prime equality gives the EXACT ordinary module

    M_u=Z u+2L,    [L:M_u]=2^(N-1).                      (6)

If L is even, write q=2Q and a=2A. Then Psi_u=2F with F(x)=b(x)x-Q(x)u. On V=L/2L, Q is a nondegenerate quadratic form whose polar form is < , > modulo two. The primitive u is nonzero. There is a w in u-perp with Q(w)=1: if Q(u)=1 use u; otherwise split a hyperbolic plane containing u, whose nondegenerate complement has dimension at least two and cannot have Q identically zero. Thus F(w)=u in V. Modulo the line generated by u, the images of the affine hyperplane b(x)=1 agree with x, and that affine hyperplane spans V. Hence the F-images span V. Odd-prime equality and this mod-two spanning give

    M_u=2L,    [L:M_u]=2^N.                              (7)

Equations(6)-(7) acquire actual bases by HNF of [u,2I] or by2I; no shell values or factorization are needed. They identify actual value lattices, not merely rational spans.

## 4. Primitivity and the original rank-two reader

Let x be a protected word, so b(x)=1, and put c=q(x), y=Psi_u(x)=2x-cu. The vector y is primitive in the ACTUAL M_u.

At an odd prime, if y vanished modulo p then 2x=cu. Pairing with u gives ac=2 modulo p. Taking norms gives ac^2=4c, and substitution forces c=0, contradicting ac=2. Thus no odd prime divides y in M_u.

For odd L, a is odd. If c is odd then y mod2 equals u, so y is not in2M_u. If c is even, y/2=x-(c/2)u is an integer source vector. Its belonging to M_u=Zu+2L would force x mod2 into the span of u. The zero case contradicts b(x)=1, while x=u mod2 contradicts q(x) even and q(u) odd. Thus y is again not in2M_u. This is an actual-module calculation; ambient divisibility of y by two does not settle it.

For even L, divide by the known actual-module factor: y/2=x-(c/2)u. If it vanished modulo two, pairing with u would give 1=(c/2)a=0 modulo two. Hence it is primitive in L, and y is primitive in2L. This proves the claim at every prime.

Now let any supplied or independently acquired positive Gram on M_u have integral actual-basis pairings and make such a protected y a unit. Ordinary unit listing in dimension N yields y on its completeness event. For EACH valid unit output z, acquire L intersect span_Q(u,z) and solve exact SVP in that original lattice of rank at most two. Every result is an actual original word. On the protected output, x=(y+cu)/2 lies in that plane, so its shortest word is an original minimum. The reader does not need c, b(x), or a nonlinear preimage witness. False units only add valid original candidates and are fully charged.

There are at most2N unit vectors per metric. The actual HNF intersections, rank-two original SVP and all original-coordinate heights are polynomial in written data. Any finite additional metric portfolio and its error allocation are charged. The tag/anchor bank itself requires no grade scan.

Primitivity removes the saturation obstruction: a protected y can be completed to an integer basis of M_u, so a target-dependent integral unimodular metric making it unit exists. The theorem does NOT acquire that completion without y, nor claim that a quasipolynomial source-derived metric portfolio contains it. This is the exact remaining metric-supply question.

## 5. A separate, exact limit for axial two-form metrics

The most direct anchor-derived family does not supply that missing metric at c>=2. Assume x is an original minimum, so a=q(u)>=c, and write the candidate output form as

    H=sG+t(G u)(G u)^t,  s>0, delta=s+ta>0.

Then, with b(x)=1,

    H[y]=X s+Y delta,
    X=4(c-1/a),  Y=(ac-2)^2/a.                           (8)

Since det G=1, det H=s^(N-1)delta. Under H[y]<=1, elementary maximization of that product gives

    det H <= ((N-1)/N)^(N-1)/(N X^(N-1)Y).

The actual-module determinant multiplies by [L:M_u]^2. Using (6) or(7), it is at most

    4/[N(c-1/a)^(N-1)Y] <1                              (9)

for c>=2,N>=3: c-1/a>=3/2 and Y>=ac^2/4>=2. An integral positive Gram has positive integer determinant, so no member of this axial family can make the protected tag a unit. The odd-source bound is stronger by a factor four. This settles that specific two-form attempt; general anisotropic metrics, other quotient families and additional acquired readings are not covered by the calculation.

## 6. Dependencies and scope

Short-dual acquisition and ordinary integral unit listing retain the independently FULL-reviewed manuscript chain through [Fourier/bootstrap373](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), operative published SHA256 46fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a at e1cc2f239f342809fb0c36a5deb07e822ad6769d. The earlier private review SHA256 0e56cf3349c6516e09f0b788bc43e1340a921b6526d345907d86e22ef7480502 is historical provenance only. The conservative norm12N contract is the ordinary primary1.4(a) bound. Actual source intersections and exact rank-two rational-Gram SVP use the freshly FULL-read [classical binary-reader contract](CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md), SHA256 6581928795dad6bbe216dab54eece6cb6554985202b860874cd4cd1465cf8850. These are explicit algorithmic imports, not unproved new quantum primitives.

The suspension identities agree with the independently FULL-reviewed [Chebyshev suspension values](CHEBYSHEV_SUSPENSION_VALUES_AND_ORIGINAL_TWO_PLANE_READOUT.md), historical private review SHA256 8aed5ee3d49b9d6682fceff59caf019f97da9afcd36306871cacdaf9eb762e16. All degree-two actual-module, dyadic primitivity and bank arguments needed here are reproduced above. The mathematical statements of the predecessors are unchanged. The positive result is an input-acquired quasipolynomial bank of primitive compressed suspension tags with paid readers on EVERY ordinary integral unimodular input; unrestricted successful metric acquisition remains open.
