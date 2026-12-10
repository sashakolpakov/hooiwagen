# Chebyshev suspension values and an original two-plane reader

Analytical note, 10 December 2026. Root proposed this norm-preserving suspension in response to the user's suggestion. This note supplies its exact actual-value acquisition, reader and local arithmetic. It does not assert an input-uniform passing metric family. No mathematical programs, experiments, tests or builds are used.

## 1. A polynomial norm-preserving map with small output

Let L=Z^N have a written positive integral Gram G and q(x)=x^tGx. Acquire a nonzero u in L, and put a=q(u), b(x)=u^tGx. Define

    Psi_1(x)=x,   Psi_2(x)=2b(x)x-q(x)u,
    Psi_(h+1)(x)=2b(x)Psi_h(x)-a q(x)Psi_(h-1)(x).          (1)

Every coordinate is an integer homogeneous polynomial of degree h. Put S_(-1)=0, S_0=1 and S_j=2b S_(j-1)-a q S_(j-2). Then

    Psi_h=S_(h-1)x-q S_(h-2)u,
    q(Psi_h(x))=a^(h-1)q(x)^h.                             (2)

The first identity follows from the recurrence. For the second, expand the quadratic norm and use

    S_j^2-2b S_j S_(j-1)+a q S_(j-1)^2=(a q)^j,

whose two sides satisfy the same elementary recurrence. Thus no nonzero real x maps to zero. At x=u, Psi_h(u)=a^(h-1)u, and differentiation of (1) gives

    D Psi_h(u)=h a^(h-1) I_N.                              (3)

In particular the map is dominant over Q: its real image contains an open set, so no nonzero polynomial vanishes on that image.

Scaling the anchor by a nonzero integer t multiplies Psi_h by t^(h-1). Dividing out the coordinate gcd of u is therefore an acquired normalization, with no loss for the canonical metric test. Below, the local arithmetic assumes u primitive.

## 2. Exact actual module and numerical cost

Let M_h=span_Z{Psi_h(x):x in L}. It is an actual full-rank sublattice of L. Full rank follows from (3): a linear functional vanishing on all integer values gives a polynomial identity and therefore vanishes on an open set.

The special factor-free ONE-Q theorem acquires M_h using q, the additive reading b and the coordinate readings x_i. It suffices to use the downward ARGUMENT bank q^j b^k times either 1 or one x_i, with 0<=j,k<=h. This has (h+1)^2(N+1) columns and total argument degree at most 2h+1. Apply the written output map (1) afterwards. The source-coordinate expansion into all degree-h monomials is unnecessary. The bit cost is polynomial in N, numerical h and the original written heights of G,u; the recurrence coefficient heights are polynomial in h, log a and those heights. Consequently numerical h of general quasipolynomial size remains within general quasipolynomial cost with a fixed original-height exponent. This imports the special quadratic-argument theorem, not an assertion of ordinary source-variable translation closure.

For any acquired rational positive Gram H on M_h whose actual-basis pairings are integral, ordinary integral unit listing operates in dimension N. Every output is a valid unit, and all units occur on its completeness event. The usual soundness/completeness distinction and failure amplification are retained. This note does not assume H is integral merely because its pure values are integers.

## 3. An exceptional-fiber-free original reader

Assume h is odd and not divisible by three. For every nonzero rational x,

    A_h(x):=S_(h-1)(b(x),a q(x)) != 0.                    (4)

For h=1 this is immediate. Otherwise Cauchy--Schwarz gives t=b/sqrt(aq) in [-1,1], and S_(h-1)=(aq)^((h-1)/2) U_(h-1)(t). Its zeros are t=cos(k pi/h), 1<=k<h. Here t^2=b^2/(aq) is rational. Hence 2cos(2k pi/h)=4t^2-2 is both rational and an algebraic integer, so lies in {-2,-1,0,1,2}. The corresponding root of unity has order 1,2,3,4 or6. Its order also divides odd h with 3 not dividing h, so only order1 remains. That would require k divisible by h, a contradiction. This proves (4), including the endpoints t=+1 and -1.

Given any nonzero unit output y in M_h, acquire the saturated original lattice in span_Q{u,y}. Its rank is at most two. Exact fixed-rank SVP in the ORIGINAL metric gives a valid nonzero original word. If y=Psi_h(x_*) for an original minimum, (2) and (4) imply x_*=(y+q(x_*)S_(h-2)u)/A_h(x_*) lies in this plane, so its shortest word is an original minimum. Neither q(x_*) nor b(x_*) is needed by the reader. All false units merely supply other valid original candidates, and every one is charged. There are at most 2N unit vectors in an integral positive lattice. Source intersection, saturation and the rank-two reader have polynomial written cost. No exact nonlinear fiber enumeration or root extraction is used.

Thus any supplied or independently acquired metric family with one unit suspension tag has a paid complete original reader. The theorem does not assert that such a family succeeds for every source.

## 4. Exact odd-prime arithmetic and the odd-anchor case

Now suppose G is unimodular, N>=5 and u is primitive. At EVERY odd prime p,

    M_h tensor Z_p = L tensor Z_p,                         (5)

for every h>=1. Reduce modulo p. The linear form b is nonzero because G is invertible and u is primitive. At a nonzero isotropic x with b(x)!=0, recurrence (1) gives Psi_h(x)=(2b(x))^(h-1)x. These null vectors span the whole residue space. Indeed if a linear functional ell annihilates all of them, the quadratic polynomial b ell vanishes at every nonzero point of q=0, including those where b=0. The finite-quadric interpolation lemma for degree2<p and rank N>=5 implies q divides b ell. Since nonsingular q of rank at least three is irreducible, ell must be zero. Hence the actual residues span; Nakayama, or the elementary determinant-unit criterion, proves (5). No enumeration of residue-field points is required by this proof or by the acquisition algorithm.

If h is odd and a is odd, equality also holds at two. For h=1 the map is the identity. Write h=2d+1>=3. Modulo two the recurrence gives Psi_h=q^d x. The form q modulo two is a nonzero linear functional, since it takes value one at u. The vectors with q(x)=1 form an affine hyperplane whose linear span is all of F_2^N. Their output is x. Thus

    M_h=L  whenever h is odd and a is odd.                 (6)

For even a, (5) still says that the entire actual index is a power of two. No complete dyadic index formula is asserted here. An unnormalized anchor introduces exactly its known scalar factor t^(h-1), which cancels in the corresponding normalized canonical metric and supplies no extra branch.

## 5. The canonical metric and remaining metric freedom

At a trial positive integer grade c the canonical output metric is

    H_can=G/(a^(h-1)c^h),
    H_can[Psi_h(x)]=(q(x)/c)^h.                             (7)

For h>=2, (5) forces a^(h-1)c^h to have no odd prime factor if H_can is integral on the actual M_h. Under (6), integrality forces a^(h-1)c^h=1, because a unimodular integral Gram has content one. Thus for odd h>=3 and odd a the canonical test succeeds only when a=c=1. The trivial degree-one case only requires c=1. These are exact statements about this metric, not about anisotropic output metrics.

There is also no alternate Gram with the SAME pure diagonal (7) on this N-dimensional output. If H is another such Gram, (H-H_can)[Psi_h(x)] is the zero polynomial. Dominance (3) makes the quadratic form H-H_can zero. Thus compression to this dominant suspension map removes the Veronese-ideal freedom present in the larger full tensor bank. An anisotropic metric changes the pure function and remains a separate possibility; its integrality must be checked on the acquired M_h and its one-minimum retention proved. No blanket failure of such families is claimed.

## 6. Source and review boundary

The exact value acquisition uses the freshly FULL-read [FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION.md](FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION.md), SHA256 03ce0a26658cafa36b9b9c129a32ec9cdac0838978b86567f60c18ff4b17f303. The complete elementary degree-two finite-quadric lemma used here is proved in Section3 of [the sparse-anchor companion](SPARSE_BEZOUT_ANCHORS_AND_PRIMITIVE_QUADRATIC_SUSPENSION_TAGS.md); no unpublished local-arithmetic source is required. Ordinary integral unit listing retains the fully reviewed manuscript chain through [Fourier/bootstrap373](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), operative published SHA256 46fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a at e1cc2f239f342809fb0c36a5deb07e822ad6769d; source saturation and exact rank-two SVP are the previously priced [original-lattice reader operations](CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md). All suspension identities, local residue claims and uniqueness statements are proved above. The referenced predecessor proofs are unchanged.
