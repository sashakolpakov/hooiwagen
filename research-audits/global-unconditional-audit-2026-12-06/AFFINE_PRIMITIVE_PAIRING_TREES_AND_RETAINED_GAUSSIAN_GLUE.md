# Affine primitive pairing trees with retained Gaussian glue

Analytical construction, 10 December 2026. Root proposed an affine-preserving primitive average and the general row determinant comparison. Socratic peer derives the exact companion law and recursive state factory; root and proof auditor independently check the core identities. This note prices a positive correlated state construction and exact minimum retention. It does not assert that its active marginal is a colder original Gaussian or that a promised comparison bit has been read.

## 1. Written source and the leaf state

Let R=Z[zeta_(2n)] with n>=4 dyadic. Let L be a written projective R-module of rank r, with positive rational invariant ordinary bilinear form b, q(x)=b(x,x), and isometric mark J. Put N=nr, pi=1-zeta, beta=1+zeta, C=bar(beta)beta and Q=2^r. The ideals (pi) and (beta) coincide, so L/beta L has Q classes, whether or not L is free. HNF and Smith forms of the written scalar action acquire this quotient and its residue map in polynomial bit time. Fix a WRITTEN rational affine offset v and a written positive rational squared width s^2. Use rho_s(x)=exp(-pi q(x)/s^2), with pi in this exponential denoting the usual real constant. The ideal clean leaf is

    |g_v>=rho_s(v+L)^(-1/2) sum_(x in v+L) sqrt(rho_s(x)) |x>.

A clean unitary approximation and its inverse, at the precision charged in Section3, are an input contract. There is a legal primary realization at a sufficiently broad width, but its scale must be retained. Put T0=L#_q and choose written positive rational a such that the Gram of (T0,a b) is integral. Its dual is a^(-1)L. Primary Theorem26.1(b) on this ORIGINAL integral input, with scalar covariance s^2/a and center -v/a, followed by y->a y+v, gives the displayed leaf. The exponent is correct because a q(y+v/a)/(s^2/a)=q(a y+v)/s^2. A sufficient precision-delta width is

    s >= sqrt(a/(8pi)) (sqrt(N)+sqrt(28 log(2/delta))).         (1)

The integral input, center, scalar and advice are acquired and charged; a can be binary-large. If (L,b) is integral unimodular, one can take a=1. A separately paid Gram--Schmidt-wide shifted preparer is another valid leaf source. No width O(N) assertion is made for an arbitrary nonunimodular original L. The classical written short-dual advice in the primary construction is acquired by its Las Vegas QUANTUM preprocessing.

## 2. One affine-preserving collision and its exact companion

Prepare two independent copies with words x,y in v+L, and test x-v=y-v modulo beta L without measuring the common residue. If p_c is the active residue probability, success is sum_c p_c^2>=1/Q. On success define

    z=(zeta x+y)/beta,       w=(x-bar(zeta)y)/bar(beta),
    x=bar(beta)(z+w)/2,      y=beta(z-w)/2.                    (2)

These are inverse rational linear maps. The allowed output support is EXACTLY

    z in v+L,    w in (2/bar(beta))(v+L)-z.                    (3)

Indeed the first relation is equivalent to the tested residue equality. For a chosen z in v+L, every x in v+L gives y=beta z-zeta x in v+L and satisfies that equality; then w=2x/bar(beta)-z. Thus the companion has the stated affine glue, not an independent copy of L. Its homogeneous period is (2/bar(beta))L, whose index in L is 2^(N-r).

The rows of [[zeta,1],[1,-bar(zeta)]] are orthogonal with squared length2. Scalar adjoints are conjugation, so

    q(x)+q(y)=[q(beta z)+q(bar(beta)w)]/2.                    (4)

Consequently the exact probability law of the active z-register after tracing out its companion is proportional to

    rho_(sqrt(2)s)(beta z)
      * rho_(sqrt(2)s)(2(v+L)-bar(beta)z),   z in v+L.          (5)

Here rho of a coset denotes its complete mass. Multiplication of the w-fiber by bar(beta) proves the second factor exactly. Removing it changes the distribution. No mass evaluation is needed to perform the successful joint transformation; the companion register is retained. This affine calculation refines, rather than replaces, the earlier primitive-pairing and all-outcome Gaussian identities.

## 3. A recursively paid coherent joint-state factory

Use the SAME rule at each depth, with two independent identical copies of the complete preceding child state, including every companion. The active register always belongs to v+L. Its reduced residue distribution may be correlated with its companions, but two copies still have equality probability sum_c p_c^2>=1/Q. This is the only probability lower bound required at a node. Different child laws are not substituted for the two identical copies.

Let k=2^d. The ideal depth-d state is the positive Gaussian on the affine set

    (v,...,v)+D_d subset (v+L)^k,

with squared amplitudes proportional to exp[-pi sum_i q(x_i)/s^2]. The lattice D_d imposes the primitive equality at every internal node of the binary tree. It may be stored in the original leaf coordinates or in the invertible active/companion coordinates from(2); both retain all k word registers. Induction proves this exact conditional law: each node projects the tensor product of its two normalized child states onto its equality condition, and then applies a reversible coordinate change. It does not manufacture independent Gaussians at narrower width.

For a standalone ideal factory, measured successful retries cost at most Q attempts per node. Thus the expected leaf-use recurrence is T_d<=2Q T_(d-1), giving (2Q)^d leaf uses, up to polynomial arithmetic. At finite error use a conservative success lower bound1/(2Q), after making each child sufficiently accurate. This remains exponential only in d log Q, not in the number k-1 of internal nodes. All failed trials are included; a reusable coherent inverse of a measured retry factory is not assumed.

For coherent recursive use, instead build a FIXED unitary at every node. The already reviewed fixed-point amplification contract uses its actual preparation and inverse, a phase on the all-zero source, and a phase on the computable equality flag. With lower bound p0=1/(2Q), O(sqrt(Q) log(2/epsilon_node)) preparation/inverse calls make failure norm O(epsilon_node). The good direction is unchanged. Finite phase and child-circuit errors are assigned by a telescoping budget over these calls. After uncomputing the almost-certain success flag, this is a clean approximation to the full joint child state and has an actual inverse for the next node. No reflection about an unknown Gaussian is supplied.

More explicitly, if P=log(1/epsilon), one may choose all internal precision logarithms bounded by O(P+d(r+log(P+d+r+2))). The preparation recurrence then has logarithmic overhead O(d[r+log(P+d+r+2)]) beyond the paid leaf and polynomial rational arithmetic. For fixed r, d=O(log n), and P polynomial in n, this is within exp(O(log^2 n)) times polynomial written-height cost. The primary leaf condition(1) must hold at its resulting finer delta. At constant final error and fixed r it suffices in the unimodular case to choose s^2=O(N+polylog n), with a sufficiently large constant; for general L the factor a in(1) remains. No fixed-temperature arbitrary-accuracy promise is added.

The output is coherent for each fixed classically specified v. Fixed-point amplification may introduce an input-dependent GLOBAL phase; a superposition of distinct v is not automatically phase aligned. Tail truncations and every approximate gate are included in the global vector error. The retained companion registers are part of the target, not garbage that has been erased for free. Rational divisions, quotient maps and tree transforms have polynomial bit height in the written input, k and d; outside the success subspace they can be extended reversibly with their flags and guard registers. For d=O(log n), k itself is polynomial and no implicit exponential register space is assumed.

## 4. Exact index, minimum retention and the joint content

The homogeneous active map D_d->L is onto: assigning the same u in L to all leaves yields active output u at every node. If D_(d-1) has been acquired, the new residue difference map from D_(d-1)^2 onto L/beta L is therefore surjective. Its kernel has index Q. Starting with D_0=L, induction gives

    [L^k:D_d]=Q^(k-1).                                      (6)

All these are actual integer kernels and quotients; an ordinary basis of D_d can be acquired by HNF from the written tree constraints with polynomial cost in k,N and their bit heights. The following retention statement does not depend on Gaussian sampling. If mu(v+L)=min_(x in v+L) q(x), then

    min_(X in (v,...,v)+D_d) sum_i q(x_i)=k mu(v+L).           (7)

Every leaf has energy at least mu; repeating any minimizer gives equality and satisfies every primitive match. Conversely every leaf of a joint minimizer is an original minimizer. For v in L, this minimum includes zero. No statement about the punctured minimum follows by deleting the all-zero tuple or deleting leaf zeros without a separate analysis. For a nonzero affine coset, (7) retains its actual nonzero minimum. It does not bound the Gaussian probability of observing a joint minimizer.

There is also an exact metric check on the canonical integral-unimodular benchmark. The ordinary SUM metric on L^k has determinant1. Its restriction to the full lattice D_d has rank Nk and determinant Q^(2(k-1))=2^(2r(k-1)). Its bilinear content c is a positive integer, and the integral Gram divided by c has positive integral determinant. Hence

    c<=2^[2(k-1)/(nk)]<2,  so c=1.                           (8)

Thus this actual joint sum metric does not gain a larger absolute radius for the ordinary integral radius-one decoder merely through its primitive conditioning. This does not constrain a separately acquired new metric or a new observable on the retained state.

## 5. Row covariance, exact marginal scope and antecedents

A general fixed scalar row makes the volume calculation transparent. Take nonzero a_1,...,a_l in R, b0=sum_i a_i!=0, and J0=sum_i a_iR. The average z=sum_i a_i x_i/b0 preserves a common affine offset. Its homogeneous condition z-v in L has index M=[J0 L:b0 L]=(|N(b0)|/N(J0))^r in L^l. Its continuous relative covariance is the positive scalar operator S=sum_i a_i bar(a_i)/(b0 bar(b0)). Product-of-sums (generalized Holder) and |N(a_i)|>=N(J0) give

    GM_N(S) >= l M^(-2/N).                                  (9)

Explicitly the geometric mean of sum_i |sigma(a_i)|^2 is at least sum_i |N(a_i)|^(2/n); division by |N(b0)|^(2/n) proves(9). The metric may be any positive invariant b; scalar adjoints and multiplicities are unchanged.

For the fixed depth-d primitive tree, each of its k=2^d leaf coefficients is a root of unity divided by beta^d. Their sum is1 and S_d=2^d C^(-d), so

    GM_N(S_d)=2^[d(1-2/n)]>1 for d>0.                       (10)

More generally, k nonzero scalar coefficients lying in pi^(-d)R give GM_N(S)>=k*2^(-2d/n). The directionwise covariance can shrink at some embeddings and expand at others; the displayed bound concerns their product.

These are envelope statements, not a replacement of the discrete law by a Gaussian. For the actual affine tree, let A_d be its leaf-to-active row and K_d=D_d intersect ker A_d. Orthogonal decomposition in the original sum metric gives its exact active mass at z as

    exp[-pi b(z,S_d^(-1)z)/s^2] * rho_s(K_d+t_z),

for an acquired affine kernel coset determined by z, up to a common normalization. The second factor is positive and bounded above and below on the compact kernel torus. Along z0+j u, u in L, it cannot cancel a different quadratic exponential. Therefore an EXACT original-metric centered Gaussian marginal at scalar width rho s would require S_d=rho^2 I. Equation(10) excludes rho<1 for this marginal-only construction. This exact-output argument already appears in [ramified gaussian combination limit](../../RAMIFIED_GAUSSIAN_COMBINATION_LIMIT.md); no new general limitation of quantum processing is attributed to it. Approximate cold laws or bit-specific processing of retained companions need their own quantitative analysis.

The positive new composition here is the affine-preserving recursively conditioned joint factory with all companion registers, a paid fixed-unitary option, and exact original-minimum retention. Earlier [all outcome gaussian contraction](../../ALL_OUTCOME_GAUSSIAN_CONTRACTION.md) supplies the full-transcript narrower Gaussian identity with random centers; [integral mixing](../../INTEGRAL_MIXING.md) proves the index cost of independent-output conformal scalar rotations. All three complete local source bodies were freshly read. Their exact SHA256 values are respectively 4e74b61141d9e5443189b9323d0f0d73ffbe649a7e0bef3d02b5eacd7c7f8af7, f4548d666d46b34f7f866afb31e4e1aafb8cc39616737b449917fc9ef4d92366, and, for [ramified gaussian combination limit](../../RAMIFIED_GAUSSIAN_COMBINATION_LIMIT.md), bb62c7e63f21dc9f713528bdf321bf0d834a21ce2dac0db368c775481d0638e4. These three sources are at the repository root. No reported experiment is used as evidence.

The legal quotient and clean-phase conventions used in Sections 1-3 are given there explicitly and use [primary Construction B.1 and Theorem 26.1(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). Historical credit belongs to the unpublished manuscript *Primitive ramified coset-mass states and cold theta amplitudes* (reviewed SHA256 1ffa528893948d121c5c1d27b71466959b02a5f43b46af0d56c6145626402cf2). The fixed-unitary precision contract in Section 3 uses [Yoder--Low--Chuang fixed-point amplification](https://arxiv.org/html/1409.3305v2), with its explicit phases and the fixed-input global-phase qualification. Its earlier application was checked in Section 2 of the unpublished manuscript *Physical Hom-shear Gaussian transfer and punctured-log scope* (reviewed SHA256 138a5ea9e0ee50e981c60334f2e59331e9d650ad1003a8c26ff6a191b8dfcbde). The unpublished *Quotient-conditioned Gaussian bridges and paid fine fibers* (reviewed SHA256 66e61167e7b3d1893cb186d53c666a080b18b086010c35b0a565db1589acdb98) is contextual credit, not an additional premise: a separately paid quotient-conditioned bridge could still supply its cold coarse factor. No strict-winning comparator or unrestricted exact-SVP algorithm is established here.

Reviewed private precursor of this note: SHA256 `561d2eb155b62dd9aa0fc686142824b82b2f469c1aba6f29e2eac63d36672ac5`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
