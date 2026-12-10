# Affine grade-two harmonic kernels and actual congruence value lattices

Constructive note, 10 December 2026. The affine cubic harmonic extension below uses the actual congruence-source lattice on acquired origin-free slices. This is a measured grade-two slice processor beyond the closed perpendicular radius-one range. It neither asserts that the polynomial slice bank always has an occupied passing branch nor replaces a finite-shell value lattice by its saturation. No mathematical program, experiment, test, build or publication edit is used.

## 1. A source-checkable slice criterion

Let L be an ordinary positive integral unimodular lattice of rank N>=5, in its original integer coordinates and rationally written metric b,q. Supply a primitive original u with q(u)=s^2, s a positive integer. A primitive square-normal bank is acquired by the preceding square-line construction; no minimum is an input here. For an integer k define

    d=N-1,  a=k^2/s^2,  delta=2-a,
    A1=3a^2-1+3delta^2/(d+2),
    A0=a^3-a+3a delta^2/d.                                  (1)

We require 0<a<2 and A0,A1>0. These are exact rational comparisons. One explicit sufficient interval, used to demonstrate an extension past radius one, is

    1-1/(2d)<=a<1.                                         (2)

Indeed a>0; A1>0 follows already from 3(1-1/(2d))^2-1>0 for d>=4. Writing a=1-alpha, 0<alpha<=1/(2d), gives

    A0/a=a^2-1+3(2-a)^2/d >= -1/d+3/d >0.

Every word with b(u,x)=k and q(x)=2 has squared perpendicular length delta. On(2), delta>1, so these words lie outside the closed radius-one ball centered at (k/s^2)u. The theorem will list ALL such grade-two slice words, or none if the slice is unoccupied. It does not assume q(x)=2 is the first grade; an initial ordinary unit listing separately handles first grade one.

Choose v in L with b(u,v)=1. Put B=L intersect u-perp, e=u/s and z=v-u/s^2. The actual affine source slice is

    x=kv+B n=(k/s)e+y,  y=kz+B n,  n in Z^d,                (3)

where B also denotes a written integer basis matrix for that lattice. Its metric is the restriction of the original metric. All these coordinates are acquired by exact Bezout, kernels and normal forms.

## 2. The positive harmonic extension

In the d-dimensional real space u-perp write t=b(y,y'), Q=q(y), Q'=q(y'). The degree-two and degree-three trace-free tensor projection kernels are

    Z2(y,y')=t^2-QQ'/d,
    Z3(y,y')=t^3-3QQ't/(d+2).                               (4)

Both are positive semidefinite kernels on the entire real space. For degree two, orthogonally subtract the trace component from y tensor y; the metric tensor has squared norm d. For degree three, the trace adjoint sends v to the symmetrized sum of its three metric insertions divided by three. Trace composed with this adjoint is (d+2)/3 times the identity. Subtracting that orthogonal trace projection gives exactly Z3. These computations also prove that the kernels are positive definite on the corresponding trace-free tensor spaces.

Let Phi(y) be the direct sum of the constant 1, y, and these degree-two and degree-three trace-free projections. Choose arbitrary rational bases of the two trace-free spaces. Their defining contraction maps and positive tensor metrics are rationally acquired from the original restricted Gram; no orthonormal algebraic-coordinate oracle is needed. The feature dimension is

    P=1+d+[binom(d+1,2)-1]+[binom(d+2,3)-d]
      =binom(d+1,2)+binom(d+2,3)=O(N^3).                    (5)

Equip this direct sum with the rational positive metric H whose kernel is

    H(Phi(y),Phi(y'))=[Z3+3a Z2+A1 t+A0]/6 =: Khat(y,y').   (6)

All four block coefficients are strictly positive under(1). Thus H is positive definite, with exact rational matrix and polynomial written height. We use the actual image lattice below in this metric, without rescaling H.

On Q=Q'=delta, equation(6) equals P2(t+a), where P2(T)=(T^3-T)/6. Since b(x,x')=a+t, this is the proposed grade-two interpolation kernel. More generally the exact polynomial identity is

    Khat(y,y')-P2(b(x,x'))
      =(delta^2-QQ')/2 [t/(d+2)+a/d].                       (7)

In particular a true grade-two point has H[Phi(y)]=P2(2)=1. Distinct grade-two words in the same nonzero slice cannot be antipodal. Their integer inner product, when they are not equal, lies in {-1,0,1}, so their feature vectors are orthogonal under(6). This is a consequence of the constructed integral unit metric below, not an assumed finite-shell feature representation.

## 3. Integrality on an actual, acquired congruence source

Take the explicit numerical modulus

    D=2d(d+2)s^4,
    S={x in L:b(u,x)=k and q(x)=2 modulo D},
    Gamma=span_Z {Phi(x-(k/s^2)u):x in S}.                   (8)

For x,x' in S, write q(x)=2+D m and q(x')=2+D m'. Then Q=delta+D m and Q'=delta+D m', hence

    delta^2-QQ'=-D delta(m+m')-D^2 m m'.

The numbers a,delta,t have denominators dividing s^2, since k and the original pairings are integers. Formula(7) therefore has an integer value for the D in(8): the denominators in its two displayed products divide 2d(d+2)s^4. Also P2(b(x,x')) is an integer, since the product of three consecutive integers is divisible by six. Thus H is INTEGRAL on the ACTUAL lattice Gamma. Pairwise integrality is proved on both independent source inputs, not just on the pure diagonal. No ambient rational Gram is silently scaled and no formal congruence module is substituted for Gamma.

Every actual grade-two slice tag belongs to Gamma and has norm one. If S is nonempty, one entire affine sublattice x0+D B is in S. A polynomial vanishing on that affine integer grid vanishes identically on the real affine space: apply the one-variable polynomial identity successively to each coordinate. The homogeneous harmonic coordinate polynomials of degrees zero through three are linearly independent. Therefore Gamma has full ordinary rank P whenever S is nonempty. The empty case is explicitly detected by the acquisition below.

## 4. Exact value-lattice acquisition without D^d residue enumeration

Here is a direct finite algorithm, with cost polynomial in N, NUMERICAL D and the written original data. In the integer coordinates n of(3), F(n)=q(kv+B n) is an integral affine quadratic polynomial. Use as an intermediate bank ALL monomials n^alpha of total degree at most three, including the constant. Its width P0=binom(d+3,3) is polynomial in N. Translation by any integer vector w acts through an explicitly computed integer matrix T_w on this bank. The harmonic feature Phi is an exact rational linear image of it.

Factor numerical D by trial division; this costs polynomial in D and is charged. At each prime power p^e dividing D, reduce the symmetric quadratic matrix modulo p^e to an orthogonal sum of blocks of size at most two. This needs no lattice short-vector algorithm. Choose an entry of smallest p-adic valuation and remove its common power of p. If a unit diagonal exists, complete the square and split one coordinate. For odd p a unit off-diagonal with no unit diagonal yields a unit diagonal after replacing a basis vector by the sum of the two relevant vectors. For p=2, a unit off-diagonal with nonunit diagonals gives a two-by-two block with unit determinant; its inverse removes all other pairings. Repeat on the remaining matrix, carrying the powers of p and the affine linear term. These are invertible local coordinate operations, stored modulo p^e with polynomial bit cost.

Let e_p be the CRT idempotent equal to one at p^e and zero at the other prime powers. An integer residue vector modulo D is expressed using the independent local block coordinates and the corresponding lifted columns multiplied by e_p. Different primes have zero cross products modulo D; different blocks at the same prime have zero cross quadratic terms. Consequently F modulo D is its constant plus a SUM of explicitly known contributions, one per block, including its linear term. A block has at most (p^e)^2<=D^2 choices. The total number of blocks is O(d log D).

Process these blocks sequentially. A state is just the accumulated value of F modulo D, so there are D states. At each state keep the Z-module spanned by the actual degree-at-most-three value columns of all partial words reaching it. For a block choice w, apply T_w to that module, add its contribution to the residue, and take the sum of modules at a merge, using HNF. This is exact because translation is linear on the full monomial bank: the span of a union is the sum of its actual spans. It never assumes that arbitrary elements of a module are source words. The initial column is the monomial value at n=0, with residue F(0). The terminal residue two gives exactly the value module of the finitely represented residue words. Its zero module is equivalent to no accepted path, because every actual value has constant coordinate one.

Every integer solution of the congruence differs from one such representative by D times an arbitrary integer vector. Close the terminal module under these translations. If Delta_i=T_(D e_i)-I, polynomial degree three gives the finite Newton identity

    T_(D m)=sum_(|alpha|<=3) prod_i binom(m_i,alpha_i)
                                prod_i Delta_i^alpha_i

for every m in Z^d, including negative coordinates. All coefficients are integers. Conversely each finite difference is an integer combination of actual translated values. Thus applying all total-order-at-most-three differences and taking their Z-span gives EXACTLY the whole-source monomial value module on the congruence. There are P0 such differences. Finally apply the rational harmonic-feature map, clear a common coordinate denominator for HNF, and restore it. This acquires Gamma with its original feature lifts and its exact Gram H. Rational denominators are represented, not dropped by saturation.

Every DP state has at most P0 module generators. The number of transitions is polynomial in N,D, all representative and degree-three feature heights are polynomial in the input and log D, and all HNF operations have fixed polynomial bit complexity. This proves the claimed acquisition cost. In particular there is no D^d enumeration, no shell/counting oracle, and no dependence on the unknown number of grade-two words. Empty residue branches are rejected before quantum decoding. If D is binary-large, the theorem retains its numerical D price; the square-normal bank makes D polynomial numerical N.

## 5. Ordinary unit extraction and original-word readout

Run the ordinary integral unit-list algorithm on the acquired positive integral Gram of Gamma. Its dimension is P=O(N^3), so the quantum cost is N^O(log N) times a fixed polynomial in the written height and the failure-precision parameter. Its verified output is always sound as a unit list; with the chosen completeness probability it contains every unit. There are at most 2P units, since distinct nonopposite units in a positive integral lattice are orthogonal.

For each returned vector, convert it to the original feature coordinates and test both signs. Retain only constant coordinate one; the degree-one block then gives a unique rational y. Set x=(k/s^2)u+y and verify x in L, b(u,x)=k, q(x)=2 and EVERY coordinate Phi(y). These tests cost polynomial bit work. They reject arbitrary unit vectors that are not actual tags. Every actual grade-two word in the slice passes, since its tag is an actual Gamma unit with constant coordinate one. Thus the algorithm lists all such words without a physical-state postselection and without guessing a root or a minimum label.

For each acquired square normal, enumerate all nonzero integers |k|<=floor(s sqrt(2)), test(1), and run this algorithm only on passing branches. All false trials and all empty congruence branches are paid. For a polynomial bank with polynomial numerical s, total cost is quasipolynomial in N with a fixed exponent on original input height. A preliminary ordinary unit list on L handles q=1. If that list is complete and empty, any grade-two word returned here is an original first word. If all tested grade-two slices are empty, no higher-grade or global-SVP conclusion follows. In particular the spanning square-normal bank covers first words by affine supports, but need not satisfy(1) on an occupied branch.

## 6. A nonvacuous control beyond radius one

Use the explicitly presented even unimodular source L=E8^r of rank N=8r. Here E8=D8 union (D8+(1/2,...,1/2)), where D8 consists of integer coordinate vectors with even sum. D8 has covolume two, and this index-two extension is integral with covolume one. Every nonzero integer word has squared norm at least two, and every half-integer word has squared norm at least 8/4=2. Thus its squared minimum is two. In the first E8 block take m with s=2m^2+2>=4(N-1), and put

    u=(s-1,0,2m,1,1,1,0,0),  k=s-1.

This integer vector has even coordinate sum, so lies in E8. Its coordinates include both zero and one: division by two would mix integer and half-integer coordinates, and division by an odd prime would create a coordinate neither integer nor half-integer. Thus it is primitive in E8, not just in the ambient integer coordinate lattice. Its squared norm is (s-1)^2+4m^2+3=s^2. The first word x=(1,1,0,...,0) has q(x)=2 and reading k. Here

    a=(s-1)^2/s^2 >=1-1/(2(N-1)),
    delta=1+2/s-1/s^2 >1.

The harmonic processor therefore applies to this occupied slice, whose grade-two points are outside the closed perpendicular radius-one ball at (k/s^2)u. Choosing m=ceil(sqrt(2(N-1))) keeps s polynomial in N. This is a classically recognizable control, not an unknown-input coverage theorem: its first vectors are already known from the written E8 presentation. It proves that the new positive congruence-lattice metric criterion is nonempty and strictly extends that particular radius-one slice criterion.

## 7. Source scope

The acquired original square-normal/affine-slice interface is the published [one-direction cooling and affine-slice construction](ONE_DIRECTION_GAUSSIAN_COOLING_AND_ORIGIN_FREE_AFFINE_SLICES.md), with historical private review SHA256 9c0033936b0f62d610e518d9c3e06a26fe9648002de2d8db6be56ffd8834c787, together with its [square-line bank dependency](SQUARE_LINE_NEIGHBOR_BANKS_AND_EXACT_CYCLIC_RESIDUE_MINIMIZATION.md). Its coherent Gaussian preparer may be used on these same supports, but it is not an oracle or premise of the value-module algorithm above. The source module, harmonic kernel and exact readout are acquired independently by the displayed arithmetic.

The ordinary integral unit-list interface retains the complete reviewed quantum exposition in [DUAL_GAUSSIAN_BOOTSTRAP.md](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), SHA256 46fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a, and the preceding classical unit/summand foundations. The present proof makes no implicit-feature extension of that algorithm: its full ordinary dimension P is explicitly charged. The global rotational-kernel limitation does not assert positivity on this affine grade-two sphere; equations(1)--(7) prove the different metric used here. All congruence-source acquisition and harmonic calculations needed for this new application are supplied above. No unrestricted first-word supply or higher-grade extension is asserted.
