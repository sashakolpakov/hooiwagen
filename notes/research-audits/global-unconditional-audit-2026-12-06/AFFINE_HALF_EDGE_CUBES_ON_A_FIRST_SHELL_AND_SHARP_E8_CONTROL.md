# Affine half-edge cubes on a first shell

Analytical lemma, 10 December 2026. This tests only the same-grade signed-cube mechanism in the [higher-degree theorem](HIGHER_DEGREE_HARMONIC_CUBES_AND_EXACT_LARGE_EVEN_SHELL_VALUE_MODULES.md), denoted higher-degree109 below. Fractional centers and edges improve its grade constant, and a concrete integral unimodular example attains the improvement. No other tensor construction, suspension, finite-shell processor or quantum method is excluded.

## 1. The exact grade bound

Let L be any positive Euclidean lattice, with squared minimum mu>0. Suppose j>=1, v_1,...,v_j are nonzero real vectors, and every vertex

    x_epsilon=c+sum_(i=1)^j epsilon_i v_i,       epsilon_i in {1,-1},

belongs to L and has the same squared norm g. No assumption c in L or v_i in L is made. Comparing two vertices differing only in sign i gives w_i=2v_i in L. Expanding the quadratic norm in the independent sign characters gives

    <c,v_i>=0,  <v_i,v_l>=0 for i!=l,
    g=q(c)+sum_i q(v_i)=q(c)+(1/4)sum_i q(w_i)>=j mu/4.          (1)

The linear and pairwise sign coefficients vanish because the norm function is constant on the entire cube; equivalently, multiply by the relevant sign character and sum over all vertices. Thus the nonzero edges are independent. In particular a nondegenerate cube contained in the first shell g=mu has j<=4. At j=4 equality forces c=0 and q(w_i)=mu for every i. The bound uses actual vertex membership, not a chosen coordinate convention for the edges.

This is sharper than the g>=4j mu bound for vertices x0+2 sum epsilon_i p_i with nonzero p_i in L. It shows that half-integral edges genuinely help this mechanism by a constant factor. They do not give first-shell cubes of unbounded degree.

## 2. The signed tensor has no hidden denominator

Use ordinary symmetric integer arrays, storing one entry per index multiset as in higher-degree109. For an order ell tensor, sum the vertex values with sign product_i epsilon_i. If ell<j this signed sum is zero. At ell=j it is

    sum_epsilon (product_i epsilon_i) x_epsilon^tensor j
       =2^j sum_(sigma in S_j) v_(sigma(1)) tensor ... tensor v_(sigma(j))
       =sum_(sigma in S_j) w_(sigma(1)) tensor ... tensor w_(sigma(j)). (2)

Every surviving degree-j term uses all j edges exactly once; the center cancels. The permutation operation in (2) is the SUM, not its average. The half-edge factors cancel the sign-sum factor exactly. Because every vertex and every w_i are actual lattice words, (2) is an identity in the actual integral value module, with no saturation or division of that module.

For a proposed cube, all vertex membership can equivalently be checked using w_i in L and the one vertex x_+=c+(1/2)sum_i w_i in L; all other vertices are x_+ minus a subset sum of the w_i. Orthogonality and the common grade are additional exact checks. This is a verification rule. Acquiring such a cube from an arbitrary input, or knowing that its grade is the minimum, is not supplied by it.

## 3. A sharp integral unimodular control

In R^8 with its ordinary dot product put

    D8={z in Z^8:sum_i z_i is even},
    h=(1/2,...,1/2),                   E8=D8+Z h.

This is an even integral unimodular lattice: D8 has covolume2, h pairs integrally with D8, q(h)=2, 2h belongs to D8, and adjoining h has index2. A nonzero integer vector in D8 has norm at least2; a vector in h+D8 has eight half-integral coordinates and norm at least2. Thus mu(E8)=2.

For i=1,...,4 take v_i=(e_(2i-1)+e_(2i))/2 and c=0. Every vertex sum_i epsilon_i v_i has equal signs within each coordinate pair. It is half-integral, and differs from h by an integer vector with an even number of entries equal to -1. Hence all16 vertices lie in E8. Each has squared norm2. The edge differences w_i=e_(2i-1)+e_(2i) are orthogonal minimum vectors of norm2. Therefore (1) is sharp at j=4. Taking E8 direct-sum E8 gives the same cube inside an integral unimodular lattice of dimension16 and the same squared minimum2.

This example is explicit, so all its points and the signed tensor (2) are paid by a fixed-size written list. It does not imply that an arbitrary high-minimum lattice contains such a cube, nor that a union of these degree-four cubes determines every higher-degree identity. Other non-cubic configurations and reference changes are outside the lemma.

The motivating [higher-degree theorem](HIGHER_DEGREE_HARMONIC_CUBES_AND_EXACT_LARGE_EVEN_SHELL_VALUE_MODULES.md) was reviewed in its frozen private precursor at SHA256 `4cd49b3a6b6b3d12ff5a22f16cd9f8585494c485d173ad3a4b7eba94027e53fd`. Its full saved body was read by the author; this separate lemma changes none of its large-even-grade construction or costs. All arguments here are elementary and written in full; no external source or numerical fixture is required.

Reviewed private precursor: SHA256 `c32257ebbdc4ba187a73552e45ca32e4e1948e333af36a28edbf3ffe8ffba285`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked publication copies may include their recorded metadata changes.
