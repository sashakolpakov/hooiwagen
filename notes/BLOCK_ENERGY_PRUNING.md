# Exact energy pruning by integral blocks

Independent positive theorem from the Socratic discussion, 2026-11-30,
with a separately audited explicit LLL implementation.
This note proves an exact primitive decision/search algorithm for a
certified class of inputs. It does not assert that every input admits
the block comparison used below. No Lean formalization is claimed.

## 1. Data and checkable hypothesis

Use an integral coordinate basis L=Z^D, an integral positive definite
Gram matrix G, q(x)=x^T Gx, and a full-rank sublattice K such that

    2L is contained in K,      L/K is isomorphic to F_2^r.

Let C=delta+K be nonzero, and let B>=1 be an integer satisfying the
strict primitive promise

    lambda_1(K,q)^2 > B.                                  (1)

The cyclotomic task has K=(I-J)L and this quotient dimension r.
The theorem also applies without additional ring structure.

Partition the chosen integral basis into M disjoint nonempty blocks,
each of size at most h. Thus L is the direct sum of the coordinate
sublattices on those blocks. Suppose we are given a rational positive
definite block-diagonal matrix G_0 for that partition and positive
rationals a<=b such that

    aG_0 <= G <= bG_0,        kappa=b/a,                  (2)

in Loewner order. Write q_0(x)=x^T G_0x. These are exact rational
certificates: positive definiteness of the blocks and positive
semidefiniteness of G-aG_0 and bG_0-G can be checked by rational
matrix elimination. No universal algorithm for finding a favorable
partition or comparison is assumed.

Let ell denote the total bit length of the input and these auxiliary
data. When the auxiliary data have polynomial size in the original
input, the same complexity conclusions hold in that original size.

## 2. Support theorem

Define

    t_0 = r+(r+1)(ceil(kappa)-1),       t=min(M,t_0).

**Theorem.** Every x in C with q(x)<=B is nonzero on at most t blocks.

**Proof.** Write x=sum_j x_j, where x_j is supported on block j.
Only consider active blocks, meaning x_j is nonzero. Each x_j lies
in L, so it has a well-defined residue c_j in L/K=F_2^r.

Greedily extract disjoint nonempty zero-sum collections of these
residues until the remaining residues are linearly independent.
Every extracted collection can have at most r+1 members: a minimal
linear dependence in an r-dimensional vector space has that size
bound. A zero residue is a one-member collection. At most r active
blocks remain after extraction.

For each extracted collection S_i, set y_i=sum_{j in S_i}x_j.
Its residue is zero, so y_i belongs to K. It is nonzero because
the summands have disjoint coordinate supports and are nonzero.
By (1)--(2),

    B < q(y_i) <= b q_0(y_i),
    q_0(y_i) > B/b.                                      (3)

The block-diagonal form makes the different collections orthogonal
for q_0. If k collections were extracted, their total q_0-energy is
at most q_0(x)<=B/a. Summing (3) therefore gives

    k B/b < sum_i q_0(y_i) <= q_0(x) <= B/a,
    k < b/a = kappa.

Thus k<=ceil(kappa)-1. The number of active blocks is at most
(r+1)k+r, as claimed. The argument concerns actual low-energy
lattice vectors; it is not merely a dimension or matrix-rank bound.

For kappa=1 this gives the sharp conclusion of at most r active
blocks. Arbitrarily large coefficient sizes or poor conditioning
inside an individual block do not enter this support bound.

## 3. Exact modular tests in restricted support

The condition 2L contained in K makes coset membership a finite
binary-linear test. From a basis of K, compute its column span
modulo two and a matrix Phi over F_2 whose kernel is that span.
Then Phi has r independent rows and

    x belongs to C if and only if Phi x = Phi delta mod 2. (4)

For K=(I-J)L, the columns of I-J give the required generating
matrix directly. Gaussian elimination over F_2 constructs Phi
with polynomial bit work. Equation (4) is exact because K is
the full preimage of its mod-two image when 2L is contained in K.

Enumerate all sets S of at most t coordinate blocks. Let d be the
number of coordinates in S, so d<=ht. Set every other coordinate
to zero. Enumerate p in {0,1}^d, extend it by zero outside S, and
retain precisely those p satisfying (4). Every vector in the
corresponding supported coset has the unique form

    x_S=p+2z,       z in Z^d,        x_outside_S=0.

The remaining energy problem is the positive definite integer
quadratic problem

    (p+2z)^T G_SS (p+2z) <= B.                           (5)

Support coordinates that become zero are allowed; duplicating a
point across several support sets causes no completeness issue.
The empty support is rejected since C is nonzero.

## 4. Explicit exact restricted optimizer and uniform runtime

The primitive promise provides a useful stronger ingredient than a generic
fixed-dimensional optimization theorem. On any supported coordinate lattice
and any nonzero integer vector v,

    2v belongs to K, so 4q(v)=q(2v)>B.

Let d be the support dimension. Run exact LLL with delta=3/4 on its
principal restricted Gram matrix G_SS, retaining the unimodular basis U.
If d_i are the resulting squared Gram--Schmidt lengths, the size and
Lovasz conditions imply

    d_i >= (1/2)d_(i-1),
    d_i >= 2^(-(d-1)) q(b_1) > B/2^(d+1).                (5a)

All these identities and conditions are checked by exact rational
arithmetic. Crucially, this is the actual supported coordinate lattice;
a projected or Schur-complement lattice need not inherit the kernel gap.

Enumerate integer reduced coordinates backwards using

    q(Uz) = sum_i d_i (z_i + sum_(j>i) mu_(j,i) z_j)^2 <= B.

At every level the centered interval has radius less than
2^((d+1)/2), so it contains at most 2^(d+2) integer choices. Counting
internal nodes as well, fewer than

    2^(d(d+2)+1)

nodes suffice. All endpoints are exact: if the center is c=u/v with
v>0 and the remaining allowed square radius is R>=0, put
N=floor(sqrt(floor(v^2 R))). Then |v z_i+u|<=N gives the exact
integer interval, including equality at the energy threshold. Only
integer square roots and rational comparisons are used. At each leaf,
test the original syndrome Phi_support U z=Phi delta modulo two.
Keeping the least energy gives a witness and the exact coset minimum
whenever it is <=B. No separate parity-vector enumeration is necessary.

LLL has polynomial bit complexity. Its basis/GS data and the enumerated
reduced coordinates have polynomial bit length in the input and d;
size reduction gives a bound O(d) on reduced-coordinate bits inside
this sphere. The total explicit bound is therefore

    (M+1)^t 2^{O((ht)^2)} poly(ell,D).                     (6)

It is quasipolynomial when r,h,kappa are polylogarithmic in input
length, and polynomial for constant r,h,kappa. The numerical magnitude
of B and within-block condition numbers affect bit lengths rather
than an uncontrolled enumeration range.

The primitive reduction can also call a solver on unpromised inputs.
For a uniform runtime, check (5a) before enumeration and return explicit
failure if it fails; every promised support passes. Also cap nodes by
the displayed bound. Thus a failed promise cannot cause an unbounded
search. Returned witnesses are always checked directly. A NO conclusion
or completeness assertion uses the mathematical input promise.

The executable [block_energy_pruning.py](../code/experiments/block_energy_pruning.py)
checks the rational block comparison, performs deterministic exact
Gram-LLL, uses exact endpoints and syndrome tests, and includes the
runtime guard. Its [replay report](../code/experiments/block_energy_pruning.json)
contains eight YES/NO cases, including a 100-bit integral shear inside
an anisotropic block, independent endpoint crosschecks, and a rejected
unpromised large-radius search. These finite checks support the
implementation; the support and runtime theorems are the arguments above.

## 5. A broad explicit invariant metric family

Let n>=2 be a power of two, T the integer negacyclic shift on Z^n,
and H any integral positive definite r-by-r matrix. No bound on
the condition number or coefficient sizes of H is required.
Choose any nonzero u in Z^n and set

    R_0 = sum_{j=0}^{n-1} T^j u u^T T^{-j},
    c = n ||u||_2^2,
    C_0 = cI_n+R_0,
    G = C_0 tensor H,
    J = T tensor I_r.

All matrices are integral. Since T is orthogonal and T^n=-I,
the orbit outer products have period n, so T R_0 T^T=R_0.
Hence J^T GJ=G. For every real v,

    0 <= v^T R_0 v
       = sum_j <T^j u,v>^2
       <= n||u||^2 ||v||^2 = c||v||^2.

Therefore, with exponent blocks of size r and

    G_0=c I_n tensor H,

one has G_0<=G<=2G_0. Here h=r and kappa=2. The free coefficient
module has quotient L/(I-J)L isomorphic to F_2^r, so every promised
primitive vector below the threshold occupies at most

    2r+1 exponent blocks.                                (7)

The exact primitive problem is solved by examining O(n^{2r+1})
supports and integer quadratics of dimension at most r(2r+1).
This is polynomial bit complexity for fixed ring rank. The orbit
correlations R_0 may have dense cross-block interactions, and H
may be arbitrarily ill-conditioned. These features are covered by
the proof, not by finite experimental evidence.

## 6. Simpler global-condition corollary

If aI<=G<=bI and a known nonzero k_0 belongs to K, the same promise
implies, for every feasible x,

    ||x||^2 <= B/a < (b/a)||k_0||^2.

In the free coefficient presentation with standard negacyclic J,
k_0=(I-J)e_j has coefficient norm squared two. Thus every feasible
vector has ||x||^2<2kappa. Enumerating bounded supports and bounded
integer entries already gives a quasipolynomial algorithm when
kappa is polylogarithmic. The block theorem is more flexible because
it permits unrestricted conditioning inside each small block.

## 7. What remains outside this theorem

The comparison (2) must hold in an actual integral direct-sum block
presentation of L and be supplied or constructed with controlled
bit length. The theorem checks and exploits such a certificate.
In fact a universal certificate with both h and kappa polylogarithmic
is excluded by the independently established rank-one family in
[ODD_DUAL_TRANSFERENCE_BOUNDARY.md](ODD_DUAL_TRANSFERENCE_BOUNDARY.md). That family has

    lambda_1(L,q) lambda_1(L*,q*) >= cD                  (8)

for an absolute c>0, with polynomial full input length.

Here is the basis-independent obstruction to such block certificates.
From a q_0<=q<=b q_0,

    lambda_1(L,q_0) >= lambda_1(L,q)/sqrt(b),
    lambda_1(L*,q_0*) >= sqrt(a) lambda_1(L*,q*).

Thus their product is at least cD/sqrt(kappa). But q_0 makes L an
orthogonal direct sum of integer lattices of dimensions at most h.
For any one block of dimension d<=h, Minkowski's bound for that
block and its dual gives a product of first minima at most d.
The first minimum of a full orthogonal sum, and of its dual, are
no larger than the corresponding minima of this block. Therefore

    cD/sqrt(kappa)
      <= lambda_1(L,q_0) lambda_1(L*,q_0*) <= h,
    kappa >= c^2 D^2/h^2.                               (9)

This excludes simultaneous polylogarithmic h and kappa on that
polynomial-height family, even after changing the integral basis.
The positive algorithm above is consequently a subclass solver;
the missing general optimizer cannot simply be replaced by an
unproved universal small-block comparison claim.

In particular, a constant-conditioned metric in a larger ambient
space W does not automatically provide these blocks. Truncating
ambient coordinates may leave W and hence leave the lattice. The
zero-sum proof requires each block component x_j itself to belong
to L. The frame representation does not supply a universal exception
to (9).

The theorem supplies a promised primitive solver on inputs with these
certificates. Applying a full SVP reduction also requires its necessary
promised queries to retain controlled block parameters; no universal
closure of the certified class under those metric changes is claimed.
