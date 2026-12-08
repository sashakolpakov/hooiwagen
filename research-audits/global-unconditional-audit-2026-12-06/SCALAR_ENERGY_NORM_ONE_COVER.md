# Scalar energy scaling and integral norm-one covers

This analytic note distinguishes two reductions at a supplied candidate
energy m. Requiring a submodule to retain the original cyclotomic marking
can prevent any minimum from surviving integral scaling by 1/m. Ordinary
additive sublattices always provide an existential repair, but covering
every locally eligible residue can require exponentially many of them.
Both phenomena occur on the same easy free unary family with minimum nine.
They do not rule out selecting a few globally useful sublattices.

The root and proof auditor checked the derivation before writing. The
Socratic peer and root completed full saved-text reviews with no corrections.
No mathematical executable, import, experiment or historical replay was run.

## The norm-one solver does not require a marking

The published ordinary integral-lattice interface is
[UnitVectorsFromGramTheorem](../../research_sources/formal-math/lattices/PaperDefs/P01/Cases.lean#L447).
Given a positive integral Gram matrix of ordinary dimension D, it writes D
rows containing, up to sign, all norm-one vectors, in time

    2^{O(log^2(2D))} beta^{O(1)}.

The original-bit exponent is absolute. This interface requires no
cyclotomic marking and no small module rank. Its completeness probability
and amplification remain part of the published algorithm; exact original
checks validate every accepted output.

Thus losing the marking of a sublattice is not itself a failure of a
norm-one reduction. The marking matters when one tries to use small
module rank to acquire the sublattices cheaply.

## What preserving the marking requires

Let L be an integral marked lattice of rank r over
R=Z[zeta_(2n)], with n dyadic, ordinary dimension D=rn, and original
positive bilinear pairing b. Write q(x)=b(x,x), and let J be the scalar
isometry. Fix a nonzero x in L with q(x)=m, where m is a positive integer.
No algorithm for acquiring this candidate m is claimed here.

There exists a full-rank J-stable submodule M of L containing x on which
b/m is integral if and only if

    b(x,J^k x)=0                       (0<k<n).             (1)

Equivalently, the R-valued Hermitian profile of x is the constant m.
This is the ordinary orthogonality of scalar rotations of an integral
norm-one vector; see also [the root-sublattice discussion](../../SMALL_ENERGY.md).

For necessity, J-stability puts every J^k x in M. Therefore each
b(x,J^k x) is divisible by m. Strict Cauchy--Schwarz gives

    |b(x,J^k x)|<m                    (0<k<n):

equality would give J^k x=+x or -x, impossible for a nonzero vector in a
module over Q(zeta_(2n)) at these exponents. Hence all these integers
vanish. Conversely, when (1) holds, take

    M=R x+mL.                                               (2)

It contains mL and is full rank. Pairings on Rx are multiples of m by
(1), and all cross-pairings with mL are multiples of m. This proves
integrality of b/m on M. The proof applies to nonfree L and to every r.
It uses q(x)=m, not the additional assertion that x is shortest.

## A constant-entry free unary family where (1) fails

For every dyadic n>=4, use the ordinary power basis of
L=Z[zeta_(2n)], let J be its signed shift, and put

    t=n/4,       T=J^t,
    G=9I-4(T+T^{-1}).                                        (3)

This is a positive integral J-invariant Gram matrix, with entries in
{0,9,4,-4}. Its written size is polynomial in n. The t four-coordinate
blocks of T are negacyclic shifts with T^4=-I. Thus G has eigenvalues
9+4 sqrt(2) and 9-4 sqrt(2), each with multiplicity n/2, and

    det G=(81-32)^{n/2}=7^n.                                (4)

The least eigenvalue is strictly greater than three. Consequently an
integer vector whose squared coefficient norm is at least three has
q(x)>9. A vector of squared coefficient norm two has two unit entries;
since every off-diagonal Gram entry has magnitude at most four, its
energy is at least 18-8=10. The signed coordinate axes have energy nine.
Therefore

    mu(L,G)=9,       Min(L,G)={+e_i,-e_i:0<=i<n}.             (5)

Every minimum has a pairing of magnitude four with its rotation by T.
It fails (1). No J-stable submodule containing any minimum is integral
for G/9. The failure already occurs at free module rank one and constant
correct candidate energy.

## The ordinary additive repair always exists

If the original marking need not be retained, every x with q(x)=m lies in

    M_x=Z x+mL,                                              (6)

and b/m is integral on M_x. Indeed b(x,x)/m=1, pairings between x and mL
are integral after division by m, and pairings inside mL have an extra
factor m. This is a full-rank sublattice because it contains mL.

Once its residue is supplied, its HNF basis and scaled Gram have
polynomial written-bit cost. The index is at most m^D. A represented
original word of energy m has coordinate bounds
|x_i|<=sqrt(m (G^{-1})_(ii)), so its relevant written height is polynomial
in the original input and log(m). The norm-one solver can then list all
words of original energy m in M_x, with exact original checks.

The missing datum in (6) is the unknown residue of x. More generally,
an additive subgroup of L/mL that is totally isotropic for b modulo m
has a full preimage integral for b/m. Every desired word has an isotropic
residue because q(x)=m. This gives a complete reduction if an affordable
cover of suitable residues is acquired; existence of M_x alone does not
acquire that cover or a shortest word.

## The same family needs an exponential complete local cover

Apply ordinary scaling G/9 to (3). Work first in

    V=L/3L,       a=n/2.

Equation (4) shows that the reduced bilinear form is nondegenerate.
The coordinate span with indices

    {0,...,t-1} union {2t,...,3t-1}

is totally isotropic and has dimension 2t=a: the diagonal entries vanish
modulo three, and every nonzero off-diagonal entry changes its index by
plus or minus t, with the negacyclic sign where necessary.

No external classification of quadratic forms is needed. Choose vectors
dual to a basis of this isotropic space. Since two is invertible modulo
three, subtracting half their mutual Gram matrix along the isotropic
basis makes the complementary vectors isotropic too. In these coordinates
the quadratic form is 2 u dot v, with u,v in F_3^a. Absorbing the factor
two gives the equivalent equation u dot v=0.

For u=0 there are 3^a choices of v. For every nonzero u there are
3^{a-1} choices. Thus the number of nonzero isotropic vectors is exactly

    3^a+(3^a-1)3^{a-1}-1
      =(3^{a-1}+1)(3^a-1).                                  (7)

Every such vector is genuinely eligible for the local target q=9.
If y is an integral lift, q(y)=3c. Since Gy is nonzero modulo three,
one can choose z with c+2b(y,z)=0 modulo three. Then

    q(y+3z)=q(y)+6b(y,z) mod 9
           =0 mod 9.

The same nonzero derivative permits successive lifts to q=9 over Z_3.
In particular, every nonzero isotropic class modulo three occurs among
the locally eligible classes modulo nine. These local lifts need not
have global integral energy nine.

For any additive sublattice M integral for G/9, its image W in V is a
totally isotropic F_3-subspace. Nondegeneracy gives W subset W-perp,
hence dim(W)<=a. It covers at most 3^a-1 nonzero vectors of (7).
Consequently every collection of such sublattices whose residue images
cover ALL locally eligible classes modulo nine has size at least

    3^{a-1}+1=3^{n/2-1}+1.                                  (8)

The bound allows arbitrary additive sublattices, not just R-submodules
or preimages of maximal isotropic subspaces. It is a bound on complete
local residue coverage. It is not a bound on a family covering one
global minimum or on an algorithm using the full metric to select it.

Indeed the input in (3) is easy. Let A be the coordinate set used above
and let A' be its complement. Each of

    span_Z{e_i:i in A}+9L,       span_Z{e_i:i in A'}+9L

is integral for G/9, and these TWO explicit sublattices already cover
all the true minima in (5). Alternatively, (5) reads them directly.
Exhaustive local coverage is needlessly broad on this family.

## Full-profile scaling is a different, already proved repair

The prior [Hermitian-profile isotropic cover](../../HERMITIAN_PROFILE_ISOTROPIC_COVER.md)
uses a supplied positive profile h=H(x,x), and the metric
av(H(-,-)/h), rather than dividing the original metric by its scalar
trace m. An isotropic linking subgroup then gives an integral marked
lattice containing x at norm one. This works for nonfree modules and
includes the ramified dyadic prime. For the explicit family (3), the
profile of an axis is

    h=9-4(zeta^t+zeta^{-t}).

Dividing the Hermitian metric by this h gives the coefficient metric on
the whole R. Thus one known full-profile normalization repairs the
example immediately; the scalar m=9 normalization does not do the same.

The prior cover also prices its local choices. A cyclic conjugation-fixed
primary module needs one subgroup, including at the ramified prime two.
A cyclic split pair of length e has e+1 allocation choices. A noncyclic
primary module of rank a, residue size q, and lengths e_1>=...>=e_a has
the constructive cyclic-submodule bound

    1+a e_1 q^{e_2+...+e_a}.

Local freeness over a DVR supplies this description even for globally
nonprincipal inputs. Small module rank alone controls neither a large
residue field nor large secondary lengths. The product of local menus,
its construction, and all norm-one calls remain charged.

This limitation has a stronger prior instance: the
[balanced profile cover](../cm-packet-audit/BALANCED_PROFILE_COVER.md)
has exact complete-cover cost (449^{n/32}+1)^2 for one winning profile
at rank two, and exponential complete-cover cost for every winning
profile in that family. It also retains a separate successful global
isometry/decomposition algorithm. The present scalar example does not
replace or strengthen that global algorithm.

Tensoring local guesses can preserve the requirement that one common
word realize them, but a compact description of a union of sublattices
is not an explicit integral Gram matrix for the ordinary norm-one solver.
A globally informed occupied-box selector or a proved compact operation
on that union would be additional progress. Neither the count (8) nor
the prior local-cover bounds exclude such a procedure.

## Review and execution scope

The root independently checked the scalar obstruction, the ordinary
repair, and the same-family local counting argument before this note was
written. The Socratic peer and root completed full saved-text reviews with
no corrections. This is an analytic composition and scope check of existing
norm-one/profile interfaces.
It contains no executable experiment and makes no unconditional
quasipolynomial exact-SVP claim.
