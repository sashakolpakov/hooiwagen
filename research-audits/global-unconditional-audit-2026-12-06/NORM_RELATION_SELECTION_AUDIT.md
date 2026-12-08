# Independent audit of norm-relation selection

The [slope-family search](GLOBAL_SLOPE_RELATION_SEARCH.md) is an
unconditional acquisition/readout operation once a rational relation
space has been acquired. It does not establish that the compact profile
procedure acquires a useful relation for every input. Deterministic
isolation of an actual shortest line preserves this distinction.

## A PSD face need not contain a readable norm relation

Let E be a dyadic CM field, F=E^+, m=[F:Q], and q0 the canonical
coefficient norm on O_E. On O_E^2 put

    q(x,y)=q0(x+y)+q0(x+i*y).

This metric is positive definite, integral and E-invariant. Its minimum
is two: if both summands are nonzero they are positive integers; if one
vanishes, the other is 2*q0(x) or 2*q0(y). The word (1,-1) attains two.

Put P1=Norm_E(x), P2=Norm_E(y), the norms from F of x*bar(x) and
y*bar(y). The rank-one PSD pencil (P1-P2)^2 is an a=0 boundary containing
this actual minimum. Its equation space is the rational ray P1-P2.
For m>=2 its polarized tensor is a difference of two product tensors
with independent local factors. Each one-block flattening has rank two,
so no nonzero equation in this space is a single local norm tensor.
For m=1 the local factor is |x|^2-|y|^2, which is indefinite.

Its rational zero set is not a finite union of E-lines: it contains
x=t*y for infinitely many distinct t=(1+i*u)/(1-i*u), u in Q, with
t*bar(t)=1. Thus intrinsic PSD-face data forces neither a semidefinite
recognized factor nor a finite linear readout. This example allows
squared norm observables. It is a face/portfolio obstruction, not a
lower bound for richer profiles, proof circuits, or global SVP.

The same construction works on I^2 for any integral rank-one E-lattice
I with an i-invariant metric q0: its minimum is exactly 2*mu(I), attained
at (v,-v) for a minimum v of I. The example is therefore not confined
to minimum two or principal input. Clearing denominators supplies
lattice points on each of its infinitely many rational zero lines.

## A complete small-portfolio selection lemma

Take p distinct projective vectors a_i in F^L and norm tensors
T_i=tensor_sigma sigma(a_i). If p<=m, the product tensors on all but
any chosen block are independent. To separate one chosen column from
p-1 competitors, assign a different remaining block to each competitor
and use a linear functional killing that competitor but preserving the
chosen column. Distinct F-projective vectors remain distinct under
every embedding. Fill unused blocks with functionals nonzero on the
chosen column.

The flattening rank of sum_i c_i*T_i therefore equals the span rank
of its supported local vectors. Rank one means only one projective
class is supported, even for real or algebraic coefficients c_i. Group
F-proportional columns first; their tensor scaling factors are rational
field norms. Testing each supplied norm ray for membership in the
relation space is then complete for pure-norm selection when p<=m.

At p=m+1 this fails: distinct rational vectors (1,t_i) give a basis
for the binary degree-m Veronese span, containing every (1,t) tensor
power. Interpolation can therefore add infinitely many new norm rays.
The lemma concerns separate embedding blocks, and excludes identities
created only after shared homogenizing variables are identified.

## Cost and exact readout of the slope escape

For E-rank two, P_(a,b)=product_sigma |sigma(z1)-(a+i*b)*sigma(z2)|^2
has rational coefficients before specialization and degree 2m in two
real parameters. Interpolation and linear algebra reduce membership in
an acquired rational equation space to a fixed-variable polynomial system.
Membership is in its REAL extension, since a,b may be algebraic. Exact
real algebraic sampling has polynomial cost in written degrees/heights
at this fixed variable count.

If alpha=a+i*b is outside the specified embedded field E, a nonzero
E-word cannot vanish: a vanishing factor would express alpha as a ratio
of two embedded E-elements. Otherwise at most m lines
z1=sigma^(-1)(alpha)*z2 cover the zero set on E-words. Test infinity
separately. Field membership, embeddings, heights and lattice intersections
are charged.

For rank two and one factor there is a stronger exclusion. Let Z be
the real parameter solution set. If Z has positive real dimension or
more than m distinct points, no nonzero E-word satisfies every acquired
relation. For a fixed nonzero word with z2!=0, all successful parameters
must be among its at most m conjugate ratios. For z2=0 there are no
finite successful parameters. This proves the assertion without
constructing an outside-E sample.

The defining equations have rational coefficients after the prescribed
descent of the acquired support field. If that descent is not yet made,
its exact algebraic coefficient field and degree must instead be
included in the cost. Fixed-two-variable real-algebraic decomposition
computes the REAL dimension; complex dimension alone is insufficient.
When the real set is zero-dimensional, isolate and count its distinct
real points, stopping after m+1 if desired. The numbers of cells/roots,
sample degrees and coefficient heights are polynomial in the written
degrees and input height at two variables. Infinity is a separate
projective parameter and does not change this finite-slope bound.
This strengthens readout of an acquired space, not relation capture.

The all-rank form z1-sum_(j>=2) alpha_j*z_j uses 2(R-1) real parameters.
Degree-D interpolation costs D^O(R); sampling must also charge R.
Construct the actual compositum E(alpha_2,...,alpha_R). Expanding its
coefficients in an E-basis yields a proper E-linear kernel. Apply
sigma^(-1) to those E-valued rows, not to outside-E parameters without
an extension. There are at most m proper children. Outside-E parameters
need not imply emptiness for R>2. Fixed/polylogarithmic R gives the
corresponding polynomial/quasipolynomial operation, including sample
and compositum costs.

Unrestricted coefficient-density selection gives quartic equations in
p relation coefficients. Fixed local degree/rank does not bound p or
make this rank-one locus convex. Generic real-algebraic search in
polynomially many parameters is not thereby quasipolynomial. The slope
family is a lower-dimensional escape, not a proof that every acquired
equation space contains a useful member.

## Isolation and restoration of the original metric

[INVARIANT_SEARCH_TO_VALUE](../../INVARIANT_SEARCH_TO_VALUE.md), section
"One value determines a Hermitian matrix and a line," already constructs
a deterministic positional perturbation preserving the field action.
The construction needs no value oracle; the oracle subsequently decodes
the common outer product. Apply it after restricting scalars to E.
Every perturbed minimum remains an original minimum, and all lie in one
E-line. A slope-family equation therefore exists in the TRUE minimum
vanishing ideal. This does not put it in the acquired PSD relation space.

Restore the original metric on all decoded children. Their minima cannot
be below the parent minimum, and one child contains an original minimum.
Solving all retained children and choosing the best is sound. The source
height proof assumes its retained line contains a shortest word; that
assumption does not hold for every child of a decoded union.

For a unary E-child, LLL in the original metric repairs this: a word
through cap B has d_child independent scalar rotations, so every reduced
basis norm is at most 2^(d_child-1)*B. Reject a child violating this bound;
otherwise the original G inverse bounds its integer coordinates.
For higher rank, if the last Gram--Schmidt squared length exceeds B,
all short words lie in the preceding span W, as do their scalar rotations.
They therefore lie in the proper E-stable core
intersection_(j=0)^(degree(E)-1) S^(-j)W. Intersect the lattice and repeat,
with at most R rank drops. At termination LLL bounds every basis norm by
d*2^d*B. Intermediate heights must be charged: repetition of polynomial
algorithms alone is not a uniform polynomial-height proof. Exact
linear-algebra output heights are linear in incoming coefficient heights
times dimension polynomials; the rank-step cost is thus compatible with
quasipolynomial dimension cost and polynomial original-height dependence.

Descend proper kernels at the same field while ring rank exceeds one;
halve the field only at rank one, which creates rank two. Maximum ring
rank is max(initial rank,2); branching depth is at most initial rank minus
one plus log2(n). Polynomial branching is compatible with quasipolynomial
total nodes at small rank. This removes rank growth as an additional
gap, but does not establish relation capture or exclusion.

The basic-linear-profile dimension obstruction must use the surviving
action: the original unary K-minimum orbit spans the full rational space,
whereas a half-field-isolated metric is only E-invariant and its orbit
spans one E-line of half that dimension.

No numerical experiment was run for this audit.
