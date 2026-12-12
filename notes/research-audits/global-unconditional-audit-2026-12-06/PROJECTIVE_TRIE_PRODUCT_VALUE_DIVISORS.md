# A small universal catalog for binary product value divisors

For homogeneous products of binary linear forms over a DVR, projective
prefixes replace the general exponential valuation catalog by O(t)
witnesses, where t is the number of written distinct forms. One catalog
works for ALL nonnegative multiplicities. This is exact arithmetic
acquisition; a passing geometric certificate is a separate requirement.

## Primitive binary forms and projective roots

Let B be an acquired discrete valuation ring with uniformizer pi and
residue field F_q. Give nonzero forms

    ell_i(x,y)=a_i x+b_i y,  1<=i<=t.

First subtract their individual image-ideal valuations
c_i=min(v_pi(a_i),v_pi(b_i)), so each resulting row is primitive.
For a general binary B-module first acquire its free local basis and
express the forms in that basis. All coordinate changes and valuations
are charged. A zero form is handled separately, not assigned a finite
product divisor.

The kernel root of the primitive row is r_i=[-b_i:a_i] in P^1(B).
For a primitive input v=[x:y], the valuation of ell_i(v) is exactly
the congruence depth of v and r_i in projective space. This follows
from the primitive determinant x*a_i+y*b_i. Multiplication of either
normalized projective representative by a unit preserves its valuation.

There are q+1 first residue classes. Each class has a fixed affine
chart: use x/y when y is a unit; the infinity class instead uses y/x.
After fixing the residue class, each additional digit has q children.
These are ordinary pi-adic digits in that chosen chart, not a new
coordinate normalization at every level.

## Universal catalog and componentwise pruning

At a node of depth d>=1 let S be the form indices whose roots share
that prefix. A source in the node has valuation at least d for those
forms; valuations for all other forms were fixed when their prefixes
separated. Inspect the next digit of each root in S.

If any child is empty, choose ONE empty child and complete its higher
digits by zero. This gives valuations EXACTLY d for every i in S.
Its complete valuation vector is componentwise no larger than that of
any source continuing in an occupied child. Discard all occupied
descendants. The pruning is independent of the multiplicities.

Otherwise all q children are nonempty. Recurse into each; each carries
a proper subset of S. At the first projective level, if any of the
q+1 classes is missing, a source in that class gives the zero vector
of extra valuations and already dominates every source. Otherwise
recurse into all first-level classes.

The retained leaves have disjoint nonempty active index sets, so there
are at most t leaves (or the single zero-vector leaf). Every expanded
internal node splits into at least two nonempty sets. Hence the tree
has O(t) nodes, depth at most t, and needs only t+1 root digits.
Even roots separated only at very high input precision are pruned as
soon as an empty child exists; no long common prefix is traversed.

Every primitive source has a catalog witness with componentwise no
larger valuation vector. Every catalog witness is an actual primitive
source. Therefore, for ANY nonnegative integers s_i,

    min_(primitive x,y) sum_i s_i v_pi(ell_i(x,y))
       = min_(catalog w) sum_i s_i v_pi(ell_i(w)).           (1)

The convention for a zero-weight factor is to omit it, even when its
value is zero. Nonprimitive inputs multiply every homogeneous factor
by the same pi-power and cannot lower the minimum. Add back
sum_i s_i c_i for the original unnormalized rows.

The catalog stores O(t^2) valuation entries and actual witness prefixes.
Each weight query uses polynomial(t, bit length of the weights) work.
The valuation result is binary-sized. Materializing pi to that power,
a global divisor, or a polynomial of total weighted degree requires
the corresponding numerical output-bit cost; no such cost is hidden.

## Acquisition cost and the affine unary variant

Reduce unit projective coordinates modulo pi^(t+1), using exact local
ring arithmetic. If a node has fewer than q occupied children, find a
missing digit among at most t+1 explicitly distinct residue elements.
If all q children are occupied, then q<=t and enumerating them costs
polynomial t. The first level is analogous, with its extra infinity
class. No large residue field is enumerated.

Local bases, residues, inverses of unit coordinates, finite precision
and witness lifts cost polynomial in t, local field degree, written
coefficient bits and log q. Root grouping uses the written indices even
when several forms have identical projective roots. Repeated factors
can be aggregated, but the algorithm does not rely on distinct roots.

Extra content is zero whenever q>=t: then the first q+1 projective
classes cannot all be occupied. The global image-ideal and prime
composition is recorded separately in
[GLOBAL_BINARY_PRODUCT_VALUE_DIVISORS](GLOBAL_BINARY_PRODUCT_VALUE_DIVISORS.md).
This sharpens the binary-rank case of
[WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION](WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md).
The polynomial bound is for products, not arbitrary divided mixtures.

For affine forms a_i z+b_i in ONE source variable, normalize by the
ideal (a_i,b_i). If a_i is not a unit, the normalized b_i is a unit,
so that factor has zero valuation everywhere. The remaining forms have
a unit derivative and an integral root. Run the same tree with q initial
affine residue classes, rather than q+1 projective classes. It again
gives an O(t) universal catalog. Its zero-content cutoff is q>t;
one must not import the homogeneous cutoff q>=t into this affine case.

## Gaussian representatives do not gain deeper ramified content

Now let B=Z_2[zeta_(4e)], e>=2, pi=1-zeta_(4e), A=Z_2[i], rho=1-i.
The domain in this statement is B^2 in the DISPLAYED coordinates.
First make each Gaussian coefficient row (a_i,b_i) primitive over
Z[i], by Gaussian gcd. The removed scalar content ideals and their
relative norms are recorded separately. Each remaining row has a unit
coefficient at rho. Let W_0,W_1,W_infinity be the total multiplicities
in the three projective residue classes over F_2. Then the exact extra
rho-valuation of the relative-norm product on B^2 is

    delta = min(W_0,W_1,W_infinity).                       (2)

Every primitive source kills one residue class, proving the lower
bound. The three sources

    (pi,1),  (1,pi),  (1,-1+pi)

attain all three class weights. A killed-class Gaussian
constant cancellation lies in rho A, hence in pi^e B subset pi^2 B;
the perturbation has valuation exactly one. All other class values
are units. Since this extension has residue degree one,
v_rho(N(u))=v_pi(u), proving equality. Nonprimitive words add the total
weighted degree times their common pi-valuation and cannot improve it.

For a removed Gaussian row gcd d_i, N(d_i)=d_i^e. Its baseline value
factor is kept separately from (2); nonprimitive original coefficients
are not silently discarded. The statement requires the local source
module to be B^2 in these coordinates. A different correlated image
can change the result.

Thus refining Gaussian projective representatives modulo rho^b cannot
increase the extra divisor beyond the first-class weight counts. In
particular a full P^1(A/rho^b) cover has 3*2^(b-1) rows and extra
valuation 2^(b-1) after extension to B. This does not restrict changes
in geometric capacity or same-variable tensor reacquisition.

The exception e=1 is real: then B=A and the perturbation cancellation
need not have valuation at least two. A full depth-b projective cover
has the larger divisor 2^b-1 described next. Formula (2) is not asserted
for e=1.

## Full local covers and their sharp arithmetic rate

Over B itself take one primitive row from each class of P^1(B/pi^b).
For q=2 there are k_b=3*2^(b-1) rows. For a primitive source, exactly
2^(b-j) of them kill its direction modulo pi^j, for 1<=j<=b.
Therefore the product has extra valuation at least

    d_b=sum_(j=1)^b 2^(b-j)=2^b-1.                         (3)

There is only one row killing the source direction at level b. Choose
the next source digit to avoid its next kernel digit; all other depths
were already fixed. This attains (3), for any primitive lifts of the
projective rows. The construction is a special case of the trie.

Canonical global representatives are available when pi is the cyclotomic
uniformizer. Put C_b={sum_(j<b) epsilon_j pi^j: epsilon_j in{0,1}} and

    G_b(X,Y)=product_(c in C_b)(X+cY),
    G_0(X,Y)=X,
    G_b=G_(b-1)(X,Y) G_(b-1)(X+pi^(b-1)Y,Y),
    F_b(X,Y)=G_b(X,Y) G_(b-1)(Y,pi X).                    (4)

These are the two projective charts. The calibration (x,y)=(1,pi^b)
attains valuation d_b. Expansion uses only binary homogeneous arrays
of length k_b+1 and polynomial(k_b) field work. Exact local tensor
contraction and its relative field norm likewise use k_b^O(R) work
at fixed source rank R=2. No physical tensor over all field embeddings
is materialized. Degree k_b is exponential in b and is explicitly
charged; b polylogarithmic in the conductor gives a QP-sized bank.

Individual global image ideals still have to be acquired and normalized
before comparing metric costs. Choosing canonical local lifts does not
make them optimal for the metric. Exact optimal representatives in
growing-degree E-cosets are not supplied by this construction.

The arithmetic rate in (3) is asymptotically optimal. Uniform primitive
projective input gives, for any primitive row,

    Pr(v_pi(ell)>=j)=1/[(q+1)q^(j-1)],
    E[v_pi(ell)]=q/(q^2-1).

Thus for total positive weight K any binary product's minimum extra
valuation is STRICTLY smaller than K*q/(q^2-1). Strictness follows
because valuations are unbounded on positive-measure neighborhoods of
a positively weighted root. At q=2 this is 2K/3, and

    d_b/k_b = 2/3 - 1/[3*2^(b-1)]

approaches that limit. This bounds only extra local product content,
after normalizing individual row images.

## The geometric criterion after exact normalization

Let [E:Q(i)]=e and let a written local product f have total degree K.
For the metric at embedding sigma define

    c_sigma=max_(h_sigma(z)=1) |f_sigma(z)|^2.

If its acquired Gaussian value divisor is gamma, the sharp whole-ball
ratio at energy cap B_0 is

    eta = B_0^(Ke) * product_sigma c_sigma / |gamma|^2.     (5)

For an extra dyadic divisor rho^d alone, its improvement in the
geometric-mean LOCAL squared capacity is 2^(d/e), or 2^(d/(eK))
after taking the degree root. The full-cover rate d/K->2/3 therefore
does not itself give a conductor-independent per-degree contraction.
Other image-ideal normalizations or primes must be accounted for
separately, not omitted from (5).

If eta<1 with a priced margin, exact same-variable tensor reacquisition
of f^s eventually passes: its ratio is at most
binomial(Ks+R-1,Ks)^e eta^s. If eta>=1, pure powers of this SAME fully
normalized product cannot pass that strict whole-ball norm test: their
sharp ratio is eta^s. This is not an obstruction to different mixtures,
changed covectors, conditional certificates, or equality readout.
The [tensor-power theorem](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md)
prices the degree and inverse-margin cost explicitly.

For Gaussian coefficient representatives in a chosen projective class
modulo rho^b, minimizing a supplied rational positive dual QUADRATIC
metric is a fixed four-real-dimensional coset problem. Enumerate the
unit multiples of that residue class and use exact fixed-dimensional
convex integer minimization; the best representative is automatically
Gaussian-primitive, since dividing a common odd Gaussian factor lowers
the cost and preserves its projective class. This prices independent
quadratic-cost representatives in 2^O(b)*poly(input bits). It does not
optimize the nonlinear mixed-product capacity (5), and does not transfer
to E-valued representatives of growing physical dimension. The invoked
algorithm is [Hildebrand--Koppe, Theorem 1.1, PDF p.2](https://arxiv.org/pdf/1006.4661),
also used in the existing powered-coefficient acquisition note.

## Review and scope

The root and peer independently derived the projective catalog. Root
full-read this saved note and checked its charts, universal pruning,
Gaussian exception, full-cover construction, rates, and representative
costs. The primary Hildebrand--Koppe PDF was opened and Theorem 1.1 on
printed page 2 checked for the fixed-dimensional convex optimization
claim. The proof auditor independently full-read the saved note and
accepted its charts, calibration, content, Haar rate, and representative
minimization scope. The compiler's six-factor division agrees with (2),
but no compiler or old experiment was rerun.
The trie supplies exact arithmetic and a universal multiplicity catalog.
A uniform metric-dependent product and margin theorem remains separate.
