# Sparse parameter equations without expanding their powers

Status: root, proof auditor and Socratic peer reviewed the complete saved
derivation. Both independent reviews passed, with their shared prime-rule
wording clarification applied. No mathematical code was executed.
The complete-catalogue and power-degree addenda also passed full saved-text
review by both auditors, including the corrected pin-acquisition scope.

Sparse additive formulas with enormous binary exponents admit a further
readout algorithm when their common parameters have bounded algebraic
degree. This note also prices a joint search with several individually
constrained parameters. The formulas and constraints are explicit inputs;
their uniform acquisition for an original shortest vector remains open.

## Original interface and prior work

After the separately charged short-frame preparation, let A be the
invertible integral reading matrix. Every original lattice word x through
the incumbent energy cap B has y=A x in Z^D with |y_i|<=U<=121D^3.
Decode bounded tuples by A^-1, then check original integrality, nonzero
value and energy. These checks have fixed polynomial original-bit cost.
Arbitrary invariant metrics and nonfree modules are retained. See
[normalization](PRIMAL_FRAME_TENSOR_NORMALIZATION.md).

[Algebraic chart search](../../ALGEBRAIC_CHART_SEARCH.md) already has
common-parameter compatibility and exact univariate image tests, but
charges numerical degree or expanded spaces.
[Rational conductor curves](../../RATIONAL_CONDUCTOR_CURVES.md) also pay
numerical degree. [Monomial scale cuts](../../MONOMIAL_PARAMETER_SCALE_CUTS.md)
and [toric readout](TORIC_CHART_ALL_PRIME_READOUT.md) already allow binary
exponents for their multiplicative families. The additional composition
here uses low-degree factors of additive sparse univariate equations;
it does not require an affordable formal prefix-rank bound.

Lenstra's deterministic theorem finds all monic irreducible factors of
degree <=d of a sparse univariate polynomial over a written number field
in time (L+d)^C, where L is sparse input length and C is absolute.
Exponents are charged in binary. The companion bound over Q gives
O(s^2 2^d d log(2ds)) low-degree factors for s nonzero terms and nonzero
constant term, independently of coefficient heights. Sources:
[Finding small degree factors of lacunary polynomials](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1999a/art.pdf)
and [On the factorization of lacunary polynomials](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1999b/art.pdf).

## One algebraic scalar parameter: exact image readout

Supply the actual scalar readings as sparse Laurent quotients

    y_i(T)=P_i(T)/Q_i(T),       P_i,Q_i in Q[T,T^-1], Q_i != 0.

Require t!=0, every Q_i(t)!=0, and [Q(t):Q]<=d. If S includes the
written chart, frame and original data, all represented integer tuples
in [-U,U]^D can be listed exactly in poly(S,D,U,d), with an absolute
exponent. Original checks give the optimum within this represented set.

For each i and a in [-U,U], factor H_(i,a)=P_i-a Q_i through degree d.
For a nonzero H, shift the least exponent to zero first; this preserves
nonzero roots and makes its constant term nonzero. Store canonical monic
rational coefficient lists as factor keys. Factor each Q_i the same way
to obtain excluded factors, without evaluating huge powers.

An identically zero H_(i,a) supplies a wildcard for label a, still subject
to pole exclusion. A constant reading outside the alphabet rejects the
chart. If all readings are constant and in the alphabet, there is one
tuple: some nonzero rational parameter avoids the finitely many poles.
Otherwise seed keys from any nonconstant reading, and retain a key g
only when every reading supplies a label, and no Q_i has factor g.

The label is unique: two labels a!=b would force g|(a-b)Q_i. Every root
of a retained g therefore gives the same complete integer tuple and has
degree <=d. Conversely the minimal polynomial of any represented t is
one of these common keys. This proves exact compatibility and coverage.
Neither roots nor huge powers need evaluation. Factor-writing costs are
included in Lenstra's bound; d is numerical, while exponents are binary.

Sparse transformed readings must actually be acquired. Ordinary vector
Laurent polynomials, or numerators with a common sparse rational
denominator, remain sparse under A. Separate coordinate denominators can
cause a large expansion that must be charged. Zero parameters and
projective boundary points require separate supplied regular charts.

## One repeated parameter in a small cyclotomic subfield

Let K=Q(zeta_(2n)), E=Q(zeta_(2d)), d|n, with n,d powers of two and
eta=zeta_(2n)^(n/d). Supply a sparse K^r-valued polynomial or Laurent
correction family in t in E. A common sparse denominator in E[T,T^-1]
is also allowed. The acquired orbit-reading map is K-linear.

Expand its output in the K/E basis 1,zeta,...,zeta^(n/d-1). This gives
sparse E-rational functions in t. Each bounded block label is

    a_0+a_1 eta+...+a_(d-1) eta^(d-1),     a_j in [-U,U].

These are exactly regrouped original coefficients, so there are
(2U+1)^d labels per block. Apply the preceding factor-key algorithm
over E, extracting degree-one factors. A common linear factor fixes
the same t in every block. Exact readout costs

    (2U+1)^{O(d)} poly(D,S),

with fixed bit exponent. For polylogarithmic d this is quasipolynomial,
even for additive sums with enormous binary exponents. A general
denominator in K[T] can mix blocks and require expansion; its sparse
E-reading representation is a separate charged obligation.

An arbitrary field-multiplicative t in K is not one rational scalar
parameter. Coefficient extraction involves its conjugates. The map t->t
already covers all bounded words in K; taking E=K above costs (2U+1)^n.
Small module rank does not remove this parameter cost.

## Several individually constrained scalar parameters

Supply sparse Laurent scalar readings F_i(T_1,...,T_k) over Q, with
signed binary exponent vectors. Each t_j is nonzero and has degree <=d
over Q. For each j require a designated nonconstant reading

    F_(i(j))=G_j(T_j).

This checkable univariate constraint is called a pin. Its availability
is not assumed for arbitrary charts. Let s bound the number of terms
in each G_j-a, and let S charge all sparse data and exponent bits.
Factor G_j-a through degree d for every a in [-U,U], shifting exponents
as above. Its candidate factor set has cardinality C_j bounded by

    C_j <= C_* := (2U+1) O(s^2 2^d d log(2ds)).

This count is independent of heights. The minimal polynomial of each
permitted t_j is present. An empty set rules out represented words.
Try every tuple (g_1,...,g_k) of factor keys.

Choose one p>2U avoiding all coefficient denominators of the F_i and
candidate g_j, and the nonzero numerators of their constant terms.
Retain the coefficient-denominator exclusions for the F_i. For each
g_j, equivalently avoid the leading and constant coefficients of its
primitive integral version. The forbidden product B_forbid has polynomial
bit length by the factorization bound. Among the first
2U+ceil(log_2|B_forbid|)+1 primes, one works. Deterministic prime scanning
has polynomial cost in U and this bit length. No factoring of B_forbid
or huge-power evaluation is needed. The prime may depend on written
heights, but no full field scan is used in the following algorithm.

For a key tuple form the finite algebra

    R_p=F_p[T_1,...,T_k]/(g_1(T_1),...,g_k(T_k)),
    m=dim R_p=product_j deg(g_j)<=d^k.

Monicity gives a rectangular basis; unit constant terms make every T_j
invertible. Evaluate all F_i by repeated squaring in polynomial time
in m,S,log(p). Nilpotents are permitted: no discriminant condition is
needed. At a retained quotient algebra B, try each bounded label a and
keep B_a=B/(F_i-a) precisely when it is nonzero. Compute the IDEAL
(F_i-a) as the image of its multiplication matrix, not as the span of
one element. Quotient bases and induced multiplication use linear algebra.

Distinct labels give comaximal ideals because p>2U. The Chinese remainder
theorem implies

    sum_(a=-U)^U dim B_a <= dim B.

Thus total surviving algebra dimension is at most m at every level.
There are at most m surviving prefixes and final tuples; the work for
this key tuple is polynomial in D,U,m,S,log(p). Every original reading
is enforced on the SAME algebra point, preserving joint compatibility.

For completeness take the minimal polynomials of a true parameter tuple.
In their actual compositum, every t_j and its inverse are integral at
every place over p, since g_j is monic with local-integral coefficients
and unit constant term. A residue place induces R_p->F_p-bar, preserving
the true bounded integer labels. Their successive quotients stay nonzero.
No compositum or root embedding needs construction.

Some residue tuples need not lift to the characteristic-zero chart.
Decode them and verify original lattice membership, nonzero value and
energy. The resulting physically sound list contains every represented
word, so it recovers any represented global minimum. Unlike the exact
univariate algorithm, it does not certify chart membership of every output.

Including all key tuples and prime acquisition, the bound is

    (C_*)^k d^{O(k)} poly(D,U,S,d),

with an absolute exponent on S. The height-independent factor count is
essential: replacing C_j by poly(S) and raising it to k would lose the
fixed original-bit exponent. For k,d,log(s) polylogarithmic in D, U
polynomial in D, and chart length QP(D) times a fixed polynomial in
original bits, the total has that same dimension/bit form. At d=1,
Descartes' rule also gives O(s) nonzero real roots per pin label.

General additive denominators are excluded from this modular version:
a nonzero characteristic-zero denominator can vanish at the chosen prime.
Laurent monomials are safe because the parameter coordinates are units.

## What complete catalogues supply before compression

The [deterministic sparse-window catalogue](DETERMINISTIC_SPARSE_WINDOW_CATALOGUE.md)
covers every nonzero capped word. Its few controls do not parameterize
the full word. For a window of size t with difference set of size j,
one fixed consistent hypothesis fixes c independent source readings, with

    c <= j^2+2rt.

In the shared z=A x coordinates the remaining rational affine fiber has
dimension D-c. The adjugate impulse equations and corrected-window zeros
hold identically on that fiber: their matrix entries and d_(ell,k) values
are precisely the fixed controls. They add no further equations. In the
symbolic version all auxiliary records are functions of z; attaching or
tensoring their functional graphs retains those source variables.

Individual low-degree pins are already available globally. Set
t_i=y_i+U+1 and G_i(T)=T-U-1. Then every t_i is a nonzero rational integer
in {1,...,2U+1}. The finite-algebra interface applies with d=1, but k=D
and (2U+1)^D factor-key tuples. The task is to reduce the jointly necessary
parameters while preserving a minimum, not merely to obtain some pins.

For a concrete size check take the canonical unary coefficient lattice,
cap B=n, T=J^2, lanes v_0=e_0,v_1=e_1, and S={0}. The catalogue hypothesis
x_0=1,x_1=0 has delta=1, y_0=e_0, v'_0=0, v'_1=e_1. This ONE branch
contains all 3^(n-2) capped words

    (1,0,x_2,...,x_(n-1)),        x_i in {-1,0,1}.

The cap is compatible with short-frame preparation: the coefficient-all-ones
vector and its full rotation frame have length sqrt(n), within the
published approximation bound. Conversely, M pinned charts with at most
C keys per parameter and factor degrees <=d produce at most M(Cd)^k
tuples. Quasipolynomial M,C,d and polylogarithmic k cannot preserve this
branch's entire image in such an explicit list. This limits lossless
LIST conversion only. The branch's minimum is the easy vector e_0;
compact tensor processing or an energy-aware restriction can find it
without listing the other words.

The [complete relevant histories](../../RELEVANT_AGREEMENT_CLOSURE.md)
also yield bounded free-coordinate pins once a history is supplied.
Their intermediate cap satisfies H/mu=D^{O(r+1)}. An acquired dual row
has length at most 11D^2/sqrt(mu), so every intermediate reading is at most

    ceil(11D^2 sqrt(H/mu)) = D^{O(r+1)}.

For construction use the explicit dimension-only upper bound on H/mu;
the unknown minimum mu is not queried. Rewrite a gate's kernel equation
O x=0 as O A^-1 y=0. Choosing free columns in y, as in the
[kernel charts](../../AGREEMENT_DERIVATIONS.md), uses at most 12r bounded
integer coordinates per gate. Shift these away from zero if necessary.
Retaining the intermediate readings as auxiliary bounded outputs gives
actual pins; these records are not endpoint readings available for free.
A supplied T-gate history thus has O(rT) such parameters. The guaranteed
global history length is T=D^{O(r+1)}, and the Cramer formulas have
general parameter-dependent denominators. Neither a polylogarithmic
parameter count nor the sparse Laurent interface follows from these pins.

## Dyadic powers do not automatically give small-subfield parameters

There is a particularly simple scoped example. On the canonical unary
coefficient lattice take the legal short primal anchor b=1+zeta, where
zeta=zeta_(2n) and n>=4 is dyadic. Every minimum is f_k=zeta^k, with
k modulo 2n. Put alpha_k=f_k/b. For every h>=0,

    [Q(alpha_k^(2^h)):Q] = n,     if h < log_2(2n),
                         n/2,   if h >= log_2(2n).

Indeed an automorphism sigma_a fixing this power must preserve its
complex absolute value. Thus |1+zeta^a|=|1+zeta|, forcing a=+1 or -1
modulo 2n. The conjugation ratio is

    conjugate(alpha_k)/alpha_k = zeta^(1-2k),

which has order 2n. The stabilizer is therefore trivial before 2n divides
2^h, and consists exactly of identity and conjugation afterward. The
claimed degrees follow from the Galois stabilizer formula.

Consequently arbitrary dyadic powering does not force these relative
minima into a polylogarithmic-degree subfield. This is not a tensor-rank
or SVP obstruction: b^-1=(sum_(j=0)^(n-1) (-zeta)^j)/2 has a simple
coefficient description and the canonical input is easy. Numerical degree
n alone is also affordable in the one-scalar Lenstra algorithm. Its
different obstacle here is the unsupplied Q(T)-representation of field
coefficient readings, already distinguished above.

## Global consequence and outstanding work

Sparse local constraints now have a joint price when they pin only
polylogarithmically many low-degree parameters. All correct factor
choices are tried and the quotient algebra retains their common-word
compatibility. High numerical degree alone is harmless in this class.

It remains to acquire a small pinned parameterization of at least one
minimum, with affordable sparse original readings. Complete relevant
derivations do not currently supply such a polylogarithmic pinned chart
within the stated Laurent interface. The window catalogue preserves a
large all-cap image; applying a listing processor to it first requires
a minimum-preserving restriction. Short-frame normalization and isolation
to one K-line do not supply that restriction. This is a stronger processor,
not the requested global unconditional exact-SVP theorem or an implemented
practical solver.
